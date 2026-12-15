//! Native file I/O: inputs, readers, CBQ, target discovery and output writers
use crate::{
    DEFAULT_KMER_LENGTH, DEFAULT_SMER_LENGTH, Decompressed, INDEX_MAGIC, IndexKind, Input,
    ProcessingStats, SeqProcessor, classify, decompress::Codec, derive_sample_name, fastx_reader,
    format_bp, format_bp_per_sec, processor_error, query, validate_k_s,
};
use anyhow::{Context, Result};
use binseq::{BinseqRecord, cbq};
use paraseq::Record;
use paraseq::parallel::{PairedParallelProcessor, ParallelProcessor, ParallelReader};
use parking_lot::Mutex;
use std::collections::HashSet;
use std::fs::File;
use std::io::{BufReader, BufWriter, IsTerminal, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::Instant;

/// Index kind if `path` is a skope index, else `None`
pub fn read_index_kind(path: &Path) -> Option<IndexKind> {
    let mut buf = [0u8; 5];
    std::fs::File::open(path).ok()?.read_exact(&mut buf).ok()?;
    if &buf[..4] == INDEX_MAGIC {
        IndexKind::from_byte(buf[4])
    } else {
        None
    }
}

/// Effective k/s for `targets`: a prebuilt index supplies its own, noting any conflicting CLI
/// values, otherwise CLI values fall back to defaults and are validated
pub fn resolve_k_s(targets: &Path, k: Option<u8>, s: Option<u8>, quiet: bool) -> Result<(u8, u8)> {
    if read_index_kind(targets).is_some() {
        // Both index kinds share the header prefix (magic, kind, version, k, s)
        let mut buf = [0u8; 8];
        std::fs::File::open(targets)?.read_exact(&mut buf)?;
        let (index_k, index_s) = (buf[6], buf[7]);
        let conflicts = k.is_some_and(|k| k != index_k) || s.is_some_and(|s| s != index_s);
        if conflicts && !quiet {
            eprintln!("Note: using k={index_k}, s={index_s} from index (CLI k/s ignored)");
        }
        return Ok((index_k, index_s));
    }
    let (k, s) = (
        k.unwrap_or(DEFAULT_KMER_LENGTH),
        s.unwrap_or(DEFAULT_SMER_LENGTH),
    );
    validate_k_s(k, s)?;
    Ok((k, s))
}

/// Print metadata for a skope index of either kind (`skope index info`)
pub fn run_index_info(path: &Path) -> Result<()> {
    let start = std::time::Instant::now();
    match read_index_kind(path) {
        Some(IndexKind::Query) => query::print_query_index_info(path)?,
        Some(IndexKind::Classify) => classify::print_classification_index_info(path)?,
        None => {
            return Err(anyhow::anyhow!("{} is not a skope index", path.display()));
        }
    }
    eprintln!("Loaded index info in {:.2?}", start.elapsed());
    Ok(())
}

const SAMPLE_LIMIT_REACHED_MSG: &str = "sample base limit reached";

fn sample_limit_reached_io_error() -> std::io::Error {
    std::io::Error::new(std::io::ErrorKind::Interrupted, SAMPLE_LIMIT_REACHED_MSG)
}

fn is_sample_limit_error(err: &paraseq::Error) -> bool {
    match err {
        paraseq::Error::Io(io_err) => {
            io_err.kind() == std::io::ErrorKind::Interrupted
                && io_err.to_string() == SAMPLE_LIMIT_REACHED_MSG
        }
        _ => false,
    }
}

/// Open a buffered stream, treating `-` as stdin
fn open_stream(path: &Path) -> Result<BufReader<Box<dyn Read + Send>>> {
    let stream: Box<dyn Read + Send> = if path == Path::new("-") {
        Box::new(std::io::stdin())
    } else {
        Box::new(File::open(path).with_context(|| format!("Failed to open {}", path.display()))?)
    };
    Ok(BufReader::with_capacity(1 << 20, stream))
}

pub(crate) fn validate_index_output(path: Option<&Path>) -> Result<()> {
    if path.is_none_or(|p| p == Path::new("-")) && std::io::stdout().is_terminal() {
        anyhow::bail!(
            "Refusing to write a binary index to a terminal. Use -o FILE or redirect stdout"
        );
    }
    Ok(())
}

pub(crate) fn index_writer(path: Option<&Path>) -> Result<Box<dyn Write + Send>> {
    validate_index_output(path)?;
    output_writer(path.filter(|p| *p != Path::new("-")))
}

/// Buffered writer to a file, or stdout if `None`
pub(crate) fn output_writer(path: Option<&Path>) -> Result<Box<dyn Write + Send>> {
    Ok(match path {
        Some(path) => Box::new(BufWriter::new(File::create(path)?)),
        None => Box::new(BufWriter::new(std::io::stdout())),
    })
}

/// Create a spinner progress bar for status display, or None if quiet
fn create_spinner(quiet: bool) -> Result<Option<indicatif::ProgressBar>> {
    use indicatif::{ProgressBar, ProgressDrawTarget, ProgressStyle};

    if quiet {
        Ok(None)
    } else {
        let pb = ProgressBar::with_draw_target(None, ProgressDrawTarget::stderr());
        pb.set_style(
            ProgressStyle::default_spinner()
                .tick_strings(&["⠋", "⠙", "⠹", "⠸", "⠼", "⠴", "⠦", "⠧", "⠇", "⠏"])
                .template("{msg}")?,
        );
        Ok(Some(pb))
    }
}

/// Per-thread progress, merged into shared totals once per batch
#[derive(Clone)]
pub(crate) struct Progress {
    local: ProcessingStats,
    global: Arc<Mutex<ProcessingStats>>,
    spinner: Option<indicatif::ProgressBar>,
    label: &'static str,
    start: Instant,
    limit_bp: Option<u64>,
    limit_reached: bool,
}

impl Progress {
    /// Progress under `label`, with a spinner unless quiet, stopping near `limit_bp`
    pub(crate) fn new(label: &'static str, quiet: bool, limit_bp: Option<u64>) -> Result<Self> {
        let spinner = create_spinner(quiet)?;
        if let Some(spinner) = &spinner {
            spinner.set_message(format!("{label}: 0 seqs (0bp)"));
        }
        Ok(Self {
            local: ProcessingStats::default(),
            global: Arc::default(),
            spinner,
            label,
            start: Instant::now(),
            limit_bp,
            limit_reached: limit_bp == Some(0),
        })
    }

    /// Count records, failing once a flush has seen the base limit reached
    pub(crate) fn add(&mut self, seqs: u64, bp: u64) -> paraseq::Result<()> {
        if self.limit_reached {
            return Err(paraseq::Error::Io(sample_limit_reached_io_error()));
        }
        self.local.total_seqs += seqs;
        self.local.total_bp += bp;
        Ok(())
    }

    /// Merge into the shared totals, refreshing the spinner every 0.1 Gbp
    pub(crate) fn flush(&mut self) {
        let mut stats = self.global.lock();
        stats.total_seqs += std::mem::take(&mut self.local.total_seqs);
        stats.total_bp += std::mem::take(&mut self.local.total_bp);
        self.limit_reached = self.limit_bp.is_some_and(|limit| stats.total_bp >= limit);
        let reported = stats.total_bp / 100_000_000;
        if let Some(spinner) = &self.spinner
            && reported > stats.last_reported
        {
            stats.last_reported = reported;
            let secs = self.start.elapsed().as_secs_f64();
            spinner.set_message(format!(
                "{}: {} seqs ({}). {:.0} seqs/s ({})",
                self.label,
                stats.total_seqs,
                format_bp(stats.total_bp),
                stats.total_seqs as f64 / secs,
                format_bp_per_sec(stats.total_bp as f64 / secs)
            ));
        }
    }

    /// Clear the spinner and return the shared totals
    pub(crate) fn finish(&self) -> ProcessingStats {
        if let Some(spinner) = &self.spinner {
            spinner.finish_and_clear();
        }
        self.global.lock().clone()
    }
}

/// Feeds a `SeqProcessor` from paraseq's single and paired readers or CBQ, tracking progress
#[derive(Clone)]
struct Seqs<P> {
    processor: P,
    progress: Progress,
}

impl<P: SeqProcessor> Seqs<P> {
    fn process(&mut self, id: &[u8], seqs: &[&[u8]]) -> paraseq::Result<()> {
        let bp = seqs.iter().map(|seq| seq.len() as u64).sum();
        // A limit interrupts the reader before its normal worker completion hook
        if let Err(limit) = self.progress.add(seqs.len() as u64, bp) {
            self.processor.finish()?;
            return Err(limit);
        }
        self.processor.process(id, seqs)
    }

    fn flush(&mut self) -> paraseq::Result<()> {
        self.processor.flush()?;
        self.progress.flush();
        Ok(())
    }
}

impl<Rf: Record, P: SeqProcessor> ParallelProcessor<Rf> for Seqs<P> {
    fn process_record(&mut self, record: Rf) -> paraseq::Result<()> {
        self.process(record.id(), &[&record.seq()])
    }

    fn on_batch_complete(&mut self) -> paraseq::Result<()> {
        self.flush()
    }

    fn on_thread_complete(&mut self) -> paraseq::Result<()> {
        self.processor.finish()
    }
}

impl<Rf: Record, P: SeqProcessor> PairedParallelProcessor<Rf> for Seqs<P> {
    fn process_record_pair(&mut self, record1: Rf, record2: Rf) -> paraseq::Result<()> {
        self.process(record1.id(), &[&record1.seq(), &record2.seq()])
    }

    fn on_batch_complete(&mut self) -> paraseq::Result<()> {
        self.flush()
    }

    fn on_thread_complete(&mut self) -> paraseq::Result<()> {
        self.processor.finish()
    }
}

/// Dispatch by format and pairing, returning totals
pub(crate) fn process_input<P: SeqProcessor>(
    input: &Input,
    processor: P,
    progress: Progress,
    threads: usize,
) -> Result<ProcessingStats> {
    let threads = match threads {
        0 => rayon::current_num_threads(),
        n => n,
    };
    let open = |path: &Path| -> Result<_> {
        let (stream, workers) = Decompressed::with_threads(open_stream(path)?, threads)?;
        Ok((paraseq::fastx::Reader::new(stream)?, workers))
    };
    let mut seqs = Seqs {
        processor,
        progress,
    };
    // Mates keep fixed batches, since sizing by first record length can split pairs
    let result = handle_process_result(match input {
        Input::File(path) if is_cbq(path) => process_cbq(path, &seqs, threads),
        Input::File(path) => {
            let (mut reader, workers) = open(path)?;
            reader.update_batch_size_in_bp(1 << 20)?;
            reader.process_parallel(&mut seqs, workers)
        }
        Input::Interleaved(path) | Input::Paired(path, _) | Input::Paired(_, path)
            if is_cbq(path) =>
        {
            anyhow::bail!(
                "CBQ stores its own pairing, so {} takes neither --interleaved nor a mate",
                path.display()
            )
        }
        Input::Interleaved(path) => {
            let (reader, workers) = open(path)?;
            reader.process_parallel_interleaved(&mut seqs, workers)
        }
        Input::Paired(r1, r2) => {
            // Paraseq can already read the two mates concurrently
            let first = fastx_reader(open_stream(r1)?)?;
            let second = fastx_reader(open_stream(r2)?)?;
            first.process_parallel_paired(second, &mut seqs, threads)
        }
    });
    let stats = seqs.progress.finish();
    result.map(|()| stats)
}

/// Treat sample-limit interruptions as normal completion, unwrapping processor errors
fn handle_process_result(result: std::result::Result<(), paraseq::Error>) -> Result<()> {
    match result {
        Ok(()) => Ok(()),
        Err(e) if is_sample_limit_error(&e) => Ok(()),
        Err(e) => Err(processor_error(e)),
    }
}

/// Whether a file is BINSEQ CBQ (`.cbq`, or `.cba` without quality) by its magic bytes.
/// Never reads stdin or pipes, which are fastx
fn is_cbq(path: &Path) -> bool {
    let mut magic = [0; 7];
    path != Path::new("-")
        && !is_special_input_path(path)
        && File::open(path)
            .and_then(|mut file| file.read_exact(&mut magic))
            .is_ok()
        && &magic == cbq::FILE_MAGIC
}

/// Reader and records read so far, `None` once drained or failed
type CbqState = Mutex<Option<(cbq::Reader<BufReader<File>>, u64)>>;

/// Process CBQ like paraseq does fastx. Workers take compressed blocks in file order under a
/// lock, then decompress and process them alone, so faster cores take more blocks
fn process_cbq<P: SeqProcessor>(
    path: &Path,
    seqs: &Seqs<P>,
    threads: usize,
) -> paraseq::Result<()> {
    let reader = cbq::Reader::new(BufReader::new(File::open(path)?)).map_err(cbq_error)?;
    // Empty, carrying the file header
    let block = reader.block.clone();
    let state: CbqState = Mutex::new(Some((reader, 0)));
    std::thread::scope(|scope| {
        let workers: Vec<_> = (0..threads)
            .map(|_| {
                let (state, mut block, mut seqs) = (&state, block.clone(), seqs.clone());
                scope.spawn(move || {
                    let result = cbq_worker(path, state, &mut block, &mut seqs);
                    if result.is_err() {
                        *state.lock() = None;
                    }
                    result.and_then(|()| seqs.processor.finish())
                })
            })
            .collect();
        worst_result(
            workers
                .into_iter()
                .map(|worker| worker.join().expect("CBQ worker panicked")),
        )
    })
}

/// The first real error, else a limit interruption, else success. Consumes every result, so
/// joining workers through it cannot let a limit interruption hide another worker's error
fn worst_result(results: impl Iterator<Item = paraseq::Result<()>>) -> paraseq::Result<()> {
    results
        .filter_map(Result::err)
        .min_by_key(is_sample_limit_error)
        .map_or(Ok(()), Err)
}

/// Take, decompress and process blocks until the reader is drained or fails
fn cbq_worker<P: SeqProcessor>(
    path: &Path,
    state: &CbqState,
    block: &mut cbq::ColumnarBlock,
    seqs: &mut Seqs<P>,
) -> paraseq::Result<()> {
    loop {
        let range = {
            let mut state = state.lock();
            let Some((reader, records)) = state.as_mut() else {
                return Ok(());
            };
            let Some(header) = reader.read_block().map_err(cbq_error)? else {
                // Blocks end at EOF too, so only the index proves the file complete
                let indexed = reader.read_index().ok().flatten();
                if indexed.is_none_or(|index| index.num_records() as u64 != *records) {
                    return Err(anyhow::anyhow!(
                        "Truncated CBQ: {} lacks an index matching the {records} records read",
                        path.display()
                    )
                    .into());
                }
                *state = None;
                return Ok(());
            };
            std::mem::swap(block, &mut reader.block);
            *records += header.num_records;
            cbq::BlockRange::new(0, *records)
        };
        block.decompress_columns().map_err(cbq_error)?;
        for record in block.iter_records(range) {
            let mates = [record.sseq(), record.xseq()];
            seqs.process(record.sheader(), &mates[..1 + record.is_paired() as usize])?;
        }
        seqs.flush()?;
    }
}

fn cbq_error(err: binseq::Error) -> paraseq::Error {
    paraseq::Error::Process(Box::new(err))
}

const SEQ_EXTENSIONS: &[&str] = &[
    ".fasta",
    ".fa",
    ".fastq",
    ".fq",
    ".fasta.gz",
    ".fa.gz",
    ".fastq.gz",
    ".fq.gz",
    ".fasta.xz",
    ".fa.xz",
    ".fastq.xz",
    ".fq.xz",
    ".fasta.zst",
    ".fa.zst",
    ".fastq.zst",
    ".fq.zst",
    ".cbq",
    ".cba",
];

/// Whether a path has a recognised sequence file (fastx or CBQ) extension
pub fn is_seq_file(path: &Path) -> bool {
    let path_str = path.to_string_lossy().to_lowercase();
    SEQ_EXTENSIONS.iter().any(|ext| path_str.ends_with(ext))
}

/// One sequence group discovered under a target/class directory:
/// either a single top-level sequence file or all sequence files directly inside a subdirectory.
#[derive(Debug, Clone)]
pub struct TargetGroup {
    pub name: String,
    pub files: Vec<PathBuf>,
}

/// Discover sequence groups under a directory, one per top-level sequence file or subdirectory.
///
/// - Top-level sequence files are returned first (sorted), then top-level subdirectories (sorted).
/// - Each subdirectory must contain at least one sequence file directly inside it; nested
///   sub-subdirectories are not allowed and are rejected with an error.
/// - Hidden top-level entries and hidden files inside subdirectories are skipped.
/// - Duplicate derived group names (including `foo.fa` colliding with `foo/`) are rejected.
pub fn discover_target_groups(dir_path: &Path) -> Result<Vec<TargetGroup>> {
    let mut top_files: Vec<PathBuf> = Vec::new();
    let mut top_subdirs: Vec<PathBuf> = Vec::new();

    let entries = std::fs::read_dir(dir_path)
        .map_err(|e| anyhow::anyhow!("Failed to read directory: {}: {}", dir_path.display(), e))?;

    for entry in entries {
        let entry = entry.map_err(|e| {
            anyhow::anyhow!(
                "Failed to read directory entry in {}: {}",
                dir_path.display(),
                e
            )
        })?;
        let path = entry.path();

        if let Some(name) = path.file_name().and_then(|n| n.to_str())
            && name.starts_with('.')
        {
            continue;
        }

        let metadata = std::fs::metadata(&path)
            .map_err(|e| anyhow::anyhow!("Failed to access: {}: {}", path.display(), e))?;

        if metadata.is_dir() {
            top_subdirs.push(path);
        } else if metadata.is_file() && is_seq_file(&path) {
            top_files.push(path);
        }
    }

    top_files.sort();
    top_subdirs.sort();

    if top_files.is_empty() && top_subdirs.is_empty() {
        return Err(anyhow::anyhow!(
            "Directory contains no sequence files or subdirectories: {}",
            dir_path.display()
        ));
    }

    let mut groups: Vec<TargetGroup> = Vec::with_capacity(top_files.len() + top_subdirs.len());

    for file in top_files {
        groups.push(TargetGroup {
            name: derive_sample_name(&file, false),
            files: vec![file],
        });
    }

    for subdir in top_subdirs {
        let mut subdir_files: Vec<PathBuf> = Vec::new();

        let entries = std::fs::read_dir(&subdir).map_err(|e| {
            anyhow::anyhow!("Failed to read directory: {}: {}", subdir.display(), e)
        })?;

        for entry in entries {
            let entry = entry.map_err(|e| {
                anyhow::anyhow!(
                    "Failed to read directory entry in {}: {}",
                    subdir.display(),
                    e
                )
            })?;
            let path = entry.path();

            if let Some(name) = path.file_name().and_then(|n| n.to_str())
                && name.starts_with('.')
            {
                continue;
            }

            let metadata = std::fs::metadata(&path)
                .map_err(|e| anyhow::anyhow!("Failed to access: {}: {}", path.display(), e))?;

            if metadata.is_dir() {
                return Err(anyhow::anyhow!(
                    "Nested subdirectory not allowed in group directory '{}': {}. Group directories must contain only sequence files.",
                    subdir.display(),
                    path.display()
                ));
            }

            if metadata.is_file() && is_seq_file(&path) {
                subdir_files.push(path);
            }
        }

        if subdir_files.is_empty() {
            return Err(anyhow::anyhow!(
                "Group directory contains no sequence files: {}",
                subdir.display()
            ));
        }

        subdir_files.sort();
        groups.push(TargetGroup {
            name: derive_sample_name(&subdir, true),
            files: subdir_files,
        });
    }

    let mut seen = HashSet::new();
    for group in &groups {
        if !seen.insert(group.name.clone()) {
            return Err(anyhow::anyhow!(
                "Duplicate group name '{}' derived from directory entries. Top-level files and subdirectories must produce unique names (e.g. avoid 'foo.fa' next to 'foo/').",
                group.name
            ));
        }
    }

    Ok(groups)
}

/// Whether a path is a FIFO or process substitution
#[cfg(unix)]
pub fn is_special_input_path(path: &Path) -> bool {
    use std::os::unix::fs::FileTypeExt;
    let path_str = path.to_string_lossy();
    if path_str.starts_with("/dev/fd/") || path_str.starts_with("/proc/self/fd/") {
        return true;
    }
    if let Ok(metadata) = std::fs::metadata(path) {
        return metadata.file_type().is_fifo();
    }
    false
}

#[cfg(not(unix))]
pub fn is_special_input_path(_path: &Path) -> bool {
    false
}

/// Cheap sniff for sequence content: a plain `>`/`@` header, or compression or CBQ magic bytes.
/// Extensions are too varied to check (`.fna` and friends are legitimate), so this reads the
/// first bytes, purely to give a clear error for non-sequence files.
fn looks_like_seqs(path: &Path) -> bool {
    let mut buf = [0u8; 8];
    let Ok(mut file) = std::fs::File::open(path) else {
        return true; // let the reader report the real I/O error
    };
    let Ok(n) = file.read(&mut buf) else {
        return true;
    };
    let buf = &buf[..n];
    if Codec::sniff(buf).is_some() || buf.starts_with(cbq::FILE_MAGIC) {
        return true;
    }

    matches!(
        buf.iter().find(|b| !b.is_ascii_whitespace()),
        Some(b'>') | Some(b'@')
    )
}

/// What a `<TARGETS>` positional resolved to. `File` and `Directory` differ because
/// `--individual` splits the records of a file, but a directory's children already group it.
#[derive(Debug, Clone)]
pub enum TargetSource {
    /// Prebuilt `.sk` index of the expected kind
    Index(PathBuf),
    /// Sequence file or stdin, merged unless `--individual`
    File(TargetGroup),
    /// Directory grouped by top-level file or subdirectory
    Directory(Vec<TargetGroup>),
}

impl TargetSource {
    /// Groups to build, empty for a prebuilt index
    pub fn groups(&self) -> &[TargetGroup] {
        match self {
            Self::Index(_) => &[],
            Self::File(group) => std::slice::from_ref(group),
            Self::Directory(groups) => groups,
        }
    }

    /// Whether `--individual` should split records into groups
    pub fn splits_records(&self, individual: bool) -> bool {
        individual && matches!(self, Self::File(_))
    }
}

/// Name of the group formed from stdin
pub const STDIN_TARGET_NAME: &str = "stdin";

/// Whether a subcommand can take its targets from stdin. Only `index build-*` can:
/// elsewhere the samples already claim `-`, and there is only one stdin.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StdinTargets {
    Accept,
    Reject,
}

/// Resolve `<TARGETS>` for a subcommand expecting index kind `expect`
///
/// Accepts, in order: `-` (only where `stdin` is [`StdinTargets::Accept`]), a prebuilt `.sk`
/// index, a directory (one group per top-level sequence file or subdirectory), or a single
/// sequence file (one group). Pipes are always rejected, since sniffing one
/// consumes its first bytes.
pub fn resolve_targets(
    path: &Path,
    expect: IndexKind,
    stdin: StdinTargets,
) -> Result<TargetSource> {
    if path.to_string_lossy() == "-" {
        if stdin == StdinTargets::Reject {
            return Err(anyhow::anyhow!(
                "Targets cannot be read from stdin; `-` is accepted only for samples. \
                 Give a fastx/CBQ file, a directory of these, or a skope {expect} index."
            ));
        }
        return Ok(TargetSource::File(TargetGroup {
            name: STDIN_TARGET_NAME.to_string(),
            files: vec![path.to_path_buf()],
        }));
    }

    if is_special_input_path(path) {
        return Err(anyhow::anyhow!(
            "Targets cannot be read from a pipe ({}). \
             Give a fastx/CBQ file, a directory of these, or a skope {expect} index.",
            path.display()
        ));
    }

    if !path.exists() {
        return Err(anyhow::anyhow!("Path does not exist: {}", path.display()));
    }

    if let Some(kind) = read_index_kind(path) {
        if kind != expect {
            return Err(anyhow::anyhow!(
                "{} is a skope {kind} index, not a {expect} index",
                path.display()
            ));
        }
        return Ok(TargetSource::Index(path.to_path_buf()));
    }

    if path.is_dir() {
        return Ok(TargetSource::Directory(discover_target_groups(path)?));
    }

    if path.is_file() {
        if !looks_like_seqs(path) {
            return Err(anyhow::anyhow!(
                "{} is not a fastx/CBQ file, a directory of these, or a skope {expect} index",
                path.display()
            ));
        }
        return Ok(TargetSource::File(TargetGroup {
            name: derive_sample_name(path, false),
            files: vec![path.to_path_buf()],
        }));
    }

    Err(anyhow::anyhow!(
        "{} is neither a fastx/CBQ file, a directory of these, nor a skope {expect} index",
        path.display()
    ))
}

/// Find all sequence files in a directory (non-recursive, following symlinks)
pub fn find_seq_files(dir_path: &Path) -> Result<Vec<PathBuf>> {
    let mut files = Vec::new();

    let entries = std::fs::read_dir(dir_path)
        .map_err(|e| anyhow::anyhow!("Failed to read directory: {}: {}", dir_path.display(), e))?;

    for entry in entries {
        let entry = entry.map_err(|e| {
            anyhow::anyhow!(
                "Failed to read directory entry in {}: {}",
                dir_path.display(),
                e
            )
        })?;

        let path = entry.path();

        // Skip hidden files
        if let Some(name) = path.file_name().and_then(|n| n.to_str())
            && name.starts_with('.')
        {
            continue;
        }

        // Follow symlinks
        let metadata = std::fs::metadata(&path)
            .map_err(|e| anyhow::anyhow!("Failed to access: {}: {}", path.display(), e))?;

        if !metadata.is_file() {
            continue;
        }

        if is_seq_file(&path) {
            files.push(path);
        }
    }

    if files.is_empty() {
        return Err(anyhow::anyhow!(
            "Directory contains no sequence files: {}. Expected files with extensions: {}",
            dir_path.display(),
            SEQ_EXTENSIONS.join(", ")
        ));
    }

    files.sort();
    Ok(files)
}

/// Recursive sequence file hunting under a directory. Descends real subdirectories
/// only (symlinked dirs skipped, so cycles can't loop); hidden entries skipped.
pub fn find_seq_files_recursive(dir_path: &Path) -> Result<Vec<PathBuf>> {
    fn walk(dir: &Path, out: &mut Vec<PathBuf>) -> Result<()> {
        for entry in std::fs::read_dir(dir)? {
            let entry = entry?;
            let path = entry.path();
            if path
                .file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| n.starts_with('.'))
            {
                continue;
            }
            if entry.file_type()?.is_dir() {
                walk(&path, out)?;
            } else if is_seq_file(&path) {
                out.push(path);
            }
        }
        Ok(())
    }

    let mut files = Vec::new();
    walk(dir_path, &mut files)?;
    files.sort();
    if files.is_empty() {
        return Err(anyhow::anyhow!(
            "Directory contains no sequence files (recursively): {}",
            dir_path.display()
        ));
    }
    Ok(files)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn progress_limits_and_flushes_batches_once() {
        let mut worker = Progress::new("Sample", true, Some(301)).unwrap();
        let mut active = worker.clone();
        worker.add(2, 301).unwrap();
        worker.flush();
        worker.flush();
        assert_eq!(worker.finish().total_seqs, 2);
        assert!(worker.add(2, 301).is_err());

        active.add(2, 301).unwrap();
        active.flush();
        assert!(active.add(2, 301).is_err());
        assert_eq!(worker.finish().total_seqs, 4);
        assert_eq!(worker.finish().total_bp, 602);

        let mut zero = Progress::new("Sample", true, Some(0)).unwrap();
        assert!(zero.add(2, 301).is_err());
        zero.flush();
        assert_eq!(zero.finish().total_seqs, 0);
    }

    #[test]
    fn worst_result_prefers_real_errors_to_limits() {
        let limit = || Err(paraseq::Error::Io(sample_limit_reached_io_error()));
        let real = || Err(paraseq::Error::InvalidThreadCount);
        let worst = |results: Vec<_>| worst_result(results.into_iter());
        assert!(worst(vec![Ok(()), limit(), real()]).is_err_and(|e| !is_sample_limit_error(&e)));
        assert!(worst(vec![Ok(()), limit()]).is_err_and(|e| is_sample_limit_error(&e)));
        assert!(worst(vec![Ok(()), Ok(())]).is_ok());
    }
}
