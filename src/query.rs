use crate::kmers::{FracMinHash, Kdust, KmerVec, Kmers};
use crate::shards::{SHARDS, shard};
use crate::stats::{WILSON_Z_95, wilson_interval};
use crate::{
    DEFAULT_KMER_LENGTH, DEFAULT_SMER_LENGTH, INDEX_MAGIC, IndexKind, Input, ProcessingStats,
    RapidHashMap, RapidHashSet, SeqProcessor, check_index_complexity, format_bp, process_stream,
    read_index_entries, validate_complexity, validate_fraction, validate_k_s,
};
use anyhow::{Context, Result};
use parking_lot::Mutex;
use std::hash::Hash;
use std::io::{BufRead, Read, Write};
use std::sync::Arc;

#[cfg(feature = "cli")]
mod io;
#[cfg(feature = "cli")]
pub use io::{
    BuildQueryConfig, ContainmentConfig, print_query_index_info, read_query_index_meta,
    run_build_query, run_query,
};

/// Alias for abund counts
type CountDepth = u16;

type CountShard<K> = RapidHashMap<K, CountDepth>;
type CountMap<K> = Sharded<CountShard<K>>;

/// Sort order for results
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SortOrder {
    Original,    // Original order from reference file (default)
    Target,      // Alphabetical by target name
    Containment, // Descending by containment1 (highest first)
}

impl std::str::FromStr for SortOrder {
    type Err = anyhow::Error;

    fn from_str(sort: &str) -> Result<Self> {
        match sort {
            "input" => Ok(Self::Original),
            "target" => Ok(Self::Target),
            "containment" => Ok(Self::Containment),
            _ => Err(anyhow::anyhow!(
                "Invalid sort order {sort}: expected containment, target or input"
            )),
        }
    }
}

/// One table per on-disk shard
#[derive(Debug, Clone)]
struct Sharded<S>(Vec<S>);

impl<S: Default> Default for Sharded<S> {
    fn default() -> Self {
        Self((0..SHARDS).map(|_| S::default()).collect())
    }
}

impl<K: Copy + Eq + Hash + Into<u128>> Sharded<RapidHashSet<K>> {
    #[inline]
    fn contains(&self, key: &K) -> bool {
        self.0[shard(*key)].contains(key)
    }

    fn extend(&mut self, other: Self) {
        for (set, more) in self.0.iter_mut().zip(other.0) {
            set.extend(more);
        }
    }
}

#[derive(Debug, Clone)]
enum KmerSet {
    U64(Sharded<RapidHashSet<u64>>),
    U128(Sharded<RapidHashSet<u128>>),
}

impl KmerSet {
    fn new(kmer_length: u8) -> Self {
        if kmer_length <= 32 {
            Self::U64(Sharded::default())
        } else {
            Self::U128(Sharded::default())
        }
    }

    fn len(&self) -> usize {
        match self {
            Self::U64(sets) => sets.0.iter().map(RapidHashSet::len).sum(),
            Self::U128(sets) => sets.0.iter().map(RapidHashSet::len).sum(),
        }
    }

    fn extend(&mut self, other: Self) {
        match (self, other) {
            (Self::U64(a), Self::U64(b)) => a.extend(b),
            (Self::U128(a), Self::U128(b)) => a.extend(b),
            _ => unreachable!("k-mer widths must match"),
        }
    }
}

/// Distinct k-mers sorted by shard then k-mer
#[derive(Debug, Clone)]
struct TargetValues<T>(Vec<T>);

impl<T: Copy + Ord + Into<u128>> TargetValues<T> {
    fn key(value: T) -> (usize, T) {
        (shard(value), value)
    }

    fn new(mut values: Vec<T>) -> Self {
        if !values.is_sorted_by_key(|&value| Self::key(value)) {
            values.sort_unstable_by_key(|&value| Self::key(value));
        }
        values.dedup();
        Self(values)
    }

    fn from_sorted(values: Vec<T>) -> Option<Self> {
        values
            .is_sorted_by(|&a, &b| Self::key(a) < Self::key(b))
            .then_some(Self(values))
    }

    /// Join shards of distinct sorted k-mers, freeing each once copied
    #[cfg(feature = "cli")]
    fn from_shards(shards: Vec<Vec<T>>) -> Self {
        let mut values = Vec::with_capacity(shards.iter().map(Vec::len).sum());
        for shard in shards {
            values.extend_from_slice(&shard);
        }
        Self(values)
    }

    fn shard_values(&self, index: usize) -> &[T] {
        let start = self.0.partition_point(|&k| shard(k) < index);
        let tail = &self.0[start..];
        &tail[..tail.partition_point(|&k| shard(k) == index)]
    }

    fn iter(&self) -> impl Iterator<Item = &T> {
        self.0.iter()
    }

    fn len(&self) -> usize {
        self.0.len()
    }

    fn contains(&self, value: &T) -> bool {
        self.0
            .binary_search_by_key(&Self::key(*value), |&value| Self::key(value))
            .is_ok()
    }

    fn retain(&mut self, keep: impl FnMut(&T) -> bool) {
        self.0.retain(keep);
    }
}

#[derive(Debug, Clone)]
enum TargetKmers {
    U64(TargetValues<u64>),
    U128(TargetValues<u128>),
}

impl TargetKmers {
    fn len(&self) -> usize {
        match self {
            Self::U64(values) => values.len(),
            Self::U128(values) => values.len(),
        }
    }

    fn append(&mut self, other: Self) {
        match (self, other) {
            (Self::U64(a), Self::U64(mut b)) => a.0.append(&mut b.0),
            (Self::U128(a), Self::U128(mut b)) => a.0.append(&mut b.0),
            _ => unreachable!("record k-mers must have matching widths"),
        }
    }

    fn sort_dedup(self) -> Self {
        match self {
            Self::U64(values) => Self::U64(TargetValues::new(values.0)),
            Self::U128(values) => Self::U128(TargetValues::new(values.0)),
        }
    }
}

#[derive(Debug, Clone)]
enum PositionedKmers {
    U64(Vec<(u64, usize)>),
    U128(Vec<(u128, usize)>),
    Empty,
}

impl PositionedKmers {
    fn offset_positions(&mut self, offset: usize) {
        match self {
            PositionedKmers::U64(entries) => {
                for (_, position) in entries {
                    *position += offset;
                }
            }
            PositionedKmers::U128(entries) => {
                for (_, position) in entries {
                    *position += offset;
                }
            }
            PositionedKmers::Empty => {}
        }
    }

    fn extend(&mut self, other: PositionedKmers) {
        match self {
            PositionedKmers::U64(a) => match other {
                PositionedKmers::U64(b) => a.extend(b),
                PositionedKmers::Empty => {}
                _ => panic!("Cannot extend PositionedKmers: mismatched variants"),
            },
            PositionedKmers::U128(a) => match other {
                PositionedKmers::U128(b) => a.extend(b),
                PositionedKmers::Empty => {}
                _ => panic!("Cannot extend PositionedKmers: mismatched variants"),
            },
            PositionedKmers::Empty => *self = other,
        }
    }

    fn retain_in_set(&mut self, kmers: &TargetKmers) {
        match (self, kmers) {
            (PositionedKmers::U64(entries), TargetKmers::U64(set)) => {
                entries.retain(|(kmer, _)| set.contains(kmer));
            }
            (PositionedKmers::U128(entries), TargetKmers::U128(set)) => {
                entries.retain(|(kmer, _)| set.contains(kmer));
            }
            (PositionedKmers::Empty, _) => {}
            _ => panic!("Cannot filter PositionedKmers: mismatched variants"),
        }
    }

    fn len(&self) -> usize {
        match self {
            PositionedKmers::U64(entries) => entries.len(),
            PositionedKmers::U128(entries) => entries.len(),
            PositionedKmers::Empty => 0,
        }
    }
}

#[derive(Debug, Clone)]
struct TargetInfo {
    name: String,
    length: usize,
    kmers: TargetKmers,
    positioned_kmers: PositionedKmers,
}

#[derive(Debug)]
struct ContainmentResult {
    target: String,
    length: usize,
    target_kmers: usize,
    containment1_hits: usize,
    containment1: f64,
    ani_est: Option<f64>,
    median_nz_abundance: f64,
    hits_at_threshold: Vec<usize>, // aligned with thresholds
}

#[derive(Debug)]
struct TotalStats {
    target_kmers: usize,
    total_containment1_hits: usize,
    total_containment1: f64,
    total_seqs_processed: u64,
    total_bp_processed: u64,
    total_hits_at_threshold: Vec<usize>,
}

/// Results for a single sample in multi-sample mode
#[derive(Debug)]
struct SampleResults {
    sample_name: String,
    targets: Vec<ContainmentResult>,
    total_stats: TotalStats,
}

fn normalize_abundance_thresholds(thresholds: &[usize]) -> Vec<usize> {
    let mut thresholds: Vec<usize> = thresholds
        .iter()
        .map(|&threshold| threshold.min(usize::from(CountDepth::MAX)))
        .filter(|&threshold| threshold > 1)
        .collect();
    thresholds.sort_unstable();
    thresholds.dedup();
    thresholds
}

/// Processor for collecting target sequence records with k-mers
#[derive(Clone)]
struct TargetsProcessor {
    kmers: Kmers,
    fmh: FracMinHash,
    kdust: Kdust,
    positions: Vec<usize>,
    targets: Arc<Mutex<Vec<TargetInfo>>>,
    collect_positions: bool,
}

impl TargetsProcessor {
    fn new(
        kmer_length: u8,
        smer_length: u8,
        fmh: FracMinHash,
        kdust: Kdust,
        collect_positions: bool,
    ) -> Self {
        Self {
            kmers: Kmers::new(kmer_length, smer_length),
            fmh,
            kdust,
            positions: Vec::new(),
            targets: Arc::default(),
            collect_positions,
        }
    }
}

impl SeqProcessor for TargetsProcessor {
    fn process(&mut self, id: &[u8], seqs: &[&[u8]]) -> paraseq::Result<()> {
        let mut positions = self.collect_positions.then_some(&mut self.positions);
        let values = match positions.as_deref_mut() {
            Some(positions) => self.kmers.pool_with_positions(seqs, positions),
            None => self.kmers.pool(seqs),
        };
        self.fmh.retain(values, positions.as_deref_mut());
        self.kdust.retain(values, positions);

        // Build unique k-mer set for this target
        let kmers = match &*values {
            KmerVec::U64(vec) => TargetKmers::U64(TargetValues::new(vec.clone())),
            KmerVec::U128(vec) => TargetKmers::U128(TargetValues::new(vec.clone())),
        };

        let positioned_kmers = if self.collect_positions {
            match &*values {
                KmerVec::U64(vec) => PositionedKmers::U64(
                    vec.iter()
                        .copied()
                        .zip(self.positions.iter().copied())
                        .collect(),
                ),
                KmerVec::U128(vec) => PositionedKmers::U128(
                    vec.iter()
                        .copied()
                        .zip(self.positions.iter().copied())
                        .collect(),
                ),
            }
        } else {
            PositionedKmers::Empty
        };

        self.targets.lock().push(TargetInfo {
            name: String::from_utf8_lossy(id).to_string(),
            length: seqs.iter().map(|seq| seq.len()).sum(),
            kmers,
            positioned_kmers,
        });

        Ok(())
    }
}

/// Merge multiple TargetInfos into one with the given name
fn merge_targets(targets: Vec<TargetInfo>, name: String) -> Result<TargetInfo> {
    if targets.is_empty() {
        return Err(anyhow::anyhow!("No targets to merge for '{}'", name));
    }

    let mut iter = targets.into_iter();
    let mut merged = iter.next().unwrap();
    merged.name = name;

    let needs_dedup = iter.len() > 0;
    for t in iter {
        let offset = merged.length;
        let mut positioned_kmers = t.positioned_kmers;
        positioned_kmers.offset_positions(offset);
        merged.kmers.append(t.kmers);
        merged.positioned_kmers.extend(positioned_kmers);
        merged.length += t.length;
    }
    if needs_dedup {
        merged.kmers = merged.kmers.sort_dedup();
    }

    Ok(merged)
}

/// Targets of one group. A lone file's records stay apart under `--individual`, or when there is
/// only one, keeping their names. Otherwise they merge under the group's name
fn group_targets(
    targets: Vec<TargetInfo>,
    name: &str,
    lone_file: bool,
    individual: bool,
) -> Result<Vec<TargetInfo>> {
    if lone_file && (individual || targets.len() <= 1) {
        Ok(targets)
    } else {
        Ok(vec![merge_targets(targets, name.to_string())?])
    }
}

/// Warning naming any targets without k-mers
fn empty_targets_warning(targets: &[TargetInfo]) -> Option<String> {
    let empty: Vec<&str> = targets
        .iter()
        .filter(|t| t.kmers.len() == 0)
        .map(|t| t.name.as_str())
        .collect();
    if empty.is_empty() {
        return None;
    }

    const SHOWN: usize = 3;
    let named = empty
        .iter()
        .take(SHOWN)
        .copied()
        .collect::<Vec<_>>()
        .join(", ");
    let more = match empty.len().saturating_sub(SHOWN) {
        0 => String::new(),
        n => format!(" and {n} more"),
    };
    Some(format!(
        "Warning: {} of {} targets yielded no k-mers: {named}{more}",
        empty.len(),
        targets.len()
    ))
}

/// QuerySession writes directly to its own shards, native workers buffer hits
trait CountHits<K>: Clone + Send {
    fn hit(&mut self, key: K);
    fn finish(&mut self) {}
}

fn add_count<K: Eq + Hash>(map: &mut CountShard<K>, key: K, count: CountDepth) {
    let entry = map.entry(key).or_default();
    *entry = entry.saturating_add(count);
}

impl<K: Copy + Eq + Hash + Into<u128> + Send> CountHits<K> for CountMap<K> {
    fn hit(&mut self, key: K) {
        add_count(&mut self.0[shard(key)], key, 1);
    }
}

impl<K: Copy + Eq + Hash + Into<u128>> CountMap<K> {
    #[inline]
    fn get(&self, key: &K) -> Option<&CountDepth> {
        self.0[shard(*key)].get(key)
    }

    fn into_kmers(self) -> Sharded<RapidHashSet<K>> {
        Sharded(
            self.0
                .into_iter()
                .map(|map| map.into_keys().collect())
                .collect(),
        )
    }
}

#[derive(Clone)]
enum Counts<S, L> {
    U64(S),
    U128(L),
}

type AbundanceMap = Counts<CountMap<u64>, CountMap<u128>>;

impl AbundanceMap {
    fn new(kmer_length: u8) -> Self {
        if kmer_length <= 32 {
            Self::U64(CountMap::default())
        } else {
            Self::U128(CountMap::default())
        }
    }

    fn len(&self) -> usize {
        match self {
            Self::U64(map) => map.0.iter().map(CountShard::len).sum(),
            Self::U128(map) => map.0.iter().map(CountShard::len).sum(),
        }
    }

    fn into_kmers(self) -> KmerSet {
        match self {
            Self::U64(map) => KmerSet::U64(map.into_kmers()),
            Self::U128(map) => KmerSet::U128(map.into_kmers()),
        }
    }
}

/// Bases pooled per k-mer extraction, whose fixed cost per call dominates short reads
const POOL_BP: usize = 1 << 16;

#[derive(Clone)]
struct CountProcessor<S, L> {
    kmers: Kmers,
    targets: Arc<KmerSet>,
    counts: Counts<S, L>,
    // Records joined by N, which no k-mer spans
    pooled: Vec<u8>,
    // End of each pair in `pooled`, empty for unpaired records
    ends: Vec<usize>,
    positions: Vec<usize>,
}

impl<S: CountHits<u64>, L: CountHits<u128>> CountProcessor<S, L> {
    fn new(kmers: Kmers, targets: Arc<KmerSet>, counts: Counts<S, L>) -> Self {
        Self {
            kmers,
            targets,
            counts,
            pooled: Vec::new(),
            ends: Vec::new(),
            positions: Vec::new(),
        }
    }

    /// Count a sequence holding the pairs that end at `ends`, or unpaired records
    fn count(&mut self, seq: &[u8]) {
        let Self {
            kmers,
            targets,
            counts,
            ends,
            positions,
            ..
        } = self;
        let kmers = if ends.is_empty() {
            kmers.fill(seq)
        } else {
            kmers.fill_with_positions(seq, positions)
        };
        match (kmers, &**targets, counts) {
            (KmerVec::U64(kmers), KmerSet::U64(targets), Counts::U64(counts)) => {
                count_target_kmers(kmers, positions, ends, targets, counts)
            }
            (KmerVec::U128(kmers), KmerSet::U128(targets), Counts::U128(counts)) => {
                count_target_kmers(kmers, positions, ends, targets, counts)
            }
            _ => unreachable!("k-mer width does not match targets"),
        }
        ends.clear();
    }

    fn count_pooled(&mut self) {
        let mut pooled = std::mem::take(&mut self.pooled);
        self.count(&pooled);
        pooled.clear();
        self.pooled = pooled;
    }
}

impl<S: CountHits<u64>, L: CountHits<u128>> SeqProcessor for CountProcessor<S, L> {
    fn process(&mut self, _id: &[u8], seqs: &[&[u8]]) -> paraseq::Result<()> {
        let paired = seqs.len() > 1;
        // Long records gain nothing from pooling
        let long = !paired && seqs[0].len() >= POOL_BP;
        if long || paired == self.ends.is_empty() {
            self.count_pooled();
        }
        if long {
            self.count(seqs[0]);
            return Ok(());
        }
        for seq in seqs {
            self.pooled.extend_from_slice(seq);
            self.pooled.push(b'N');
        }
        if paired {
            self.ends.push(self.pooled.len());
        }
        if self.pooled.len() >= POOL_BP {
            self.count_pooled();
        }
        Ok(())
    }

    fn flush(&mut self) -> paraseq::Result<()> {
        self.count_pooled();
        Ok(())
    }

    fn finish(&mut self) -> paraseq::Result<()> {
        self.count_pooled();
        match &mut self.counts {
            Counts::U64(counts) => counts.finish(),
            Counts::U128(counts) => counts.finish(),
        }
        Ok(())
    }
}

/// Count occurrences, or distinct hits within each pair ending at `ends`
fn count_target_kmers<K: Copy + Ord + Hash + Into<u128>>(
    kmers: &[K],
    positions: &[usize],
    ends: &[usize],
    targets: &Sharded<RapidHashSet<K>>,
    counts: &mut impl CountHits<K>,
) {
    if ends.is_empty() {
        for &key in kmers {
            if targets.contains(&key) {
                counts.hit(key);
            }
        }
        return;
    }
    let mut pair = 0;
    let mut hits = Vec::new();
    for (&key, &pos) in kmers.iter().zip(positions) {
        if targets.contains(&key) {
            while pos >= ends[pair] {
                pair += 1;
            }
            hits.push((pair, key));
        }
    }
    hits.sort_unstable();
    hits.dedup();
    for (_, key) in hits {
        counts.hit(key);
    }
}

const MIN_TARGET_KMERS_FOR_ANI_ADJUSTMENT: usize = 50;
const MIN_NONZERO_KMERS_FOR_ANI_ADJUSTMENT: usize = 25;
const MIN_DEPTH_BIN_FOR_ANI_ADJUSTMENT: usize = 3;
const MAX_MEDIAN_DEPTH_FOR_ANI_ADJUSTMENT: f64 = 2.0;
// Gates for displaying an ANI estimate: minimum target k-mers and minimum ANI
const MIN_TARGET_KMERS_FOR_ANI_DISPLAY: usize = 50;
const MIN_ANI_FOR_DISPLAY: f64 = 0.90;

/// Estimate coverage from sorted nonzero depths
fn estimate_lambda(
    depths: &[CountDepth],
    target_kmers: usize,
    median_nz_abundance: f64,
) -> Option<f64> {
    if target_kmers < MIN_TARGET_KMERS_FOR_ANI_ADJUSTMENT
        || depths.len() < MIN_NONZERO_KMERS_FOR_ANI_ADJUSTMENT
        || median_nz_abundance > MAX_MEDIAN_DEPTH_FOR_ANI_ADJUSTMENT
    {
        return None;
    }

    // max_by_key breaks ties in favour of the higher depth
    let mode = depths.chunk_by(|a, b| a == b).max_by_key(|bin| bin.len())?;
    let next = mode[0].checked_add(1)?;
    let next_count = depths.partition_point(|&d| d <= next) - depths.partition_point(|&d| d < next);
    if mode.len() < MIN_DEPTH_BIN_FOR_ANI_ADJUSTMENT
        || next_count < MIN_DEPTH_BIN_FOR_ANI_ADJUSTMENT
    {
        return None;
    }
    Some(next_count as f64 / mode.len() as f64 * next as f64)
}

fn ani_estimate(
    containment: f64,
    kmer_length: u8,
    lambda: Option<f64>,
    target_kmers: usize,
) -> Option<f64> {
    // Need enough k-mers and at least one contained k-mer
    if kmer_length == 0 || target_kmers < MIN_TARGET_KMERS_FOR_ANI_DISPLAY || containment <= 0.0 {
        return None;
    }

    // Correct for k-mers unseen at Poisson coverage lambda, detected with P = 1 - e^-lambda
    let kmer_identity = lambda
        .map_or(containment, |lambda| containment / (1.0 - (-lambda).exp()))
        .min(1.0);

    let ani = kmer_identity.powf(1.0 / kmer_length as f64);

    // Suppress low-confidence estimates
    (ani >= MIN_ANI_FOR_DISPLAY).then_some(ani)
}

/// Hits as a fraction of target k-mers, 0 for an empty target
fn fraction(hits: usize, target_kmers: usize) -> f64 {
    if target_kmers == 0 {
        0.0
    } else {
        hits as f64 / target_kmers as f64
    }
}

fn calculate_containment_statistics(
    target: &TargetInfo,
    counts: &AbundanceMap,
    abundance_thresholds: &[usize],
    kmer_length: u8,
    confidence: bool,
) -> ContainmentResult {
    let target_kmers = target.kmers.len();

    // Only hits have entries in the count map
    let mut depths: Vec<CountDepth> = match (&target.kmers, counts) {
        (TargetKmers::U64(set), AbundanceMap::U64(map)) => set
            .iter()
            .filter_map(|kmer| map.get(kmer).copied())
            .collect(),
        (TargetKmers::U128(set), AbundanceMap::U128(map)) => set
            .iter()
            .filter_map(|kmer| map.get(kmer).copied())
            .collect(),
        _ => unreachable!("k-mer width does not match abundance map"),
    };
    depths.sort_unstable();
    let hits = depths.len();
    let containment1 = fraction(hits, target_kmers);
    let median_nz_abundance = if hits == 0 {
        0.0
    } else {
        (depths[(hits - 1) / 2] as f64 + depths[hits / 2] as f64) / 2.0
    };

    let ani_est = if confidence {
        let lambda = estimate_lambda(&depths, target_kmers, median_nz_abundance);
        ani_estimate(containment1, kmer_length, lambda, target_kmers)
    } else {
        None
    };

    let hits_at_threshold = abundance_thresholds
        .iter()
        .map(|&threshold| hits - depths.partition_point(|&d| usize::from(d) < threshold))
        .collect();

    ContainmentResult {
        target: target.name.clone(),
        length: target.length,
        target_kmers,
        containment1_hits: hits,
        containment1,
        ani_est,
        median_nz_abundance,
        hits_at_threshold,
    }
}

impl SampleResults {
    /// Results of one sample, totalled over its targets
    fn new(
        sample_name: String,
        targets: Vec<ContainmentResult>,
        abundance_thresholds: &[usize],
        total_seqs_processed: u64,
        total_bp_processed: u64,
    ) -> Self {
        let target_kmers: usize = targets.iter().map(|r| r.target_kmers).sum();
        let total_containment1_hits: usize = targets.iter().map(|r| r.containment1_hits).sum();
        let total_containment1 = fraction(total_containment1_hits, target_kmers);

        // Sum integer hits to avoid float truncation
        let total_hits_at_threshold = (0..abundance_thresholds.len())
            .map(|i| targets.iter().map(|r| r.hits_at_threshold[i]).sum())
            .collect();

        Self {
            sample_name,
            targets,
            total_stats: TotalStats {
                target_kmers,
                total_containment1_hits,
                total_containment1,
                total_seqs_processed,
                total_bp_processed,
                total_hits_at_threshold,
            },
        }
    }
}

/// Summary of a counted stream, less its rate
fn counted_summary(label: &str, stats: &ProcessingStats, found: usize, total: usize) -> String {
    format!(
        "{label}: {} records ({}), found {found} of {total} distinct target k-mers",
        stats.total_seqs,
        format_bp(stats.total_bp)
    )
}

/// Each target contributes distinct keys, so repeated values span targets
fn union_shards<const PARALLEL: bool, K: Copy + Ord + Hash + Into<u128> + Send>(
    targets: &[TargetInfo],
    discriminatory: bool,
    values: impl Fn(&TargetKmers) -> &TargetValues<K> + Sync,
) -> (Sharded<RapidHashSet<K>>, usize) {
    let build = |index| {
        if let [target] = targets {
            let keys = values(&target.kmers).shard_values(index);
            return (keys.iter().copied().collect(), 0);
        }
        let mut keys = Vec::new();
        for target in targets {
            keys.extend_from_slice(values(&target.kmers).shard_values(index));
        }
        keys.sort_unstable();
        let runs = || keys.chunk_by(|a, b| a == b);
        let shared = runs().filter(|run| run.len() > 1).count();
        let set = if discriminatory {
            runs()
                .filter(|run| run.len() == 1)
                .map(|run| run[0])
                .collect()
        } else {
            keys.dedup();
            keys.into_iter().collect()
        };
        (set, shared)
    };

    #[cfg(feature = "cli")]
    let parts: Vec<_> = if PARALLEL {
        use rayon::prelude::*;
        (0..SHARDS).into_par_iter().map(build).collect()
    } else {
        (0..SHARDS).map(build).collect()
    };
    #[cfg(not(feature = "cli"))]
    let parts: Vec<_> = (0..SHARDS).map(build).collect();

    let shared = parts.iter().map(|(_, count)| count).sum();
    (
        Sharded(parts.into_iter().map(|(set, _)| set).collect()),
        shared,
    )
}

/// Build the union and count shared keys together, keeping QuerySession single-threaded
fn prepare_targets<const PARALLEL: bool>(
    targets: &mut [TargetInfo],
    kmer_length: u8,
    discriminatory: bool,
) -> (KmerSet, usize) {
    let (union, shared) = if kmer_length <= 32 {
        let (sets, shared) =
            union_shards::<PARALLEL, _>(targets, discriminatory, |kmers| match kmers {
                TargetKmers::U64(values) => values,
                _ => unreachable!(),
            });
        (KmerSet::U64(sets), shared)
    } else {
        let (sets, shared) =
            union_shards::<PARALLEL, _>(targets, discriminatory, |kmers| match kmers {
                TargetKmers::U128(values) => values,
                _ => unreachable!(),
            });
        (KmerSet::U128(sets), shared)
    };
    if discriminatory && shared > 0 {
        filter_targets(targets, &union, true);
    }
    (union, shared)
}

/// Keep members of a discriminatory union or exclude members of a background set
fn filter_targets(targets: &mut [TargetInfo], set: &KmerSet, keep_members: bool) {
    for target in targets {
        match (&mut target.kmers, set) {
            (TargetKmers::U64(values), KmerSet::U64(keys)) => {
                values.retain(|key| keys.contains(key) == keep_members);
            }
            (TargetKmers::U128(values), KmerSet::U128(keys)) => {
                values.retain(|key| keys.contains(key) == keep_members);
            }
            _ => unreachable!("k-mer widths must match"),
        }
        target.positioned_kmers.retain_in_set(&target.kmers);
    }
}

/// The targets summary line
fn targets_summary(
    targets: &[TargetInfo],
    discriminatory: bool,
    shared_kmers: usize,
    unique_across_all: usize,
) -> String {
    let total_unique_kmers: usize = targets.iter().map(|t| t.kmers.len()).sum();
    let total_bp: usize = targets.iter().map(|t| t.length).sum();
    if discriminatory {
        format!(
            "Targets: {} records ({}), {} discriminatory k-mers ({} shared k-mers dropped)",
            targets.len(),
            format_bp(total_bp as u64),
            total_unique_kmers,
            shared_kmers
        )
    } else {
        let shared_pct = if unique_across_all > 0 {
            shared_kmers as f64 / unique_across_all as f64 * 100.0
        } else {
            0.0
        };
        format!(
            "Targets: {} records ({}), {} k-mers, of which {} ({:.1}%) shared by multiple targets",
            targets.len(),
            format_bp(total_bp as u64),
            total_unique_kmers,
            shared_kmers,
            shared_pct
        )
    }
}

// ── Query index (.sk, kind = query) ─────────────────────────────────────────
// Header + wincode metadata, then per target `count` raw entries of `ceil(k/4)` value
// bytes, each with a trailing u32 position when positions are stored. Positionless entries
// ascend strictly by shard then k-mer
const QUERY_INDEX_VERSION: u8 = 2;
const QUERY_INDEX_FLAG_POSITIONS: u8 = 0b001;
const QUERY_INDEX_FLAG_BACKGROUND: u8 = 0b010;

// magic, kind, version, k, s, flags, n_targets, fraction (FracMinHash), complexity (kdust)
type QueryIndexHeader = ([u8; 4], u8, u8, u8, u8, u8, u32, f64, f32);
type QueryIndexMeta = Vec<(String, u64, u64)>; // (name, length, entry_count)

struct QueryIndex {
    kmer_length: u8,
    smer_length: u8,
    flags: u8,
    fraction: f64,
    complexity: f32,
    targets: Vec<TargetInfo>,
}

impl QueryIndex {
    /// Reject an index without positions when they are needed
    fn require_positions(&self, needed: bool) -> Result<()> {
        if needed && self.flags & QUERY_INDEX_FLAG_POSITIONS == 0 {
            return Err(anyhow::anyhow!(
                "Query index built without --positions; cannot use --dump-kmers"
            ));
        }
        Ok(())
    }
}

/// Reject a fraction that disagrees with a prebuilt index's.
/// Exact comparison: a CLI-parsed float round-trips through the header bit-identically
fn check_index_fraction(fraction: f64, index_fraction: f64) -> Result<()> {
    if fraction < 1.0 && fraction != index_fraction {
        return Err(anyhow::anyhow!(
            "--fraction {fraction} conflicts with the query index's fraction {index_fraction}; omit --fraction to use the index's"
        ));
    }
    Ok(())
}

fn validate_query_index_header(magic: &[u8; 4], kind: u8, version: u8) -> Result<()> {
    if magic != INDEX_MAGIC || IndexKind::from_byte(kind) != Some(IndexKind::Query) {
        return Err(anyhow::anyhow!("Not a skope query index"));
    }
    if version != QUERY_INDEX_VERSION {
        return Err(anyhow::anyhow!(
            "Unsupported query index version: {version} (expected {QUERY_INDEX_VERSION})"
        ));
    }
    Ok(())
}

/// Serialise targets as a query index
fn write_query_index(
    writer: &mut dyn Write,
    targets: &[TargetInfo],
    kmer_length: u8,
    smer_length: u8,
    fraction: f64,
    complexity: f32,
    flags: u8,
) -> Result<()> {
    let has_positions = flags & QUERY_INDEX_FLAG_POSITIONS != 0;
    let kmer_bytes = (kmer_length as usize).div_ceil(4);

    if has_positions && targets.iter().any(|t| t.length > u32::MAX as usize) {
        return Err(anyhow::anyhow!(
            "Target exceeds {} bp; positions cannot be stored (build without --positions)",
            u32::MAX
        ));
    }

    let meta: QueryIndexMeta = targets
        .iter()
        .map(|t| {
            let count = if has_positions {
                t.positioned_kmers.len()
            } else {
                t.kmers.len()
            } as u64;
            (t.name.clone(), t.length as u64, count)
        })
        .collect();

    let header: QueryIndexHeader = (
        *INDEX_MAGIC,
        IndexKind::Query as u8,
        QUERY_INDEX_VERSION,
        kmer_length,
        smer_length,
        flags,
        targets.len() as u32,
        fraction,
        complexity,
    );
    writer
        .write_all(&wincode::serialize(&header).context("Failed to encode query index header")?)?;
    writer
        .write_all(&wincode::serialize(&meta).context("Failed to encode query index metadata")?)?;

    for t in targets {
        if has_positions {
            match &t.positioned_kmers {
                PositionedKmers::U64(entries) => {
                    for &(v, pos) in entries {
                        writer.write_all(&v.to_le_bytes()[..kmer_bytes])?;
                        writer.write_all(&(pos as u32).to_le_bytes())?;
                    }
                }
                PositionedKmers::U128(entries) => {
                    for &(v, pos) in entries {
                        writer.write_all(&v.to_le_bytes()[..kmer_bytes])?;
                        writer.write_all(&(pos as u32).to_le_bytes())?;
                    }
                }
                PositionedKmers::Empty => {}
            }
        } else {
            match &t.kmers {
                TargetKmers::U64(set) => {
                    for &v in set.iter() {
                        writer.write_all(&v.to_le_bytes()[..kmer_bytes])?;
                    }
                }
                TargetKmers::U128(set) => {
                    for &v in set.iter() {
                        writer.write_all(&v.to_le_bytes()[..kmer_bytes])?;
                    }
                }
            }
        }
    }
    writer.flush()?;
    Ok(())
}

/// Deserialise a query index
fn read_query_index(mut reader: impl std::io::Seek + Read, byte_len: u64) -> Result<QueryIndex> {
    use wincode::io::std_read::ReadAdapter;

    let (magic, kind, version, kmer_length, smer_length, flags, n_targets, fraction, complexity): QueryIndexHeader =
        wincode::deserialize_from(ReadAdapter::new(&mut reader)).context("Failed to decode query index header")?;
    validate_query_index_header(&magic, kind, version)?;
    validate_k_s(kmer_length, smer_length)?;

    let meta: QueryIndexMeta = wincode::deserialize_from(ReadAdapter::new(&mut reader))
        .context("Failed to decode query index metadata")?;
    anyhow::ensure!(
        meta.len() == n_targets as usize,
        "Query index target count mismatch"
    );

    let has_positions = flags & QUERY_INDEX_FLAG_POSITIONS != 0;
    let kmer_bytes = (kmer_length as usize).div_ceil(4);
    let entry_size = kmer_bytes + if has_positions { 4 } else { 0 };
    let mut remaining = byte_len.saturating_sub(reader.stream_position()?);
    for (_, _, count) in &meta {
        anyhow::ensure!(
            *count <= remaining / entry_size as u64,
            "Query index truncated"
        );
        remaining -= count * entry_size as u64;
    }

    let mut targets = Vec::with_capacity(meta.len());
    for (name, length, count) in meta {
        let count = usize::try_from(count).context("Too many query index entries")?;
        let (kmers, positioned_kmers) = if kmer_length <= 32 {
            let (values, positions) = read_query_entries(
                &mut reader,
                count,
                kmer_bytes,
                has_positions,
                u64::from_le_bytes,
            )?;
            (
                TargetKmers::U64(values),
                positions.map_or(PositionedKmers::Empty, PositionedKmers::U64),
            )
        } else {
            let (values, positions) = read_query_entries(
                &mut reader,
                count,
                kmer_bytes,
                has_positions,
                u128::from_le_bytes,
            )?;
            (
                TargetKmers::U128(values),
                positions.map_or(PositionedKmers::Empty, PositionedKmers::U128),
            )
        };
        targets.push(TargetInfo {
            name,
            length: usize::try_from(length).context("Query index target length is too large")?,
            kmers,
            positioned_kmers,
        });
    }

    Ok(QueryIndex {
        kmer_length,
        smer_length,
        flags,
        fraction,
        complexity,
        targets,
    })
}

type QueryEntries<T> = (TargetValues<T>, Option<Vec<(T, usize)>>);

fn read_query_entries<T: Copy + Into<u128> + Ord, const N: usize>(
    reader: &mut impl Read,
    count: usize,
    kmer_bytes: usize,
    has_positions: bool,
    decode: impl Fn([u8; N]) -> T,
) -> Result<QueryEntries<T>> {
    let mut values = Vec::with_capacity(count);
    let mut positions = has_positions.then(|| Vec::with_capacity(count));
    let entry_size = kmer_bytes + if has_positions { 4 } else { 0 };
    let mut value = [0; N];
    read_index_entries(reader, count, entry_size, |entry| {
        value[..kmer_bytes].copy_from_slice(&entry[..kmer_bytes]);
        let kmer = decode(value);
        values.push(kmer);
        if let Some(positions) = &mut positions {
            let pos = u32::from_le_bytes(entry[kmer_bytes..entry_size].try_into().unwrap());
            positions.push((kmer, pos as usize));
        }
    })
    .context("Failed to read query index entry")?;
    let values = if has_positions {
        TargetValues::new(values)
    } else {
        TargetValues::from_sorted(values).context("Query index entries are out of order")?
    };
    Ok((values, positions))
}

/// Sort containment results based on the specified sort order (per-sample sorting)
fn sort_results(results: &mut [ContainmentResult], sort_order: SortOrder) {
    match sort_order {
        SortOrder::Original => {
            // No sorting needed - keep original order
        }
        SortOrder::Target => {
            results.sort_by(|a, b| a.target.cmp(&b.target));
        }
        SortOrder::Containment => {
            // Sort by containment descending (highest first)
            results.sort_by(|a, b| {
                b.containment1
                    .partial_cmp(&a.containment1)
                    .unwrap_or(std::cmp::Ordering::Equal)
            });
        }
    }
}

/// Format a Wilson 95% confidence interval for a containment proportion as
/// `low-high` bounds (e.g. `0.49010-0.94330`).
fn format_containment_ci(hits: usize, target_kmers: usize) -> String {
    let (lo, hi) = wilson_interval(hits, target_kmers, WILSON_Z_95);
    format!("{:.3}-{:.3}", lo, hi)
}

fn format_ani_est(value: Option<f64>) -> String {
    value
        .map(|value| format!("{:.3}", value))
        .unwrap_or_else(|| "-".to_string())
}

fn output_tsv(
    writer: &mut dyn Write,
    samples: &[SampleResults],
    thresholds: &[usize],
    confidence: bool,
    no_total: bool,
) -> Result<()> {
    // Build header with target column first
    let mut header = "target\tsample\tcontainment1\tcontainment1_hits".to_string();
    if confidence {
        header.push_str("\tcontainment1_ci");
        header.push_str("\tani_est");
    }
    for threshold in thresholds {
        header.push_str(&format!(
            "\tcontainment{}\tcontainment{}_hits",
            threshold, threshold
        ));
        if confidence {
            header.push_str(&format!("\tcontainment{}_ci", threshold));
        }
    }
    header
        .push_str("\tmedian_nz_abundance\ttarget_kmers\ttarget_length\tsample_seqs\tsample_bases");
    writeln!(writer, "{}", header)?;

    // Output data rows for all samples
    for sample in samples {
        for result in &sample.targets {
            let mut row = format!(
                "{}\t{}\t{:.3}\t{}",
                result.target,
                sample.sample_name,
                result.containment1,
                result.containment1_hits // Use containment1_hits for threshold 1 hits
            );
            if confidence {
                row.push_str(&format!(
                    "\t{}",
                    format_containment_ci(result.containment1_hits, result.target_kmers)
                ));
                row.push_str(&format!("\t{}", format_ani_est(result.ani_est)));
            }
            for &hits in &result.hits_at_threshold {
                let containment = fraction(hits, result.target_kmers);
                row.push_str(&format!("\t{:.3}\t{}", containment, hits));
                if confidence {
                    row.push_str(&format!(
                        "\t{}",
                        format_containment_ci(hits, result.target_kmers)
                    ));
                }
            }
            row.push_str(&format!(
                "\t{:.0}\t{}\t{}\t{}\t{}",
                result.median_nz_abundance,
                result.target_kmers,
                result.length,
                sample.total_stats.total_seqs_processed,
                sample.total_stats.total_bp_processed,
            ));
            writeln!(writer, "{}", row)?;
        }

        // Add TOTAL row for this sample
        if !no_total {
            let mut total_row = format!(
                "{}\t{}\t{:.3}\t{}",
                "TOTAL",
                sample.sample_name,
                sample.total_stats.total_containment1,
                sample.total_stats.total_containment1_hits
            );
            if confidence {
                total_row.push_str(&format!(
                    "\t{}",
                    format_containment_ci(
                        sample.total_stats.total_containment1_hits,
                        sample.total_stats.target_kmers
                    )
                ));
                total_row.push_str("\t-");
            }
            for &hits in &sample.total_stats.total_hits_at_threshold {
                let target_kmers = sample.total_stats.target_kmers;
                let containment = fraction(hits, target_kmers);
                total_row.push_str(&format!("\t{:.3}\t{}", containment, hits));
                if confidence {
                    total_row.push_str(&format!(
                        "\t{}",
                        format_containment_ci(hits, sample.total_stats.target_kmers)
                    ));
                }
            }
            total_row.push_str(&format!(
                "\t-\t{}\t0\t{}\t{}",
                sample.total_stats.target_kmers,
                sample.total_stats.total_seqs_processed,
                sample.total_stats.total_bp_processed,
            ));
            writeln!(writer, "{}", total_row)?;
        }
    }

    Ok(())
}

// ── Streaming session ───────────────────────────────────────────────────────

/// Parameters of a [`QuerySession`], as for `skope query`
#[derive(Debug, Clone)]
pub struct QueryOptions {
    pub kmer_length: u8,
    /// 0 takes every k-mer
    pub smer_length: u8,
    pub individual: bool,
    pub discriminatory: bool,
    pub confidence: bool,
    pub abundance_thresholds: Vec<usize>,
    pub sort_order: SortOrder,
    pub no_total: bool,
    pub fraction: f64,
    pub complexity: f32,
    pub limit_bp: Option<u64>,
}

impl Default for QueryOptions {
    fn default() -> Self {
        Self {
            kmer_length: DEFAULT_KMER_LENGTH,
            smer_length: DEFAULT_SMER_LENGTH,
            individual: false,
            discriminatory: false,
            confidence: false,
            abundance_thresholds: vec![10],
            sort_order: SortOrder::Containment,
            no_total: false,
            fraction: 1.0,
            complexity: 0.0,
            limit_bp: None,
        }
    }
}

/// `skope index build-query` and `skope query` over fastx streams on one thread, e.g. in wasm.
/// Add target streams or load an index, optionally add background streams, then add samples.
/// One target stream acts as a file, several as a directory of files
pub struct QuerySession {
    options: QueryOptions,
    thresholds: Vec<usize>,
    /// Name and targets of each target stream, until grouped
    groups: Vec<(String, Vec<TargetInfo>)>,
    targets: Vec<TargetInfo>,
    flags: u8,
    /// Union counted against and the background k-mers found in it, until masked
    background: Option<(Arc<KmerSet>, KmerSet)>,
    /// Union counted against and the targets summary, once prepared
    prepared: Option<(Arc<KmerSet>, String)>,
    samples: Vec<SampleResults>,
}

impl QuerySession {
    pub fn new(options: QueryOptions) -> Result<Self> {
        validate_k_s(options.kmer_length, options.smer_length)?;
        validate_fraction(options.fraction)?;
        validate_complexity(options.complexity)?;
        Ok(Self {
            thresholds: normalize_abundance_thresholds(&options.abundance_thresholds),
            options,
            groups: Vec::new(),
            targets: Vec::new(),
            flags: 0,
            background: None,
            prepared: None,
            samples: Vec::new(),
        })
    }

    /// K-mer length, an index's once loaded
    pub fn kmer_length(&self) -> u8 {
        self.options.kmer_length
    }

    /// S-mer length, an index's once loaded
    pub fn smer_length(&self) -> u8 {
        self.options.smer_length
    }

    /// Add a target stream named after its file
    pub fn add_targets(
        &mut self,
        name: &str,
        stream: impl BufRead,
        on_batch: impl FnMut(&ProcessingStats),
    ) -> Result<()> {
        anyhow::ensure!(
            self.targets.is_empty() && self.background.is_none() && self.prepared.is_none(),
            "Targets must precede background and samples, and cannot join an index"
        );
        let QueryOptions {
            kmer_length: k,
            smer_length: s,
            ..
        } = self.options;
        let mut processor = TargetsProcessor::new(
            k,
            s,
            FracMinHash::from_fraction(self.options.fraction),
            Kdust::from_threshold(self.options.complexity, k),
            false,
        );
        process_stream(Input::File(stream), &mut processor, None, on_batch)?;
        let targets = std::mem::take(&mut *processor.targets.lock());
        self.groups.push((name.to_string(), targets));
        Ok(())
    }

    /// Load a prebuilt query index in place of targets. Its k, s, fraction and complexity prevail
    pub fn load_index(&mut self, bytes: &[u8]) -> Result<()> {
        anyhow::ensure!(
            self.groups.is_empty() && self.targets.is_empty() && self.background.is_none(),
            "An index replaces targets, so must come first"
        );
        let index = read_query_index(std::io::Cursor::new(bytes), bytes.len() as u64)?;
        check_index_fraction(self.options.fraction, index.fraction)?;
        check_index_complexity(self.options.complexity, index.complexity)?;
        self.options.kmer_length = index.kmer_length;
        self.options.smer_length = index.smer_length;
        self.options.fraction = index.fraction;
        self.options.complexity = index.complexity;
        self.flags = index.flags;
        self.targets = index.targets;
        Ok(())
    }

    /// Group target streams, rejecting duplicate names as for a directory
    fn group(&mut self) -> Result<()> {
        let lone_file = self.groups.len() == 1;
        for (i, (name, _)) in self.groups.iter().enumerate() {
            anyhow::ensure!(
                self.groups[..i].iter().all(|(other, _)| other != name),
                "Duplicate target name '{name}'"
            );
        }
        for (name, targets) in std::mem::take(&mut self.groups) {
            let grouped = group_targets(targets, &name, lone_file, self.options.individual)?;
            self.targets.extend(grouped);
        }
        Ok(())
    }

    /// Find target k-mers in a background stream, to drop them from targets. Returns its summary
    pub fn add_background(
        &mut self,
        stream: impl BufRead,
        on_batch: impl FnMut(&ProcessingStats),
    ) -> Result<String> {
        anyhow::ensure!(self.prepared.is_none(), "Background must precede samples");
        self.group()?;
        let (k, s) = (self.options.kmer_length, self.options.smer_length);
        let (union, found) = self.background.get_or_insert_with(|| {
            (
                Arc::new(prepare_targets::<false>(&mut self.targets, k, false).0),
                KmerSet::new(k),
            )
        });
        let (counts, stats) = count_stream(Input::File(stream), union, k, s, None, on_batch)?;
        let summary = counted_summary("Background", &stats, counts.len(), union.len());
        found.extend(counts.into_kmers());
        self.flags |= QUERY_INDEX_FLAG_BACKGROUND;
        Ok(summary)
    }

    /// Group targets and drop background k-mers
    fn finish_targets(&mut self) -> Result<()> {
        self.group()?;
        if let Some((_, found)) = self.background.take() {
            filter_targets(&mut self.targets, &found, false);
        }
        Ok(())
    }

    /// Query index of the targets, as `skope index build-query` writes. Precedes samples
    pub fn index(&mut self) -> Result<Vec<u8>> {
        anyhow::ensure!(
            self.prepared.is_none(),
            "The index must be written before samples are added"
        );
        self.finish_targets()?;
        let mut bytes = Vec::new();
        write_query_index(
            &mut bytes,
            &self.targets,
            self.options.kmer_length,
            self.options.smer_length,
            self.options.fraction,
            self.options.complexity,
            self.flags,
        )?;
        Ok(bytes)
    }

    /// Ready targets for counting, applying `--discriminatory`. Returns the targets summary
    pub fn prepare(&mut self) -> Result<String> {
        if self.prepared.is_none() {
            self.finish_targets()?;
            let k = self.options.kmer_length;
            let discriminatory = self.options.discriminatory;
            let (union, shared) = prepare_targets::<false>(&mut self.targets, k, discriminatory);
            let mut summary = targets_summary(&self.targets, discriminatory, shared, union.len());
            if let Some(warning) = empty_targets_warning(&self.targets) {
                summary = format!("{summary}\n{warning}");
            }
            self.prepared = Some((Arc::new(union), summary));
        }
        Ok(self
            .prepared
            .as_ref()
            .map(|(_, summary)| summary.clone())
            .unwrap_or_default())
    }

    /// Count a sample's target k-mers, preparing targets first. Returns its summary
    pub fn add_sample<R: BufRead>(
        &mut self,
        name: &str,
        input: Input<R>,
        on_batch: impl FnMut(&ProcessingStats),
    ) -> Result<String> {
        anyhow::ensure!(
            self.samples.iter().all(|sample| sample.sample_name != name),
            "Duplicate sample name '{name}'"
        );
        self.prepare()?;
        let union = Arc::clone(&self.prepared.as_ref().unwrap().0);
        let QueryOptions {
            kmer_length: k,
            smer_length: s,
            confidence,
            sort_order,
            limit_bp,
            ..
        } = self.options;
        let (counts, stats) = count_stream(input, &union, k, s, limit_bp, on_batch)?;
        let summary = counted_summary("Sample", &stats, counts.len(), union.len());
        let mut results: Vec<_> = self
            .targets
            .iter()
            .map(|target| {
                calculate_containment_statistics(target, &counts, &self.thresholds, k, confidence)
            })
            .collect();
        sort_results(&mut results, sort_order);
        self.samples.push(SampleResults::new(
            name.to_string(),
            results,
            &self.thresholds,
            stats.total_seqs,
            stats.total_bp,
        ));
        Ok(summary)
    }

    /// TSV of every sample so far, as `skope query` writes
    pub fn tsv(&self) -> Result<String> {
        let mut tsv = Vec::new();
        output_tsv(
            &mut tsv,
            &self.samples,
            &self.thresholds,
            self.options.confidence,
            self.options.no_total,
        )?;
        Ok(String::from_utf8(tsv)?)
    }
}

/// Count a stream's target k-mers on one thread
fn count_stream(
    input: Input<impl BufRead>,
    union: &Arc<KmerSet>,
    kmer_length: u8,
    smer_length: u8,
    limit_bp: Option<u64>,
    on_batch: impl FnMut(&ProcessingStats),
) -> Result<(AbundanceMap, ProcessingStats)> {
    let mut processor = CountProcessor::new(
        Kmers::new(kmer_length, smer_length),
        Arc::clone(union),
        AbundanceMap::new(kmer_length),
    );
    let stats = process_stream(input, &mut processor, limit_bp, on_batch)?;
    Ok((processor.counts, stats))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pooled_counts_match_per_record_counts() {
        let mut state = 1u64;
        let mut seq = |len: usize| -> Vec<u8> {
            (0..len)
                .map(|_| {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                    b"ACGTACGTACGTACGN"[(state >> 60) as usize]
                })
                .collect()
        };
        // Shorter than k, read sized, and past POOL_BP
        let mut records: Vec<Vec<u8>> = [0, 20, 150, 151, 3000, 70_000, 150, 31, 9000]
            .iter()
            .cycle()
            .take(60)
            .map(|&len| seq(len))
            .collect();
        records.extend(records.clone());
        for (k, s) in [(31, 9), (41, 15), (31, 0)] {
            let mut kmers = Kmers::new(k, s);
            let mut targets = KmerSet::new(k);
            // Joined neighbours give targets that span record boundaries
            for record in records.windows(2).step_by(3).map(|pair| pair.join(&b'A')) {
                match (kmers.fill(&record), &mut targets) {
                    (KmerVec::U64(kmers), KmerSet::U64(set)) => kmers.iter().for_each(|&kmer| {
                        set.0[shard(kmer)].insert(kmer);
                    }),
                    (KmerVec::U128(kmers), KmerSet::U128(set)) => kmers.iter().for_each(|&kmer| {
                        set.0[shard(kmer)].insert(kmer);
                    }),
                    _ => unreachable!(),
                }
            }
            let contains = |kmer: u128| match &targets {
                KmerSet::U64(set) => set.contains(&(kmer as u64)),
                KmerSet::U128(set) => set.contains(&kmer),
            };
            for mates in [1, 2] {
                let mut expected = std::collections::BTreeMap::<u128, CountDepth>::new();
                let mut processor = CountProcessor::new(
                    kmers.clone(),
                    Arc::new(targets.clone()),
                    AbundanceMap::new(k),
                );
                for group in records.chunks(mates) {
                    let group: Vec<&[u8]> = group.iter().map(Vec::as_slice).collect();
                    let mut hits: Vec<u128> = match kmers.pool(&group) {
                        KmerVec::U64(kmers) => kmers.iter().map(|&kmer| kmer as u128).collect(),
                        KmerVec::U128(kmers) => kmers.clone(),
                    };
                    hits.retain(|&kmer| contains(kmer));
                    if mates > 1 {
                        hits.sort_unstable();
                        hits.dedup();
                    }
                    hits.iter()
                        .for_each(|&kmer| *expected.entry(kmer).or_default() += 1);
                    processor.process(b"", &group).unwrap();
                }
                processor.finish().unwrap();
                let counted: std::collections::BTreeMap<u128, CountDepth> = match processor.counts {
                    Counts::U64(map) => map
                        .0
                        .iter()
                        .flatten()
                        .map(|(&kmer, &count)| (kmer as u128, count))
                        .collect(),
                    Counts::U128(map) => map.0.iter().flatten().map(|(&k, &c)| (k, c)).collect(),
                };
                assert!(!expected.is_empty());
                assert_eq!(counted, expected, "k={k} s={s} mates={mates}");
            }
        }
    }

    #[test]
    fn shared_keys_count_once_even_across_three_targets() {
        let target = |keys: Vec<u128>| TargetInfo {
            name: String::new(),
            length: 100,
            positioned_kmers: PositionedKmers::U128(keys.iter().map(|&key| (key, 0)).collect()),
            kmers: TargetKmers::U128(TargetValues::new(keys)),
        };
        let common = 1 << 80;
        let mut targets = [
            target(vec![common, 1, 1, 2]),
            target(vec![common, 2, 3]),
            target(vec![common]),
        ];
        let (union, shared) = prepare_targets::<false>(&mut targets, 41, false);
        assert_eq!((union.len(), shared), (4, 2));
        let (union, shared) = prepare_targets::<true>(&mut targets, 41, true);
        assert_eq!((union.len(), shared), (2, 2));
        assert_eq!(targets.each_ref().map(|t| t.kmers.len()), [1, 1, 0]);
        assert_eq!(
            targets.each_ref().map(|t| t.positioned_kmers.len()),
            [2, 1, 0]
        );
    }

    #[test]
    fn coverage_uses_higher_tied_mode_and_adjacent_bin() {
        let mut depths = [vec![1; 12], vec![2; 12], vec![3; 6]].concat();
        assert_eq!(estimate_lambda(&depths, 50, 2.0), Some(1.5));
        depths[24..].fill(4);
        assert_eq!(estimate_lambda(&depths, 50, 2.0), None);
    }

    #[test]
    fn saturated_depths_do_not_wrap() {
        let target = TargetInfo {
            name: "t".into(),
            length: 100,
            kmers: TargetKmers::U64(TargetValues::new(vec![1, 2, 3])),
            positioned_kmers: PositionedKmers::Empty,
        };
        let max = CountDepth::MAX;
        let mut counts = CountMap::default();
        for key in [1u64, 2] {
            add_count(&mut counts.0[shard(key)], key, max - 1);
        }
        counts.hit(1);
        counts.hit(1);
        let counts = AbundanceMap::U64(counts);
        let thresholds = normalize_abundance_thresholds(&[65_536, usize::MAX]);
        assert_eq!(thresholds, [65_535]);
        let result = calculate_containment_statistics(&target, &counts, &thresholds, 31, false);
        assert_eq!(result.median_nz_abundance, 65_534.5);
        assert_eq!(result.hits_at_threshold, [1]);
        assert_eq!(result.ani_est, None);
    }
}
