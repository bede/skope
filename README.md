[![Crates.io version](https://img.shields.io/crates/v/skope?style=flat-square)](https://crates.io/crates/skope) [![Conda version](https://img.shields.io/conda/v/bioconda/skope?style=flat-square&label=bioconda&color=blue)](https://anaconda.org/bioconda/skope)

# Skope

Ultrafast online abundance-aware containment estimation. Skope is designed for rapidly screening large sequence collections for target genomes using little memory. Skope uses syncmers for more even target *k*-mer sampling than FracMinHash, yet can discard syncmers with FracMinHash (`--fraction`) to save memory. In contrast with Sylph and Sourmash, Skope's memory usage is dictated by the sketch of the targets rather than that of the sequence collection being searched. With multithreading, Skope can estimate containment an order of magnitude faster than other tools, sustaining up to 10 gigabases per second of throughput using a 16-core AMD 9950 system. Skope supports specifying arbitrary abundance thresholds at which to calculate containment, providing a fast alternative to mapping-based coverage-at-depth calculation. `--discriminatory` mode enables containment calculation using only *k*-mers exclusive to each target, facilitating e.g. strain identification. The `--background` argument similarly removes from consideration any *k*-mers shared between targets and specified background sequences, making it possible to precompute a tiny target *k*-mer index excluding nonspecific *k*-mers from across the tree of life. Skope's data structures are collision-free by design. Syncmer selection may be bypassed entirely using `--all-kmers` in order to e.g. hunt for arbitrary *k*-mers of interest in large sequence collections. Like [Deacon](https://github.com/bede/deacon), Skope supports FASTA/FASTQ[.gz|.xz|.zst] and Binseq CBQ/CBA formats, the latter providing better compression ratio than FASTX with up to 10x greater throughput in `skope query`.

Skope is used in applications such as [metagenomic control validation](https://www.medrxiv.org/content/10.64898/2026.05.18.26353500v1), [wastewater surveillance](https://github.com/nrminor/silly-fast-bfx), and bacterial strain identification. Skope also runs in the browser at 2/3 native speed (single threaded): [bede.im/skope](https://bede.im/skope/).

## Install

```bash
# Bioconda
conda install -c bioconda skope

# Latest stable
RUSTFLAGS="-C target-cpu=native" cargo install skope

# Latest from git
RUSTFLAGS="-C target-cpu=native" cargo install --git https://github.com/bede/skope
```

## Usage

```bash
# Calculate containment of all target sequences in a sequence collection
skope query refs.fa sample.fastq.gz

# Treat each record in a multi-record fastx as a separate target
skope query -i refs.fa sample.fastq.gz

# Calculate target containment in multiple samples
skope query refs.fa sample1.fastq.gz sample2/ sample3.fa.zst…

# Calculate containment at depth>=100 using only discriminatory k-mers
skope query -i -a 100 --discriminatory refs.fa sample1.fastq.gz sample2/ sample3.fa.zst…

# Plot query results (containment bar chart or scatter)
skope query -i refs.fa s1.fq.gz s2.fq.gz > query.tsv
uv run plot/query.py query.tsv --mode bar -o query-bar.png
uv run plot/query.py query.tsv --mode decay -o query-decay.png
uv run plot/query.py query.tsv --mode scatter -o query-scatter.png
uv run plot/query.py query.tsv --mode scatter -o query-scatter.html  # Interactive

# Stdin
zstdcat sample.fq.zst | skope query refs.fa -

# BINSEQ CBQ input (.cbq, or .cba without quality scores), single or paired
skope query refs.fa sample.cbq paired.cba

# Mask off-target background k-mers in background.fa
skope query refs.fa -b background.fa sample.fq.gz
# …or baked once into a reusable query index (.sk)
skope index build-query refs.fa -b background.fa -o refs.sk
skope query refs.sk sample.fq.gz

# Bypass syncmer selection and consider every (canonical) k-mer
skope query --all-kmers -i kmers31.fa sample.fastq.gz

# The build commands take targets on stdin too (they have no samples competing for it)
zstdcat refs.fa.zst | skope index build-query - -o refs.sk

# Reduce sampling density from default of 1/23 (~4%) to 1/230 (~0.4%)
skope query -i --fraction 0.1 refs.fa sample.fastq.gz
```

Run the plotting scripts with [uv](https://docs.astral.sh/uv/) to automatically handle dependencies.

**Plotting scripts:**
- `plot/query.py` - Containment bar charts and scatter plots from `query` TSV output

![Example containment plot](data/multi.png)

### CLI Reference

**Main commands**
```
query     Estimate k-mer containment & abundance in sequence collections
index     Build and manage query indexes (alpha)
```

**Query**

```bash
$ skope query -h
Estimate target containment & abundance in sequence collections using open syncmers or all k-mers

Usage: skope query [OPTIONS] <TARGETS> <SAMPLES>...

Arguments:
  <TARGETS>     Path to fastx/CBQ file (single target unless -i), directory of such files/subdirs (one target per child file/subdir) or query index (.sk)
  <SAMPLES>...  Samples as fastx/CBQ files/dirs (- for stdin), or comma-separated mate files (R1,R2)

Options:
  -k, --kmer <K>                        K-mer length (1-61, default 31), read from a prebuilt index
  -s, --smer <S>                        S-mer length (odd, s < k, default 9), read from a prebuilt index
  -i, --individual                      Treat each record as a separate target (default: merge records into one target)
  -c, --confidence                      Report confidence intervals, ANI estimates, and patchiness columns
  -d, --discriminatory                  Consider only k-mers unique to each target
      --all-kmers                       Evaluate all k-mers, bypassing syncmer selection (alias for s=0)
      --complexity <FLOAT>              Discard target k-mers below this kdust complexity [0, 1] (0 = retain all) [default: 0]
  -f, --fraction <FLOAT>                FracMinHash fraction of target k-mers to keep [0, 1] [default: 1]
  -a, --abundance-thresholds <INT,...>  Comma-separated additional abundance thresholds, capped at 65,535 [default: 10]
  -b, --background <BACKGROUND>         Path to fastx/CBQ file(s) whose k-mers we wish to drop from our targets
  -n, --names <NAME,...>                Comma-separated sample names (default is file/dir name without extension)
      --interleaved                     Sample files outside R1,R2 pairs are interleaved pairs
  -l, --limit <BASES>                   Terminate processing after approximately this many bases (e.g. 50M, 10G)
  -t, --threads <THREADS>               Number of executions threads (0 = auto) [default: 8]
  -o, --output <OUTPUT>                 Path to output file (- for stdout) [default: -]
      --sort <SORT>                     Sort results [default: containment] [possible values: containment, target, input]
      --dump-kmers <FILE>               Dump selected target k-mers to TSV file (target, position, kmer)
      --no-total                        Suppress TOTAL summary rows in output
  -q, --quiet                           Suppress progress reporting
  -h, --help                            Print help
```

> [!NOTE]
> **Multithreading**
>
> Skope uses multithreading extensively to improve practical performance with both single and multiple input files. By default Skope uses 8 threads, and using more may increase throughput for uncompressed FASTX or CBQ input, and sufficient disk IO. If appears not to be using all provided threads, it is likely because it is starved of input due to either decompression speed or limited disk IO.
>
> Given multiple samples to process at once with e.g. `skope query 1.fq 2.fq 3.fq…`, Skope will oversubscribe thread allocations up to 4x to improve real-world throughput at the expense of memory usage. You may disable thread oversubscription by specifying fewer `--threads`.

## Confidence

Passing `--confidence` (`-c`) to `skope query` adds output columns for confidence, estimated ANI, and coverage 'patchiness'.

```bash
skope query --confidence refs.fa sample.fq
```

- `containmentX_ci`: a 95% Wilson score confidence interval for each containment estimate reflecting uncertainty in the proportion `hits/target_kmers` at each abundance threshold. This is written as `{lower}-{upper}`. Intervals are narrower for long target sequences and wider for short targets and/or low containment.

- `ani_est`: a containment ANI estimate based on `containment1`. Skope transforms containment with `containment^(1/k)`, and when the low-coverage depth histogram is sufficient it first applies the Sylph-like Poisson sampling adjustment `containment1 / Pr(Pois(λ) >= 1)`. If the adjustment cannot be estimated, the unadjusted containment ANI is reported instead.

  `ani_est` is shown as `-` (suppressed) for any target with fewer than 50 k-mers, with no contained k-mers, or whose estimate falls below 0.90, since these yield too little signal for a meaningful estimate.

  Calculating `ani_est` is skipped under the following conditions:

  - Median nonzero depth > 2

  - Fewer than 50 target k-mers

  - Fewer than 25 hitting k-mers

  - Fewer than 3 k-mers at either the modal nonzero depth or the depth above it

## Paired sequence input

Specify a paired sample as two comma-separated file paths (`r1.fastq.gz,r2.fastq.gz`), or use `--interleaved` for interleaved paired sequences.

## CBQ input

Skope reads [BINSEQ](https://www.biorxiv.org/content/10.1101/2025.04.08.647863v2) CBQ files (.cbq, or .cba without quality scores) wherever it reads fastx files, meaning targets, backgrounds and samples. Paired CBQ files require no extra arguments. Memory use scales with thread count and CBQ block size. Quality scores are decompressed but never used, making quality-free (`.cba`) files generally faster to process.

## Dumping target k-mers

Passing `--dump-kmers <path>` to `skope query` writes the selected _canonical_ target k-mers to a TSV file with columns `target`, `position`, and `kmer`. The dump reflects whatever selection is in effect, so `--discriminatory` is respected. N.B. One row is emitted per *k*-mer occurrence, so the row count can exceed `target_kmers` (which counts distinct k-mers) when a *k*-mer recurs within a target.

## Citation

For now, please use the following citation for Skope:

>  Stepniak et al. (2026). Library preparation strategy critically impacts RNA virus sensitivity in clinical metagenomics. *medRxiv*. https://doi.org/10.64898/2026.05.18.26353500
