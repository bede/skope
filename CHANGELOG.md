# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- `query`, `classify` and `lenhist` accept paired samples, given as R1,R2 or as interleaved files with `--interleaved`. Mates pool their *k*-mers, and paired and single samples can share a run.
- Support for BINSEQ CBQ input (`.cbq`/`.cba`) for targets, backgrounds and samples. Paired reads are supported either as separate files with comma-delimited paths or as single files in conjunction with `--interleaved`.
- `--all-kmers` disables syncmer selection and instead selects and evaluates all (canonical) *k*-mers. Underneath this simply fixes `s=0`. Use this to hunt for individual k-mers. This uses more memory!
- WebAssembly bindings for `skope query`, with a browser demo. See [Browser](README.md#browser).
- `lenhist.py` marks each sample's median length with a dashed line and shows it in the legend.

### Changed

- Faster `query` on large target sets. Skope reuses sample counts, computes per-target statistics in parallel on native builds and skips ANI estimation unless you specify `--confidence`.
- Native `query` builds the target set and counts sample hits in parallel across 256 shards.
- `lenhist` uses RapidHash to count sequence lengths.
- `--dump-syncmers` is now `--dump-kmers`.
- Faster `--limit` checks once per batch. Limits are approximate.
- Commands that write indexes detect uncaptured stdout and refuse to write rather than clobber the current shell.
- Native file I/O, multithreading and the binary need the new default `cli` feature. Without it, the library builds for wasm32.
- ~2.5x faster under wasm32 due to simd128 intrinsics added in packed-seq 5.1.1, seq-hash 0.2.1 and simd-minimizers 3.1.0. Single core throughput for rsviruses17900.fasta is 360 Mbp/s on M5.
- Index building is parallel and sharded, with lower peak memory. Indexes no longer depend on thread count.
- Index format version 2 for both index kinds. Rebuild existing indexes. Classification indexes are smaller, storing group bitmasks in `ceil(groups/8)` bytes, and load in parallel.
- Faster gzip decompression with sirocco, replacing niffler. gzip is always on, `xz` replaces `compression`, and `gz` is removed.

### Fixed

- Abundance thresholds are now capped at 65,535, matching the depth counters. Medians remain accurate at high depths.
- Fixed integer overflow for base counts under wasm32 caused by using usize (now uses u64).
- Sound handling of rare (and horrid) Windows line endings in fastx input ([#101](https://github.com/bede/deacon/issues/101)). Previously `\r` was treated as an ambiguous base and would break syncmer selection in wrapped multiline fastx. Fixed via paraseq 0.6.0.
- `--fraction` selected different *k*-mers on 32-bit targets, where rapidhash approximates its multiply. Selection on 64-bit targets is unchanged.

## [0.5.0] - 2026-09-14

### Added

- `--complexity`: discard target syncmers scoring below a k-mer dust (kdust) threshold in `[0, 1]` (default 0, retain all).

### Changed

- Every command taking targets now accepts the same things: a fastx file, a directory of fastx files/subdirectories (one group per child), or a prebuilt `.sk` index. Previously `classify`, `lenhist` and `index build-classify` rejected a plain fastx file, confusingly.
- `classify` and `lenhist` gain `-i`/`--individual`, making each record of a fastx file its own group, as `query` already did. `<INDEX>` becomes `<TARGETS>` in both.
- `index build-query` and `index build-classify` can read targets from stdin (`-`). Elsewhere `-` still means the samples.
- `query` no longer exposes the ineffective `--positions` option implied by `--confidence` and `--dump-syncmers`.
- Removed the redundant `query --sort sample`.

## [0.4.0] - 2026-07-08

### Added

- `skope index build-query`: build a reusable query index (`.sk`) from target fastx file(s), so target syncmer extraction (and any background masking) is done once up front. `skope query` accepts such an index in place of a fastx `<TARGETS>` argument (auto-detected). `-p/--positions` bakes in syncmer positions so the index also supports `--confidence`/`--dump-syncmers`.
- `skope query` and `skope index build-query`: `-b/--background` masks syncmers shared with off-target/background sequences out of the targets, reducing false positives from sequences common across the tree of life. Background is streamed in a memory-bounded manner (peak memory stays bounded by the targets, not the background); directories are searched recursively.
- `skope index info <index.sk>`: print metadata for a query or classification index (k, s, target/group counts, syncmer totals, and — for query indexes — whether positions are stored and whether background masking was applied). Reads only the header and metadata, not the syncmer entries.

### Changed

- On-disk indexes now share the `.sk` extension for both classification and query indexes. Passing the wrong index type throws a clear error.
- `skope index build` is now `skope index build-classify` (the old `build` name remains as an alias).
- CLI flag renames (no backwards compatibility). All subcommands: `--kmer-length` → `--kmer`, `--smer-length` → `--smer` (now with short `-s`). `skope query`: `--sort` is long-only with word values `containment`/`target`/`sample`/`input`. `skope classify`/`lenhist`: `-m/--min-hits` → `-a/--abs-threshold`, `--min-fraction` → `-r/--rel-threshold`.
- Clearer help: added value placeholders (`<K>`, `<S>`, `<BASES>`, `<INT,...>`, `<NAME,...>`, `<FILE>`, `<FLOAT>`, `<ABS_THRESHOLD>`, `<REL_THRESHOLD>`).
- `skope query`: removed the `--disjoint`/`--spacing` target syncmer downsampling option. Replaced with FracMinHash downsampling of selected syncmers `--fraction` (`-f`).
- `skope query`: a multi-fastx file passed as `<TARGETS>` is now merged into a single target named after the file unless `--individual` (`-i`) is passed. Directory inputs are unaffected (still one target per top-level file or subdirectory).
- `skope query`: skip the shared-syncmer counting pass when there is only one target.
- `skope query`: renamed `--dump-positions` to `--dump-syncmers` and added a third TSV column with the (canonical) k-mer sequence. Output is now `target\tposition\tkmer`. `--dump-syncmers` respects `--discriminatory`.

## [0.3.0] - 2026-05-15

### Added

- `skope classify` and `skope index build`: accept subdirectories as groups, with one group per top-level fastx file or subdirectory of fastx files. Matches `skope query` target-directory behaviour.
- Suggested `.skcl` file extension for classification indexes (documentation only; no on-disk format change).
- `skope lenhist`: per-group length histograms. The first positional argument is now a `.skcl` index or a directory of groups (same input as `classify`); each read is binned into its single matching group, `ambiguous`, or `unclassified`. Output gains a `group` column and `group_seqs`/`group_bases` totals; `seqs_with_hits`/`seqs_without_hits` are removed (derivable from the non-`unclassified` rows). New flags `-m/--min-hits`, `-r/--min-fraction`, `-d/--discriminatory` mirror `classify`. Pass `-` to disable group filtering, in which case all reads go to a single `all` bucket.

### Changed

- Target/class directory discovery is now unified across `skope query`, `skope classify`, and `skope index build`. Nested sub-subdirectories inside a group directory are now an error rather than silently ignored. Duplicate derived names (e.g. `foo.fa` alongside `foo/`) are rejected in both query and classify.
- Classification index magic bytes changed from `SKPE` to `SKCL`. Indexes built with previous versions must be rebuilt.
- Group bitmask widened from `u64` to `u128` in `skope classify` and `skope lenhist`, raising the maximum number of groups from 64 to 128. Index format version bumped to 2; previous indexes must be rebuilt.

## [0.2.0] - 2026-05-13

Default open syncmer parameters: `k=31`, `s=9`.

### Added

- `skope query`: `sample_seqs` and `sample_bases` output columns, respecting `--limit`.
- `skope query`: accept directories as targets, treating each contained fastx as a sample.
- `lenhist.py`: `--mode kde` restores KDE plotting alongside the default histogram.
- Support for process substitution as input.
- Published on crates.io.
- MIT license.

### Changed

- Disjoint syncmers are now opt-in via `--disjoint` (previously default).
- TSV is now the default output format.
- Switched serialization from `bincode` to `wincode`.
- Plot y-axis is divided by bin width.
- Improved axis-limit handling in plots; `lenhist.py` min/max length now filter data as well as axes.
- Startup message is always shown.
- Replaced remaining references to "minimizers" with "syncmers".

### Removed

- Overlapping syncmers.

[unreleased]: https://github.com/bede/skope/compare/0.4.0...HEAD
[0.4.0]: https://github.com/bede/skope/compare/0.3.0...0.4.0
[0.3.0]: https://github.com/bede/skope/compare/0.2.0...0.3.0
[0.2.0]: https://github.com/bede/skope/compare/0.1.0...0.2.0
