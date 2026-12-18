# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [0.10.0] - 2026-12-18

### Added

- Added an independent stdlib-Python curses TUI (`scripts/bam2msa_tui.py`) for
  browsing pairwise/MSA alignments over SSH/bash, with coordinate ruler,
  variant coloring, read/strand/MAPQ/ID filters, and optional annotation
  details.
- Added `make tui-test` and included the Python TUI script in release archives.
- Added a Crystal TUI (`src/bam2msa_tui.cr`, `bin/bam2msa-tui`) based on the
  vendored `threez/tui.cr` v0.5.2 library, with format-1/format-2/MSA parsing,
  coordinate ruler, variant coloring, filters, annotation details, and static
  release-build support. The Python TUI remains available as a fallback.
- Added `bam2msa --tui` to enter the Crystal TUI directly from a BAM/CRAM/SAM
  conversion, collecting alignment and annotation rows in memory; TUI mode
  supports `--msa`, multiple regions, `--vcf`, and annotation without requiring
  an intermediate TSV or `--annotation-out` file.
- Added `--highlight-ref` and `--highlight-ref-seq` reference highlighting for
  pairwise format 1/2 and `--tui` ref rows, with merged coordinate/sequence
  masks, yellow reference highlighting, and compatibility with existing
  variant colors.
- Added a persistent TUI color legend and filter shortcut/help guidance,
  including an expanded `?` help overlay and visible search/MAPQ input prompts.

## [0.9.0] - 2026-12-18

### Added

- Added optional per-read variant annotation via `--annotation PATH` and `--annotation-out PATH`, supporting GFF3, GTF, and GenBank inputs (`--annotation-format auto|gff3|gtf|genbank`).
- Added per-variant detail rows and per-read `read_cds` protein-change summaries with codon-level consequence classification and NCBI genetic-code selection (`--genetic-code N`).
- Added annotation TSV atomic writer integration and CLI coverage for annotation formats, `--vcf`/`--msa` combinations, ANSI cleanliness, invalid flags, and overwrite protection (`make annotation-test`).

### Changed

- Existing pairwise TSV, `--msa`, and `--vcf` output are unchanged when annotation is not enabled. Annotation output is opt-in and remains plain TSV even with `--colorize-snp-indel 1`.

### Tests

- Added `test/annotation.sh` and GFF3/GTF/GenBank fixtures covering expected annotation output, stdout/MSA/VCF parity, explicit format and genetic-code flags, and preflight failures.
- Added `annotation-test` to `make test` and `make release-check`.
- Added a content-hashed gofasta result cache in `test/cache/gofasta/` for live
  VCF/annotation/pairwise checks and fixture regeneration; cache hits avoid
  gofasta, while new or changed inputs require gofasta on a cache miss.
- Added `gofasta-cache-test`, `gofasta-parity-test`, and
  `refresh-gofasta-cache` Makefile targets plus cache unit tests.

## [0.8.0] - 2026-12-10

### Added

- Added `--vcf PATH` per-read SNP/insertion/deletion VCF output with `INFO/READ_ID`, `EVENT`, `STRAND`, `MAPQ`, and `CIGAR` records; reads without variants are skipped.
- Added independent synthetic expected VCFs and an optional `gofasta sam variants` cross-check for VCF validation.

### Changed

- Breaking output-header change: formats 1 and 2 now name the reference alignment interval columns `ref_align_start` and `ref_align_end` instead of `read_start` and `read_end`. Column order and values are unchanged.
- Added `read_align_start`, `read_align_end`, and `read_length` columns to formats 1 and 2.
- `--colorize-snp-indel 1` now forces ANSI colors even through pipes and `cut -f`; SNP is red, deletion is blue, and insertion is magenta.

## [0.7.3] - 2026-12-10

### Fixed

- Linux release binaries are now statically linked, removing the `GLIBC_2.34` requirement that made v0.7.1 fail on systems with older glibc.
- Fixed the GitHub Actions environment expression so release workflows parse correctly.

## [0.7.1] - 2026-12-10

### Added

- Added a Linux/macOS GitHub Actions matrix for x86_64 and aarch64, with full positive-suite testing and tag-triggered draft releases.
- Added release packaging and `SHA256SUMS` assets.

### Documentation

- Rewrote README and added `docs/releasing.md` for CI/release operation, including a multi-read insertion example for `--msa`.

## [0.7.0] - 2026-12-04

### Added

- Added `--msa` for deterministic reference-anchored global MSA output, including point mutations, deletions, and fixed insertion slots.
- Added `GlobalMsa::Builder` with reference-first aligned FASTA, 80-column wrapping, maximum-width insertion slots, and boundary/softclip-to-gap conversion.
- Added unit and CLI coverage for terminal insertions, multi-region BAM output, and CRISPResso2 MSA output.

### Tests

- `make release-check` now runs the Crystal specs, MSA tests, all 292 positive cases, and per-case timing before tagging.

## [0.6.1] - 2026-12-03

### Added

- Added a CRISPResso2 40 bp short-region positive case (`chr9:1000-1039`).
- Added a real CRISPResso2 smallGenome BAM fixture (500 reads) with five regions: full chr9/chr11, HEK3/FANCF amplicons, and the 40 bp short region.
- Added a 20-region real BWA demo-BAM fixture and expanded the gofasta positive set to 20 regions per dataset.
- Added a fair same-SAM core throughput benchmark (`test/bench_core.py`, `make core-bench`).

### Changed

- Buffered stdout instead of flushing on every newline; output is unchanged and output-heavy sequential runs are faster.

### Tests

- Positive suite is now 292 cases (62 in the small subset): 60 gofasta, 20 real BWA, 2 SAMv1, 5 CRISPResso2, and 205 synthetic.

## [0.6.0] - 2026-12-03

Character-semantics and metadata release. This is a breaking CLI/output change.

### Changed

- Removed `--display-read-boundary`.
- Added `--gap-char` (default `-`), `--boundary-char` (default `~`), and `--softclip-char` (default `s`); all must be single explicit characters.
- `ref_msa` now contains only reference bases plus `gap-char` at insertion columns; it never contains `boundary-char` or `softclip-char`.
- `query_msa` distinguishes internal deletion (`gap-char`), outside-read positions (`boundary-char`), and terminal soft clips (`softclip-char`).
- `consensus` uses `boundary-char` for uncovered positions and the configured `softclip-char` for soft clips.
- Added trailing output columns `read_start`, `read_end`, `softclip_left`, `softclip_right` (absolute reference coordinates and lengths).
- Expansion of the positive suite to 287 cases: 60 gofasta v1.2.3, 20 real BWA, 2 SAMv1, and 205 synthetic cases, including visible boundary/softclip tests.
- `make test` now runs 59 cases; `make positive` runs all 287.

### Fixed

- `-` is still rejected as the BAM positional argument, while `-` remains valid as a single-character flag value.

## [0.5.0] - 2026-12-02

Expanded positive-dataset release. No CLI behavior changes beyond v0.4.0.

### Added

- Expanded the positive dataset to 281 cases: 60 gofasta v1.2.3 cases (20 regions per dataset), 20 real BWA demo-BAM cases, 2 SAMv1 canonical cases, and 199 synthetic BAM + expected-MSA cases.
- Added a 37-category synthetic coverage grid evaluated in full-reference, local-inside, and local-span contexts.
- Added `test/positive/check_coverage.py` to enforce full/local coverage for every synthetic category.
- Added `test/positive/public/gofasta/build_regions.py`, `test/positive/public/real_bwa/build_regions.py`, and `test/positive/build_manifest.py` for reproducible fixture generation.

### Changed

- `make test` now runs the 53-case small positive subset; `make positive` runs all 281 cases.
- Updated README and positive-dataset documentation for v0.5.0.

## [0.4.0] - 2026-12-02

First tagged release of the stabilized Crystal pairwise CLI.

### Fixed

- CIGAR `H` (hard clip) and `P` (padding) operations no longer crash; they are parsed and consume neither query nor reference.
- Terminal soft clips are handled op-by-op, including hard-clipped CIGARs.
- `SEQ=*` records are skipped instead of being treated as a one-base sequence.
- Region validation now rejects zero/negative starts, malformed regions, empty region lists, and regions beyond the reference length before running `samtools`.
- Reversed regions such as `chr1:43-15` are normalized to `chr1:15-43` and the normalized coordinates are passed to `samtools`.
- STDIN input is filtered by read/reference overlap before MSA construction; non-overlapping reads no longer crash or emit blank rows.
- Multiple regions together with STDIN now fail with a clear error instead of silently processing only the first region.
- `samtools` is invoked with an argument array rather than a shell string, so paths containing spaces are handled and shell injection is avoided.
- `samtools` exit status is checked; failures no longer produce an empty result with exit code 0.
- BAM `@SQ` names and lengths are compared with the loaded FASTA before output; mismatches fail before any header is written.
- Broken-pipe output (for example piping to `head`) exits quietly instead of printing an error.
- BAM index discovery now accepts `.bam.bai`, alternate `.bai`, `.csi`, and CRAM `.crai`; CRAM is invoked with the reference via `-T`.
- Read alignments are checked against reference/query bounds, producing a clear error instead of an internal index exception.
- `--measure-run-time` now writes timing lines to stderr, keeping stdout valid as data.
- Errors are reported as concise `error: ...` messages with exit code 1 instead of Crystal stack traces.
- Headers are emitted after argument, region, FASTA, and index validation where possible.
- FASTA parsing now strips line whitespace, skips blank lines, rejects empty headers, and rejects whitespace inside sequences.

### Performance

- Replaced per-character/per-operation string concatenation with `String::Builder`, removing the quadratic behavior on long reads.
- Pre-uppercased reference sequences at load time and removed per-read `upcase`/`gsub` work.
- Restricted CIGAR processing to the region of interest after crossing the region end.
- Single-read benchmark (same input, before → after):

| Read length | Before | After |
|---|---|---|
| 25 kb | 0.28 s | ~0.00 s |
| 50 kb | 1.11 s | ~0.01 s |
| 100 kb | 4.17 s | ~0.02 s |
| 200 kb | 15.81 s | ~0.04 s |

- A synthetic 10 kb region at ~100x coverage (150 bp single-end reads) completes in about 0.5 s with the release build (191 MB output); the upstream issue reported ~180 s for a similar region.

### Changed

- `--output-format 1` and `--output-format 2` output remains byte-identical for the existing demo dataset and the tested valid inputs.
- Region coordinates are validated against the loaded FASTA before any `samtools` call.
- Unknown or malformed SAM records with fewer than 11 fields are skipped rather than crashing.

### Tests

- Added Crystal specs for region parsing and CIGAR parsing (`src/spec/`).
- Added `make test` covering the demo, regression cases, and optional gofasta parity.
- Added regression cases for H/P clipping, `SEQ=*`, `-` rejection, zero/reversed/out-of-range/empty regions, STDIN overlap filtering, multi-region STDIN rejection, timing output separation, alternate `.bai`, paths with spaces, missing indexes, BAM/FASTA length mismatch, CRAM input, and format 2 reference rows.
- Added `test/gofasta_parity.sh` to compare pairwise output with gofasta `sam toPairAlign` after normalizing gofasta's `N` padding to `-`.
- Added a vendored positive dataset (`test/positive/`) with 94 cases: 4 gofasta v1.2.3 cases, 2 SAMv1 canonical cases, and 88 synthetic BAM + expected-MSA cases.
- Added `make test` small positive subset and `make positive` full positive suite.
- Added `test/positive/synthetic/generate.py`, an independent expected-MSA generator covering CIGAR H/P/S/I/D/N, boundaries, partial coverage, flags, multiple reads/references, reversed regions, and long reads. It includes a 37-category coverage grid in full, local-inside, and local-span contexts.
- Verified gofasta v1.2.3 `sam toPairAlign` parity live, and vendored gofasta expected outputs for offline tests.
- Added `test/bench.sh` for before/after single-read benchmarks.

### Known limitations

- Gapped/padded reference cases from gofasta (`gapped_ref`, `skipins`, supplementary-combining cases) are excluded from the positive set because bam2msa does not yet model padded references or combine supplementary records.
- CRISPResso2, BioExt, GIAB, and htslib test data are not part of this positive set: htslib/GIAB have no committed pairalign-MSA truth, and CRISPResso2 is deferred.
- CRAM support was smoke-tested manually with samtools 1.9 and is covered by a regression smoke test, but not by a large CRAM fixture.
- Insertions at the extreme left/right region boundary follow the existing pairwise cut semantics; no global insertion-column normalization is implemented yet.
- Global MSA, WASM/Web, Rust rewrite, and unique allele frequency tables are out of scope for this change.
