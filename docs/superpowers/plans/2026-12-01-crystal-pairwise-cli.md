# bam2msa Crystal Pairwise CLI Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Deliver a stable, fast Crystal CLI for the existing pairwise BAM→MSA functionality, with all known P0/P1 bugs fixed, performance no longer O(n²), regression tests, gofasta parity checks, and a CHANGELOG.

**Architecture:** Keep the Crystal implementation for this phase. Split the executable entrypoint from the CLI class so tests can require the class. Add small pure helpers for region and CIGAR parsing. Rewrite the per-read MSA construction with `String::Builder`/byte buffers and avoid per-read `gsub` and full-read string concatenation. CLI and I/O adapters stay thin; Rust/WASM/global MSA are explicitly deferred.

**Tech Stack:** Crystal 1.13.3, vendored Admiral 1.8.0, samtools (1.9 available; 1.21/1.25 preferred for parity), gofasta v1.2.3 (required for parity), shell tests, Makefile.

## Global Constraints

- Do not install software; use only tools provided by the user.
- Preserve `--output-format 1` and `--output-format 2` output for valid inputs; `test/demo.sh` must pass.
- Do not implement global MSA, WASM, Rust, or unique allele frequency in this phase.
- Do not commit unless the user explicitly approves commits.
- Use Crystal 1.13.3; set a writable `CRYSTAL_CACHE_DIR` when the default cache is read-only.
- No new external Crystal dependencies beyond the vendored Admiral.
- CHANGELOG is written only after fixes and verification pass.

## Software Prerequisites

| Tool | Version | Status | Purpose |
|---|---|---|---|
| Crystal | 1.13.3 | available at `/home/skw/bin/crystal` and `/home/skw/crystal/crystal-1.13.3-1/bin/crystal` | build |
| samtools | 1.9 available; 1.21/1.25 preferred | user-provided | BAM/SAM conversion, parity |
| gofasta | v1.2.3 | **required, not currently installed** | `sam toPairAlign` positive control |
| MAFFT | 7.505 available; 7.525 later | not needed this phase | future global MSA |
| hyperfine | optional | not installed | benchmarks; `/usr/bin/time` fallback |
| make/git/python3/awk/column/diff | present | available | build/tests |

## File Structure

- `src/bam2msa.cr` — entrypoint only: require CLI and run, with top-level error handling.
- `src/bam2msa_cli.cr` — `Bam2Msa` class, argument parsing, I/O orchestration.
- `src/region.cr` — `Region` parsing/normalization/validation.
- `src/cigar.cr` — CIGAR parsing, spans, H/P/S support, validation.
- `src/readfasta.cr` — FASTA parsing; strip whitespace, validate records.
- `src/msa.cr` — per-read projection and pairwise row construction (pure helpers where practical).
- `test/regression.sh` — CLI regression tests.
- `test/gofasta_parity.sh` — gofasta v1.2.3 parity harness.
- `test/fixtures/` — small SAM/FASTA/expected outputs.
- `Makefile` — `build`, `test`, `bench`.
- `CHANGELOG.md`, `README.md` — after verification.

## Baseline

Capture before changes:

- `test/demo.sh` output and exit status.
- Single-read benchmark: 25/50/100/200 kb.
- Issue #2 scenario: ~10 kb region, ~100x PE150 (simulate if needed).
- Existing known-bug examples: `10H29M10H`, `14M1P15M`, `SEQ=*`, region `0-10`, reversed region, STDIN read outside region, path with space, alternate `.bai`.

## Tasks

### Task 1: Branch and plan

- [x] Create branch `fix/crystal-cli-correctness-perf`.
- [x] Write this plan document.

### Task 2: Baseline and harness

**Files:** `Makefile`, `test/regression.sh`, `test/fixtures/`

- [ ] Capture baseline outputs and timings.
- [ ] Add `Makefile` targets:
  - `build`: `cd src && CRYSTAL_CACHE_DIR=... crystal build bam2msa.cr -o ../bin/bam2msa`
  - `test`: build + demo + regression (+ gofasta parity if available)
  - `bench`: run benchmark script
- [ ] Add regression fixtures and script covering:
  - demo byte-identical output
  - H/P CIGAR
  - `SEQ=*`
  - region 0 / reversed / beyond reference / empty
  - STDIN non-overlapping read
  - multiple regions + STDIN
  - BAM path with spaces
  - alternate `.bai` naming
  - `--measure-run-time` on stderr
  - concise error/exit code
- [ ] Run regression before fixes to confirm expected failures.

### Task 3: Region and FASTA validation

**Files:** `src/region.cr`, `src/readfasta.cr`, `src/bam2msa_cli.cr`

- [ ] `Region.parse`:
  - accept `chr:start-end`
  - reject empty/malformed
  - require `start >= 1`
  - normalize reversed coordinates (`43-15` → `15-43`)
  - expose normalized `to_s` for samtools
- [ ] `parse_regions`:
  - strip whitespace around commas
  - reject empty region list
  - preserve multiple regions per chromosome
- [ ] Validate all regions against FASTA lengths before running samtools.
- [ ] FASTA:
  - strip line whitespace
  - skip blank lines
  - reject empty IDs
  - keep requested-chromosome early-stop behavior
- [ ] Tests: all region edge cases, CRLF FASTA, whitespace FASTA.

### Task 4: CIGAR helper and read filtering

**Files:** `src/cigar.cr`, `src/bam2msa_cli.cr`/`src/msa.cr`

- [ ] `Cigar.parse` supports `M/=/X/I/D/N/S/H/P`; rejects `B`/unknown.
- [ ] Track ref span, query span, leading/trailing soft-clip lengths (ignoring H).
- [ ] Validate `SEQ` length against query span; `SEQ=*` skips the read with a stderr note.
- [ ] Compute read ref end from POS + CIGAR; skip reads with no region overlap (fixes STDIN bogus rows/crash).
- [ ] `--span-whole-region-read-only` uses reference span; document that N/deletion semantics are reference-span based.
- [ ] Tests: 10H29M10H, 14M1P15M, soft clips, SEQ=*, outside region, reverse strand.

### Task 5: CLI/I/O hardening

**Files:** `src/bam2msa_cli.cr`, `src/bam2msa.cr`

- [ ] Split entrypoint: `src/bam2msa.cr` only requires and runs; add top-level rescue with concise stderr and exit 1 (do not intercept help/version exits).
- [ ] Parse `-` via parsed `bam` argument, not `ARGV[1]`; map to a clear error or stdin policy.
- [ ] Print headers only after arguments, regions, FASTA, index, and BAM validation.
- [ ] `--measure-run-time` writes to stderr.
- [ ] samtools invocation:
  - argument array, no shell
  - check `Process.run` success
  - support `.bam.bai`, alternate `.bai`, `.csi`; CRAM `.crai` + `-T ref`
  - clear error if index/executable missing
- [ ] Reject multiple regions with `STDIN` (clear error); single-region STDIN keeps internal overlap filtering.
- [ ] Bounds guards before every reference slice; clear read-specific errors.
- [ ] Remove dead code `drive_into_cigar`/`cut_cigar_by_region` and unused `COMPILE_TIME`.
- [ ] Tests: path with space, alternate index, invalid region, missing index, samtools failure, timer separation.

### Task 6: Pairwise MSA correctness and performance

**Files:** `src/msa.cr`, `src/bam2msa_cli.cr`

- [ ] Replace per-op `+=` string concatenation with `String::Builder`/byte buffers for ref/query/consensus/colorized strings.
- [ ] Precompute uppercase reference region per region; remove per-read `upcase` and `gsub(/-/, "")`.
- [ ] Avoid building full-read MSA then slicing where practical; at minimum stop processing CIGAR after crossing region end and skip non-overlapping reads before projection.
- [ ] Parse CIGAR and SAM lines without per-op/per-line regex allocations where practical (`split('\t', 12)`, manual number+op scan).
- [ ] Preserve output semantics:
  - pairwise row internal equal width
  - insertion `I`/softclip `S`
  - deletion `D`
  - display boundary spaces/`s`
  - colorization
  - format 1/2 for valid demo input byte-identical
- [ ] Fix boundary insertion asymmetry only if it does not change demo parity; otherwise document as known limitation.
- [ ] Benchmark 25/50/100/200 kb; target near-linear and 200 kb < 1 s.
- [ ] Test issue #2 10 kb region scenario before/after.

### Task 7: gofasta parity

**Files:** `test/gofasta_parity.sh`, `test/fixtures/gofasta/`

- [ ] Require gofasta v1.2.3 path; skip with a clear message if unavailable.
- [ ] BAM → SAM with pinned samtools.
- [ ] Run `gofasta sam toPairAlign -s sample.sam -r ref.fa --start S --end E -o stdout`.
- [ ] Normalize:
  - gofasta `N` for uncovered positions vs bam2msa `-`/space
  - reference/query record order
  - supplementary/primary semantics
- [ ] Compare ungapped query/reference, insertions/deletions, region boundaries, partial coverage.
- [ ] Save expected outputs; document remaining semantic differences.

### Task 8: CHANGELOG and README

**Files:** `CHANGELOG.md`, `README.md`

- [ ] After all tests pass, write `CHANGELOG.md` with `[Unreleased]` (or `0.4.0` if approved):
  - Fixed
  - Performance
  - Changed/Compatibility
  - Tests/parity
  - Known limitations
- [ ] Include measured before/after numbers and gofasta parity results.
- [ ] Update README for changed behavior: region validation, STDIN multi-region, index naming, error handling, build/test commands.
- [ ] Do not claim unverified fixes or unmeasured performance.

### Task 9: Final verification

- [ ] `make build`
- [ ] `make test`
- [ ] `test/demo.sh`
- [ ] gofasta parity report
- [ ] Benchmarks
- [ ] Manual edge-case checks
- [ ] Review diff for accidental behavior changes
- [ ] Show diff/test results to user; commit only with explicit approval.

## Bug Checklist (from review)

P0:

- H/P CIGAR crash (`src/bam2msa.cr:225-251`)
- SEQ=* crash (`200`, `263`)
- STDIN no region filtering / bogus row (`106-118`, `282-312`, `381`)
- multi-region STDIN only first region (`69-78`, `114-117`)
- region 0/negative/reversed/empty (`544-559`, `283`)
- samtools shell injection/quoting/exit code (`102-112`)
- index naming/CRAM (`102`)
- reference bounds / BAM-FASTA mismatch (`233`, `259`, `312`, `170`)
- timer to stdout (`65`, `73`)
- unhandled exceptions/stack traces/header-before-validation (`86-104`, raises throughout)

P1:

- span semantics with N/deletions (`172`, `255`)
- boundary insertion asymmetry (`302-308`)
- FASTA whitespace (`readfasta.cr:43`)
- `ARGV[1] == "-"` (`51`)
- dead code (`389-542`), unused `COMPILE_TIME` (`43`)
- multiple headers per region; format 2 ungapped ref line

Performance:

- O(n²) `+=` (`233-247`, `293-329`, `351-374`, `579-600`)
- per-read `gsub` (`125`, `141`, `381`)
- whole-read processing before region cut
- regex-heavy split/CIGAR scan

## Out of Scope

- global MSA
- WASM/Web
- Rust rewrite
- unique allele frequency
- new features beyond bug fixes/performance/parity
- clinical validation

## Open Decisions

- Crystal is a stopgap before Rust/WASM, or the final stack?
- Commit permission: small commits on branch vs review-then-commit.
- CHANGELOG language: English vs Chinese; version `Unreleased` vs `0.4.0`.
- Add `--output-format 3` (two-column) now or later.

## Current Status (2026-12-02)

- [x] Crystal pairwise CLI stabilized: H/P, SEQ=*, region validation, STDOUT/stdin behavior, samtools invocation/index/exit handling, BAM/FASTA checks, error handling, broken-pipe handling.
- [x] Quadratic string building replaced with `String::Builder`; release build benchmark:
  - 25 kb: ~0.00 s (was 0.28 s)
  - 50 kb: ~0.00 s (was 1.11 s)
  - 100 kb: ~0.00 s (was 4.17 s)
  - 200 kb: ~0.00 s (was 15.81 s)
  - 10 kb region / ~100x synthetic: ~0.5 s.
- [x] Positive dataset vendored:
  - 60 gofasta v1.2.3 cases (BAM + expected MSA; 20 regions per dataset)
  - 20 real BWA demo-BAM cases
  - 2 SAMv1 canonical cases
  - 205 synthetic BAM + expected-MSA cases with a 37-category full/local coverage grid and visible-character cases
  - 4 real CRISPResso2 smallGenome BAM cases (full chr9/chr11 + HEK3/FANCF amplicons)
- [x] `make test` runs the 61-case small subset; `make positive` runs all 291 cases.
- [x] v0.6.0 character semantics: gap/boundary/softclip flags and metadata columns.
- [x] Live gofasta v1.2.3 `sam toPairAlign` parity passes.
- [ ] Rust/WASM/global MSA remain out of scope for this branch.
