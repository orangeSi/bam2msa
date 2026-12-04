# bam2msa

**Current version: v0.7.0 (2026-12-04)**

Convert an alignment BAM/CRAM file to pairwise read-vs-reference alignments
(MSA-style rows) in a selected reference region, or emit a deterministic
reference-anchored global MSA with `--msa`. This release includes the
stabilized Crystal pairwise implementation plus deterministic global MSA
output, with correctness fixes, linear-time alignment construction, and a
vendored positive dataset with expected pairwise MSAs.

## What changed in v0.7.0

- Added `--msa` for deterministic reference-anchored global MSA output.
- Added fixed insertion slots per reference boundary, maximum-width padding,
  boundary/softclip-to-gap conversion, reference-first aligned FASTA, and
  80-column wrapping.
- Added `GlobalMsa::Builder` and unit/CLI tests, including terminal insertions,
  multi-region BAM, and CRISPResso2 smoke coverage.
- `make release-check` now gates specs, MSA tests, all 292 positive cases, and
  per-case timing before a release tag.

## What changed in v0.6.1

- Added a CRISPResso2 40 bp short-region positive case (`chr9:1000-1039`);
  the positive suite is now 292 cases, 62 in the small subset.
- Buffered stdout instead of flushing on every newline; this keeps output
  unchanged while reducing write overhead on output-heavy runs.
- Added the real BWA demo-BAM fixture and the same-SAM core throughput
  benchmark.

## What changed in v0.6.0

- Replaced `--display-read-boundary` with explicit character controls:
  `--gap-char` (default `-`), `--boundary-char` (default `~`), and
  `--softclip-char` (default `s`); all must be single characters and cannot
  be `A/C/G/T/N`.
- `ref_msa` never contains boundary/softclip characters; it is the reference
  sequence plus `gap-char` only at insertion columns.
- `query_msa` distinguishes internal deletion (`gap-char`), outside-read
  positions (`boundary-char`), and terminal soft clips (`softclip-char`).
- `consensus` uses `boundary-char` for uncovered positions and the configured
  `softclip-char` for soft clips.
- Added trailing metadata columns to formats 1 and 2:
  `read_start`, `read_end`, `softclip_left`, `softclip_right`.
- Expanded the positive suite to 287 cases, including visible-character tests
  for boundary, internal deletion, and soft clip combinations.
- `make test` runs 59 cases; `make positive` runs all 287.

## What changed in v0.5.0

- Expanded the positive dataset to 281 cases and added a 37-category
  full/local synthetic coverage grid.

## Core fixes carried from v0.4.0

- Fixed hard-clip (`H`) and padding (`P`) CIGAR crashes, `SEQ=*`, region
  validation, STDIN overlap/multi-region handling, BAM index/CRAM handling,
  BAM/FASTA length checks, timer output, and error reporting.
- Removed the quadratic string-building bottleneck with `String::Builder`.

See [CHANGELOG.md](CHANGELOG.md) for details.

## Scope of v0.7.0

The CLI implements **pairwise read-vs-reference alignment** by default and
deterministic reference-anchored **global MSA output** via `--msa`.
WebAssembly/Web UI, the Rust rewrite, allele frequency tables, and MSA
consensus/concatenation are deferred to later work.

## Build and test

The Crystal source is under `src/`. The vendored Admiral library is in
`src/lib/`, so build from `src/` or use the Makefile. The Crystal cache directory
must be writable.

```bash
make build                              # builds bin/bam2msa
make test                               # specs + demo + regression + MSA + 62-case positive subset
make positive                           # full 292-case positive dataset
make msa-test                           # global MSA CLI tests
make test GOFASTA=/path/to/gofasta      # also runs live gofasta v1.2.3 parity
make bench                              # single-read benchmarks
make core-bench GOFASTA=/path/to/gofasta # fair same-SAM core throughput benchmark
make release-check                      # specs + MSA tests + all positive cases: accuracy + timing
```

If the default `crystal` is not the supported 1.13.x toolchain, pass it explicitly:

```bash
make build CRYSTAL=/path/to/crystal-1.13.3/bin/crystal
```

If the default Crystal cache is read-only:

```bash
make build CRYSTAL_CACHE_DIR=/tmp/bam2msa-crystal-cache
```

## Usage

```bash
$ cd test/
$ ../bin/bam2msa ref.fa out.bwa.bam NC_045512.2_1bp_to_1680bp:15-43 \
    | cut -f 1-6 | column -ts $'\t' | less -RS
#query_msa                     ref_msa                        consensus_msa                  ref_cut_region                   query_id  r1_or_r2
CC--CCCAGGTAACAAACCAACCAACCTT  CCTTCCCAGGTAACAAACCAACCAACTTT  ==DD======================X==  NC_045512.2_1bp_to_1680bp:15-43  clone1    se
               AACCAACCAACCTT  CCTTCCCAGGTAACAAACCAACCAACTTT                 ===========X==  NC_045512.2_1bp_to_1680bp:15-43  clone2    se
```

`--output-format 2`:

```bash
$ ../bin/bam2msa ref.fa out.bwa.bam NC_045512.2_1bp_to_1680bp:15-43 \
    --output-format 2 | cut -f 1-7 | column -ts $'\t' | less -RS
#seq_type  id                               alignment                      consensus                      r1_or_r2  read_strand
ref        NC_045512.2_1bp_to_1680bp:15-43  CCTTCCCAGGTAACAAACCAACCAACTTT
query      clone1                           CC--CCCAGGTAACAAACCAACCAACCTT  ==DD======================X==  se        +
query      clone2                                          AACCAACCAACCTT                 ===========X==  se        -
```

Colored SNP/indel output:

```bash
$ ../bin/bam2msa ref.fa out.bwa.bam NC_045512.2_1bp_to_1680bp:15-43 \
    --colorize-snp-indel 1 --output-format 2 | cut -f 1-7 | column -ts $'\t' | less -RS
```

Global MSA output (one aligned FASTA block per region, reference first):

```bash
bam2msa ref.fa sample.bam chr1:1000-1039 --msa
```

![bam2msa demo image](./test/bam2msa_demo3.png)

## Options

```text
Usage:
  bam2msa [flags...] <ref> <bam> <regions> [arg...]

Flags:
  --colorize-snp-indel (default: 0)
  --gap-char (default: -)
  --boundary-char (default: ~)
  --softclip-char (default: s)
  --measure-run-time (default: 0)
  --msa
  --primary-only (default: 1)
  --span-whole-region-read-only (default: 0)
  --output-format (default: 1)
  --help
  --version

Arguments:
  ref       reference FASTA
  bam       BAM/CRAM file, or STDIN
  regions   1-based, inclusive: chr1:1000-1200,chr2:2000-2300
```

## Behavior notes

- Regions are 1-based inclusive: `chr1:100-200`.
- Reversed regions are normalized (`chr1:200-100` becomes `chr1:100-200`).
- Empty regions, zero/negative starts, and regions beyond the FASTA length are rejected.
- Multiple regions are supported for BAM/CRAM input, but STDIN supports one region.
- BAM/CRAM `@SQ` reference names and lengths must match the loaded FASTA; mismatches fail before output.
- BAM indexes may be named `sample.bam.bai`, `sample.bai`, or `sample.bam.csi`;
  CRAM indexes may be `sample.cram.crai` or `sample.crai`.
- Use `STDIN` (not `-`) to read SAM from standard input.
- Run-time measurements are written to stderr.
- Errors are reported as concise `error: ...` messages with exit code 1.
- Default characters: internal gap `-`, read-boundary `~`, soft clip `s`.
- `ref_msa` contains only reference bases and `gap-char` at insertion columns;
  it never contains `boundary-char` or `softclip-char`.
- `query_msa` can contain `boundary-char` (outside read), `softclip-char`
  (terminal soft clip), and `gap-char` (internal deletion).
- `consensus` uses `boundary-char` for uncovered positions and
  `softclip-char` for soft clips.
- Formats 1 and 2 append `read_start`, `read_end`, `softclip_left`,
  `softclip_right`.
- For a pure MSA-safe output, use:
  `--gap-char - --boundary-char - --softclip-char -`.
- --msa emits one aligned FASTA block per region. The reference row is first,
  insertion slots are padded to the maximum length at each reference boundary,
  and boundary/softclip characters are converted to gap-char.

## Pairwise correctness

The pairwise mode is checked against gofasta `sam toPairAlign` when gofasta is
available. gofasta represents uncovered reference positions with `N`; the parity
harness normalizes those to `-` before comparing.

## Positive datasets

`test/positive/` contains paired `(BAM, expected pairwise MSA)` cases. Every
positive row must provide both `expected.tsv` and `expected.fa`.

- 60 vendored gofasta v1.2.3 cases: 20 reference regions each for `aln_pairwise`, `aln_equals`, and `aln_twosq_pairwise` (`public/gofasta/`)
- 20 real BWA demo-BAM cases across full/local reference regions (`public/real_bwa/`)
- 2 SAMv1 canonical cases (`public/sam_spec/`)
- 5 CRISPResso2 smallGenome BAM cases (full chr9/chr11, HEK3/FANCF amplicons, and a 40 bp chr9 short region, `public/crispresso2/`)
- 205 independent synthetic BAM + expected-MSA cases (`synthetic/`), including a 37-category × full/local_inside/local_span coverage grid and visible boundary/softclip character tests

The full suite covers full-reference and local regions, CIGAR
`M/=/X/I/D/N/S/H/P`, boundary insertions/deletions, partial coverage, flags,
multiple reads/references, reversed regions, long reads, and a real BWA BAM.
The synthetic coverage grid has 37 categories in full, local-inside, and
local-span contexts.

```bash
make test       # 62-case small subset
make positive   # all 292 cases
```

See [test/positive/README.md](test/positive/README.md) for provenance,
attribution, and excluded cases.

## Positive dataset test results

For every positive row, bam2msa is run with the parameters recorded in
`test/positive/manifest.tsv`; its output is normalized to
`query_id / Aligned_Sequence / Reference_Sequence` and compared with the
vendor-generated expected MSA. The full result is 292/292 matches.

bam2msa command template:

```bash
bin/bam2msa <ref> <bam> <region> \
  --primary-only <0-or-1> \
  --span-whole-region-read-only 0 \
  --gap-char <char> --boundary-char <char> --softclip-char <char>
```

| Source | Cases (small) | bam2msa parameters | Positive MSA generation | bam2msa output | Positive output | Match |
|---|---:|---|---|---|---|---|
| gofasta v1.2.3 | 60 (6) | `primary=1`, `span=0`, `gap=-`, `boundary=-`, `softclip=-`; 20 regions × 3 datasets | `gofasta sam toPairAlign -s ... -r ... --start S --end E -o stdout`; `N`→`-`; `parse_gofasta.py` | Format 1 TSV (15 columns, including metadata), normalized to query/ref columns | `expected.tsv` + `expected.fa` | 60/60 |
| real BWA demo BAM | 20 (3) | `primary=1`, `span=0`, `gap=-`, `boundary=-`, `softclip=-`; 20 regions | gofasta v1.2.3 `sam toPairAlign`; `parse_gofasta.py` | Format 1 TSV, normalized to query/ref | `expected.tsv` + `expected.fa` | 20/20 |
| SAMv1 canonical | 2 (2) | `primary=1` and `primary=0`; `gap=-`, `boundary=-`, `softclip=-`; `ref:1-45` | `python3 test/positive/public/sam_spec/build.py` | Format 1 TSV, normalized to query/ref | `expected.tsv` + `expected.fa` | 2/2 |
| CRISPResso2 smallGenome BAM | 5 (3) | `primary=1`, `span=0`, `gap=-`, `boundary=-`, `softclip=-`; full chr9/chr11, HEK3/FANCF amplicons, and 40 bp chr9 short region | BAM→SAM; gofasta v1.2.3 `sam toPairAlign --start/--end`; `parse_gofasta.py` | Format 1 TSV, normalized to query/ref | `expected.tsv` + `expected.fa` | 5/5 |
| synthetic base | 88 (42) | `primary=1` (86 cases), `primary=0` (2); `gap=-`, `boundary=-`, `softclip=-` | `python3 test/positive/synthetic/generate.py` (generates SAM/BAM/expected from edit scripts) | Format 1 TSV, normalized to query/ref | `expected.tsv` + `expected.fa` | 88/88 |
| synthetic grid | 111 (0) | `primary=1` (105), `primary=0` (6); `gap=-`, `boundary=-`, `softclip=-`; 37 categories × full/local_inside/local_span | `python3 test/positive/synthetic/generate.py` | Format 1 TSV, normalized to query/ref | `expected.tsv` + `expected.fa` | 111/111 |
| synthetic visible chars | 6 (6) | `primary=1`; `gap=-`, `boundary=~`, `softclip=s` | `python3 test/positive/synthetic/generate.py` | Format 1 TSV with `~`/`s`/`-`; ref has no `~`/`s` | `expected.tsv` + `expected.fa` with `~`/`s` | 6/6 |
| **Total** | **292 (62)** | per-row in `test/positive/manifest.tsv` | — | — | — | **292/292** |

`make test` runs the 62-case small subset; `make positive` runs all 292 cases.
The gofasta live parity check also passes:

```text
ok, positive tests passed: 62 cases (small_only=1)
ok, gofasta toPairAlign parity passed!
ok, positive tests passed: 292 cases (small_only=0)
```

### gofasta positive-case startup timing

These are the 60 small gofasta cases, each run as a separate process. Each
`aln_pairwise` / `aln_twosq_pairwise` case has ~6 effective reads;
`aln_equals` has ~3. This table is about startup overhead, not core throughput.

| Dataset | Cases | gofasta | bam2msa | Result |
|---|---:|---:|---:|---:|
| aln_pairwise | 20 | 0.0397 s | 0.0602 s | gofasta 1.52x faster |
| aln_equals | 20 | 0.0365 s | 0.0599 s | gofasta 1.64x faster |
| aln_twosq_pairwise | 20 | 0.0392 s | 0.0601 s | gofasta 1.53x faster |
| **Total** | **60** | **0.1154 s** | **0.1802 s** | **gofasta 1.56x faster** |

## Core benchmark (same SAM via stdin)

This benchmark isolates the alignment/formatting core: both tools consume the
exact same SAM through stdin, write output to `/dev/null`, and use a 10 kb
reference with a 2 kb region and mixed `M/I/D/S` CIGARs. Times are the minimum
of 3 runs after warm-up. Run it with:

```bash
make core-bench CRYSTAL=/path/to/crystal GOFASTA=/path/to/gofasta
# or
GOFASTA=/path/to/gofasta BAM2MSA=bin/bam2msa python3 test/bench_core.py --reps 3
```

| Reads | gofasta | bam2msa | bam2msa speedup |
|---:|---:|---:|---:|
| 1,000 | 0.3919 s | 0.0221 s | 17.7x |
| 5,000 | 1.9244 s | 0.1042 s | 18.5x |
| 10,000 | 3.8551 s | 0.2078 s | 18.6x |
| 20,000 | 7.7215 s | 0.4122 s | 18.7x |

The tiny positive-dataset cases are dominated by process startup (gofasta
~1.5x faster there); this same-SAM benchmark amortizes startup and measures
core throughput, where bam2msa is about 18x faster on the tested workload.

Why the gap is workload-dependent:

- gofasta `toPairAlign` builds the full-reference alignment for every query
  first and applies `--start/--end` by trimming afterwards. Its time is
  therefore almost independent of the requested region size.
- bam2msa projects each CIGAR directly onto the requested region and builds
  only the region-sized output.

With the same 1,000-read SAM and a 10 kb reference:

| Region | gofasta | bam2msa | bam2msa speedup |
|---|---:|---:|---:|
| 1-2,000 | 0.39 s | 0.02 s | ~18x |
| 1-10,000 | 0.39 s | 0.08 s | ~5x |

gofasta also handles multi-record/insertion normalization and writes the
reference sequence per query; bam2msa is optimized for per-read region
projection and carries fewer per-query allocations. This benchmark is a
workload-specific comparison, not a claim that bam2msa is universally faster.

### CRISPResso2 smallGenome BAM (500 reads)

`Both.Cas9.fastq.smallGenome.bam` contains 500 reads over `chr9`/`chr11`.
gofasta reads a BAM-derived SAM; bam2msa reads the BAM. Both write to
`/dev/null`; times are the minimum of 5 runs after warm-up. The four regions
are full chr9/chr11 and the HEK3/FANCF amplicons.

| Region | gofasta (SAM path) | bam2msa (BAM path) | bam2msa speedup |
|---|---:|---:|---:|
| chr9:1-2160 | 0.2007 s | 0.0102 s | 19.7x |
| chr9:962-1198 | 0.2007 s | 0.0054 s | 37.0x |
| chr11:1-2300 | 0.2014 s | 0.0104 s | 19.3x |
| chr11:1024-1274 | 0.2001 s | 0.0055 s | 36.2x |
| **Total** | **0.8029 s** | **0.0316 s** | **25.4x** |

Both tools also read the identical SAM through stdin (same-SAM core path):
total 0.8012 s for gofasta vs 0.0222 s for bam2msa, about 36x faster. Gofasta's
time is essentially independent of the selected region because it builds the
full-reference alignment first and trims afterwards; bam2msa projects only the
requested region.

## Performance

String building is linear in input size; the previous quadratic behavior on long
reads has been removed. Release-build single-read timings (same input):

| Read length | Before | After |
|---|---:|---:|
| 25 kb | 0.29 s | ~0.00 s |
| 50 kb | 1.12 s | ~0.00 s |
| 100 kb | 4.36 s | ~0.00 s |
| 200 kb | 16.07 s | ~0.00 s |

A synthetic 10 kb region at ~100x coverage (150 bp single-end reads, 191 MB
output) completes in about 0.5 s.

## Known limitations

- Gapped/padded reference cases, `--skip-insertions`, and
  supplementary-combining gofasta cases are not yet supported.
- BioExt/GIAB/htslib are not part of the positive dataset; htslib and GIAB do
  not provide committed pairalign-MSA truth. The CRISPResso2 BAM is tested for
  region/pairwise behavior, not CRISPResso2 allele-table alignment compatibility.
- CRAM is smoke-tested but not covered by a large CRAM fixture.
- Pairwise left/right boundary insertions follow existing pairwise cut semantics;
  `--msa` instead uses reference-anchored fixed insertion slots that are
  left-aligned and right-padded.
- WASM/Web, Rust rewrite, and unique allele frequency tables are out of scope for
  v0.6.1. `--msa` emits one independent alignment per region and does not produce
  a consensus row, allele-frequency table, or multi-region concatenation.

## WebAssembly

The existing WASM build script is `src/cr.to.wasm.sh`. It is legacy and is not
part of the v0.6.1 test/release matrix:

```bash
samtools view data/out.bwa.bam \
  | wasmer --dir=data/ src/bam2msa_final.wasm -- data/ref.fa STDIN NC_045512.2_1bp_to_1680bp:1-1680
```

## Release

Before creating a release tag, run:

```bash
make release-check
```

This runs the Crystal specs, `make msa-test`, and all 292 positive cases against
their expected MSAs, then measures each case with the release binary. Do not tag
a release if this check fails.

- Tag: `v0.7.0`
- Branch: `feature/true-msa`
- See [CHANGELOG.md](CHANGELOG.md).
