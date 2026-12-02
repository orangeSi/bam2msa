# bam2msa

Convert an alignment BAM file to pairwise read-vs-reference alignments / MSA-style rows
(requires `samtools`).

## Build and test

The Crystal source is under `src/`. The vendored Admiral library is in `src/lib/`, so
build from the `src/` directory or use the Makefile. The Crystal cache directory must be
writable.

```bash
make build                              # builds bin/bam2msa
make test                               # specs + demo + regression + small positive set
make positive                           # full positive dataset (94 cases)
make test GOFASTA=/path/to/gofasta      # also runs live gofasta v1.2.3 parity
make bench                              # single-read benchmarks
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

![bam2msa demo image](./test/bam2msa_demo3.png)

## Options

```text
Usage:
  bam2msa [flags...] <ref> <bam> <regions> [arg...]

Flags:
  --colorize-snp-indel (default: 0)
  --display-read-boundary (default: 1)
  --measure-run-time (default: 0)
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
- `--output-format 1` and `--output-format 2` remain compatible with the existing demo
  output for valid inputs.

## Pairwise correctness

The pairwise mode is checked against gofasta `sam toPairAlign` when gofasta is available.
gofasta represents uncovered reference positions with `N`; the parity harness normalizes
those to `-` before comparing.

## Positive datasets

`test/positive/` contains paired `(BAM, expected pairwise MSA)` cases:

- 4 vendored gofasta v1.2.3 cases (`public/gofasta/`)
- 2 SAMv1 canonical cases (`public/sam_spec/`)
- 88 independent synthetic BAM + expected-MSA cases (`synthetic/`)

`make test` runs the small subset; `make positive` runs all 94 cases. Every
positive row must provide both `expected.tsv` and `expected.fa`. See
[test/positive/README.md](test/positive/README.md) for provenance and
attribution.

## Performance

String building is linear in the input size; the previous quadratic behavior on long
reads has been removed. Example single-read timings (same input):

| Read length | Before | After |
|---|---|---|
| 25 kb | 0.28 s | ~0.00 s |
| 50 kb | 1.11 s | ~0.01 s |
| 100 kb | 4.17 s | ~0.02 s |
| 200 kb | 15.81 s | ~0.04 s |

## Tests

```bash
make test
```

The test suite includes Crystal specs for region/CIGAR parsing, the demo dataset,
regression cases for the fixed bugs, optional gofasta parity, and a benchmark script.

## WebAssembly

The existing WASM build script is `src/cr.to.wasm.sh`. The current WASM entrypoint reads
SAM from STDIN and a reference path from the virtual filesystem:

```bash
samtools view data/out.bwa.bam \
  | wasmer --dir=data/ src/bam2msa_final.wasm -- data/ref.fa STDIN NC_045512.2_1bp_to_1680bp:1-1680
```

See [CHANGELOG.md](CHANGELOG.md) for the current fixes and known limitations.
