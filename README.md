# bam2msa

**Current version: v0.9.0 (2026-12-18)**

`bam2msa` converts a BAM/CRAM alignment file into read-vs-reference alignments
for a selected genomic region. It supports two alignment output modes and
optional variant annotation:

- **Pairwise mode** (default): one gapped read-vs-reference row per read.
- **Global MSA mode** (`--msa`): one aligned FASTA block per region, with the
  reference first and all reads column-aligned.
- **Variant annotation** (opt-in): per-read SNP/insertion/deletion detail rows
  and per-read CDS protein-change summaries written to a separate TSV.

The implementation is written in Crystal and uses `samtools` for BAM/CRAM
access.

## What changed in v0.9.0

- Added `--annotation PATH` and `--annotation-out PATH` for optional per-read
  variant annotation against GFF3, GTF, or GenBank coding annotations.
- Added `--annotation-format auto|gff3|gtf|genbank` and
  `--genetic-code N` (NCBI tables 1, 2, 3, 4, 5, 11, 12, 13, 21, 23).
- Annotation output is a plain 24-column TSV with `variant` detail rows and
  `read_cds` summary rows; existing pairwise TSV, `--msa`, and `--vcf` output
  are unchanged.
- Added `make annotation-test` and annotation fixtures for GFF3, GTF, and
  GenBank integration coverage.

### Earlier changes in v0.8.0

- Renamed the pairwise metadata columns `read_start` and `read_end` to
  `ref_align_start` and `ref_align_end` to clarify that they are reference
  alignment coordinates.
- Added `read_align_start`, `read_align_end`, and `read_length` metadata columns
  for the stored query sequence, including hard/soft clip offsets and read orientation.
- Added `--vcf PATH` per-read SNP/insertion/deletion VCF output and independent
  synthetic expected VCF validation.
- `--colorize-snp-indel 1` now forces ANSI colors through pipes and `cut -f`;
  SNP is red, deletion blue, insertion magenta.
- Linux release builds use Crystal's static linking, removing the host glibc
  requirement from Linux x86_64 and aarch64 binaries.

## Features

- Region-based projection: only the requested reference interval is built.
- Pairwise TSV output with optional colored SNP/indel display.
- Deterministic reference-anchored global MSA output.
- Optional per-read variant annotation from GFF3, GTF, and GenBank coding
  annotations, with genetic-code translation and combined per-read CDS
  protein-change summaries.
- Point mutations, internal deletions, insertions, terminal insertions, and
  multiple insertion sites.
- Multiple regions per invocation; each region gets an independent MSA block.
- BAM, CRAM, and SAM-on-STDIN input.
- Configurable gap, boundary, and soft-clip characters.
- Positive dataset covering gofasta, real BWA, SAMv1, CRISPResso2, and
  synthetic CIGAR cases.

## Requirements

- Crystal **1.22.3** (tested release toolchain)
- `samtools` available in `PATH`
- An indexed BAM/CRAM for file input
- `make` and Python 3 for the test suite
- `gofasta` is optional; parity outputs are cached under `test/cache/gofasta/`,
  so it is only needed on a cache miss or explicit cache refresh

`samtools` is a runtime dependency and is **not bundled** in release archives.

## Install a release binary

When a release is published, the GitHub Release contains:

```text
bam2msa-vX.Y.Z-linux-x86_64.tar.gz
bam2msa-vX.Y.Z-linux-aarch64.tar.gz
bam2msa-vX.Y.Z-macos-x86_64.tar.gz
bam2msa-vX.Y.Z-macos-arm64.tar.gz
SHA256SUMS
```

Linux archives contain statically linked binaries and do not require a
matching host glibc version. macOS archives are dynamically linked and
unsigned.

Install `samtools` separately:

```bash
# Debian/Ubuntu
sudo apt-get install samtools

# macOS
brew install samtools
```

macOS binaries are currently **unsigned**. If Gatekeeper blocks the first
launch, allow it in System Settings or remove the quarantine attribute:

```bash
xattr -d com.apple.quarantine bam2msa
```

Native Windows release binaries are not currently provided. Windows users can
use WSL with a Linux release.

## Build from source

```bash
git clone https://github.com/orangeSi/bam2msa.git
cd bam2msa
make build
./bin/bam2msa --version
```

If `crystal` is not on `PATH`:

```bash
make build CRYSTAL=/path/to/crystal
```

## Quick start

The command form is:

```bash
bam2msa [options] <reference.fa> <sample.bam|STDIN> <region>
```

| Argument | Meaning |
|---|---|
| `reference.fa` | Reference FASTA used by the BAM/CRAM |
| `sample.bam` | Indexed BAM/CRAM, or `STDIN` for SAM input |
| `region` | 1-based inclusive region, e.g. `chr1:1000-1200` |

Use `--msa` when you want aligned FASTA instead of pairwise TSV.

### Pairwise output

```bash
./bin/bam2msa \
  reference.fa \
  sample.bam \
  chr1:1000-1200 \
  > pairs.tsv
```

`pairs.tsv` contains one read-vs-reference row per accepted read. The default
format has 18 columns; see [Output](#output).

### Global MSA with multiple reads and an insertion

The repository includes a committed BAM with three reads and an insertion
inside this region:

```bash
./bin/bam2msa \
  test/positive/synthetic/ref.fa \
  test/positive/synthetic/cases/grid_local_inside_multi_read/sample.bam \
  chr1:50-90 \
  --msa
```

Output:

```text
>ref_chr1:50-90
TACGAAGCGAGTATCGTCTCGACCATACTAAGGTTGCCC-AA
>r1
TACGAAGCGAGTATCGTCTC----------------------
>r2
TACGAAGCGAGTATCGTCTCGACCATACTAAGGTTGCCCAAA
>r3
-ACGAAGCGAGTATCGTCTCGACCATACTAAGGTTGCCC-AA
```

All four rows have length 42. In this example:

- `r2` has a one-base insertion after reference position 88
- the reference row gets one `-` at that insertion slot
- `r1` covers the region start through position 69, then is padded with gaps
- `r3` has a leading deletion at the region start
- the reference is always the first FASTA record

This example uses the committed test BAM. Replace it with your own indexed BAM
and reference for real data.

### Multiple regions

```bash
./bin/bam2msa \
  reference.fa \
  sample.bam \
  chr1:1000-1100,chr2:500-600 \
  --msa \
  > regions.msa.fa
```

Each region produces an independent FASTA block, in command-line order.

### SAM through STDIN

```bash
samtools view sample.bam chr1:1000-1200 \
  | ./bin/bam2msa reference.fa STDIN chr1:1000-1200
```

STDIN supports exactly one region.

## Input requirements

- Regions use 1-based inclusive coordinates: `chr1:1000-1200`.
- Reversed regions such as `chr1:1200-1000` are normalized.
- BAM/CRAM reference names and lengths must match the FASTA.
- Index names accepted:
  - `sample.bam.bai`
  - `sample.bai`
  - `sample.bam.csi`
  - `sample.cram.crai`
  - `sample.crai`
- `STDIN` must be used instead of `-`.

## Output

### Default format 1

```text
#query_msa	ref_msa	consensus_msa	ref_cut_region	query_id	r1_or_r2	read_strand	FLAG_in_Bam	POS_in_Bam	MAPQ	CIGAR	ref_align_start	ref_align_end	softclip_left	softclip_right	read_align_start	read_align_end	read_length
```

The trailing metadata columns are:

- `ref_align_start`: 1-based reference start of the aligned read
- `ref_align_end`: 1-based inclusive reference end
- `softclip_left`: leading CIGAR soft-clip length
- `softclip_right`: trailing CIGAR soft-clip length
- `read_align_start`: 1-based start of the aligned portion in the read's original 5'-to-3' orientation, including hard/soft clip offsets
- `read_align_end`: 1-based inclusive end of the aligned portion in the read's original 5'-to-3' orientation, including hard/soft clip offsets
- `read_length`: original query length, including hard and soft clip lengths

`ref_align_start` and `ref_align_end` describe the full alignment on the
reference, not the region boundaries.

### Format 2

```bash
./bin/bam2msa reference.fa sample.bam chr1:1000-1200 --output-format 2
```

Format 2 emits a `ref` row followed by `query` rows.

### VCF output

`--vcf PATH` writes per-read variant records to a VCF file while stdout keeps
the normal pairwise or `--msa` output:

```bash
./bin/bam2msa reference.fa sample.bam chr1:1000-1200 --vcf variants.vcf
```

Each VCF data row represents one SNP, insertion, or deletion in one read:

- a read with multiple variants produces multiple rows with the same `READ_ID`
- reads with no variant produce no row
- records preserve region and BAM read order; they are not coordinate-sorted
- `D` is emitted as `DEL`; `N` reference skips are not emitted
- `S`, `H`, and `P` do not produce variant records
- VCF has no sample columns; read information is in `INFO`:
  `READ_ID`, `EVENT`, `STRAND`, `MAPQ`, `CIGAR`
- indels use a left anchor when available; at reference position 1 a right
  anchor is used
- `--vcf -` is rejected because stdout is reserved for the alignment output
- `--vcf` can be combined with `--colorize-snp-indel`; VCF itself stays plain

Example:

```bash
./bin/bam2msa test/positive/synthetic/ref.fa \
  test/positive/synthetic/cases/insertion_inside/sample.bam \
  chr1:1-200 --vcf variants.vcf > /dev/null
```

For the insertion case, `variants.vcf` contains:

```text
chr1	10	.	C	CGG	.	PASS	READ_ID=r1;EVENT=INS;STRAND=+;MAPQ=60;CIGAR=10M2I40M
```

The synthetic positive suite also provides expected per-read VCF files, and
`make vcf-gofasta-test` cross-checks common records against `gofasta sam variants`.
`gofasta` intentionally omits some start-boundary indels; those become tracked
boundary exceptions while all common records must match.

### Variant annotation output

`--annotation PATH` together with `--annotation-out PATH` writes a separate
per-read annotation TSV while stdout keeps the normal pairwise or `--msa`
output:

```bash
./bin/bam2msa test/positive/synthetic/ref.fa \
  test/positive/synthetic/cases/grid_full_mismatch_X/sample.bam \
  chr1:1-200 \
  --annotation test/annotation/fixtures/test.gff3 \
  --annotation-out variants.annotation.tsv
```

Annotation is opt-in and requires both flags. Supported inputs:

- `--annotation-format auto|gff3|gtf|genbank` (default `auto`)
- `auto` detects GenBank via `LOCUS`/`FEATURES`, GFF3 via `##gff-version 3`
  and `ID=`/`Parent=`, and GTF via `gene_id "..."`/`transcript_id "..."`, with
  filename-extension fallback (GenBank extensions include `.gb`, `.gbk`, and
  `.gbff`); ambiguous GFF3/GTF input requires an explicit format
- GFF3/GTF input supports `CDS`, `gene`, and `mRNA`/`transcript` features,
  including split CDS segments and negative-strand CDS
- GenBank input supports `LOCUS`, `FEATURES`, `CDS` locations (`join`,
  `complement`, `<`, `>`, `codon_start`), and standard qualifiers
- features on contigs not requested by the run are ignored; out-of-range
  features on requested contigs fail with the source path and line
- `--genetic-code N` overrides annotation `transl_table` metadata; `0`
  (default) uses the annotation table, otherwise table 1. Supported tables are
  1, 2, 3, 4, 5, 11, 12, 13, 21, and 23.

Output columns (24 tab-separated fields):

```text
record_type	read_id	region	chrom	pos	ref	alt	event	read_strand	mapq	cigar	gene_id	gene_name	transcript_id	cds_id	strand	cds_position	codon_position	codon_ref	codon_alt	aa_ref	aa_alt	aa_change	consequence
```

Two record types are emitted:

- `variant`: one read variant × one overlapping annotation. For variants in a
  CDS, codon and amino-acid fields describe the combined read-haplotype
  context; variants overlapping no CDS are retained as `noncoding` (within a
  gene/transcript feature) or `intergenic`.
- `read_cds`: one read × one overlapping CDS that had at least one variant,
  summarizing the combined final protein change. `pos`, `ref`, `alt`, `event`,
  and codon fields are empty.

`aa_change` notation:

- substitution: `D614G`; synonymous: `D614=`
- stop gain: `Q614*`; stop loss: `*614Q`
- in-frame deletion/insertion: `10_11del`, `10_11insAA`
- frameshift: `10fs`
- multiple changes in one `read_cds` row: semicolon-separated

Consequence values: `synonymous`, `missense`, `nonsense`, `start_lost`,
`stop_lost`, `inframe_insertion`, `inframe_deletion`, `frameshift`,
`noncoding`, `intergenic`, `complex`, `unknown`.

In-frame indel `variant` rows report `start_lost`, `nonsense`, or `stop_lost`
when that indel itself accounts for the start/stop codon effect, matching the
`read_cds` summary. When an independent edit causes the start/stop effect (for
example a stop-loss SNP alongside an upstream in-frame deletion), the indel
detail remains `inframe_deletion` or `inframe_insertion` while the combined
`read_cds` row carries the start/stop consequence.

Rows are deterministic: requested region order, read order, variant detail
rows in CIGAR order with overlapping annotations sorted by start, transcript
ID, and CDS ID, then `read_cds` summaries in the same annotation order.
Annotation works with `--vcf` (variants are extracted once and shared) and
with `--msa`; it never changes stdout, MSA FASTA, or VCF bytes. Annotation
TSV is always plain text even when `--colorize-snp-indel 1` colorizes stdout.

Validation and output safety:

- `--annotation` and `--annotation-out` must be supplied together
- `--annotation-out -` is rejected
- `--annotation-out` must not overwrite the BAM/CRAM, reference FASTA,
  annotation input, or `--vcf` path
- output uses a temporary file and atomic rename on success; failures remove
  the temporary file
- invalid formats, unsupported genetic codes, and malformed annotations fail
  with `error:` before any alignment stdout or annotation output is written

### MSA format

`--msa` emits aligned FASTA and suppresses pairwise TSV output.

- Reference header: `>ref_<region>`
- Read headers: `>query_id`
- One FASTA block per region
- Sequences wrapped at 80 columns
- Standard gaps use `--gap-char` (default `-`)
- `--output-format` and `--colorize-snp-indel` are ignored

See [Global MSA with an insertion](#global-msa-with-an-insertion) for a
BAM-backed example with an insertion inside the region.

In MSA mode:

- Point mutations are preserved as the read base.
- Internal deletions become gaps.
- Insertions at the same reference boundary share one fixed slot.
- The slot width is the maximum insertion length at that boundary.
- Insertions are left-aligned and right-padded with gaps.
- Terminal insertions are supported in the final slot.
- Boundary `~` and soft-clip `s` characters are converted to gaps.

## Colorized pairwise output

Use:

```bash
./bin/bam2msa ref.fa sample.bam chr1:1000-1200 --colorize-snp-indel 1
```

Colors:

- SNP / mismatch: red background
- deletion: blue background (query gap and reference base)
- insertion: magenta background (query insertion base)

`--colorize-snp-indel 1` forces ANSI colors even when output is piped or
selected with `cut -f`, for example:

```bash
./bin/bam2msa ref.fa sample.bam chr1:1000-1200 \
  --colorize-snp-indel 1 | cut -f1-3
```

`--colorize-snp-indel 0` disables all colors. `--msa` FASTA output never
contains color codes. Redirecting colorized output to a file preserves ANSI
escapes; use `0` when plain text is required.

## Character controls

| Flag | Default | Meaning |
|---|---|---|
| `--gap-char` | `-` | Internal deletion and insertion padding |
| `--boundary-char` | `~` | Reference positions outside the read alignment |
| `--softclip-char` | `s` | Terminal soft-clipped bases |

These must be single non-DNA characters. In `--msa` mode, boundary and
soft-clip characters are normalized to `--gap-char`.

## Main options

| Option | Description |
|---|---|
| `--msa` | Emit aligned FASTA MSA instead of pairwise TSV |
| `--output-format 1\|2` | Pairwise output layout |
| `--primary-only 0\|1` | Include all alignments or primary alignments only |
| `--span-whole-region-read-only 0\|1` | Require reads to fully span the region |
| `--colorize-snp-indel 0\|1` | Color pairwise output; 1 forces ANSI (SNP red, deletion blue, insertion magenta) |
| `--gap-char CHAR` | Gap character |
| `--boundary-char CHAR` | Outside-read character |
| `--softclip-char CHAR` | Soft-clip character |
| `--vcf PATH` | Write per-read variant records to a VCF file |
| `--annotation PATH` | GFF3, GTF, or GenBank annotation input; requires `--annotation-out` |
| `--annotation-out PATH` | Write per-read variant annotation TSV; requires `--annotation` |
| `--annotation-format auto\|gff3\|gtf\|genbank` | Annotation input format (default `auto`) |
| `--genetic-code N` | Override NCBI genetic code table; `0` uses annotation or table 1 |
| `--measure-run-time 0\|1` | Write timing to stderr |
| `--help` | Show CLI help |
| `--version` | Show version |

`--span-whole-region-read-only 1` keeps only reads whose reference alignment
spans the entire requested region. Soft clips are not counted as reference
span; deletions and `N` skips are counted.

## Build and test

```bash
make build          # build bin/bam2msa
make spec           # Crystal unit specs
make test           # specs + demo/regression + 62-case positive + MSA/color/VCF/annotation tests
make positive       # all 292 positive cases
make msa-test       # global MSA CLI tests
make color-test     # color/pipe/cut tests
make vcf-test       # per-read VCF tests against synthetic expected VCFs
make annotation-test # GFF3/GTF/GenBank annotation integration tests
make gofasta-cache-test # cache helper unit tests
make vcf-gofasta-test # gofasta VCF cross-check using cache; calls gofasta on cache miss
make annotation-gofasta-test # gofasta amino-acid cross-check using cache
make gofasta-parity-test # gofasta toPairAlign parity using cache
make refresh-gofasta-cache # rerun all live gofasta checks and rewrite test/cache/gofasta
make release-check  # specs + MSA/color/VCF/annotation tests + 292 positive cases + timing
make bench          # single-read benchmarks
make core-bench     # same-SAM core throughput benchmark
```

`make release-check` must pass before a release tag is created.

Live gofasta parity results are cached in `test/cache/gofasta/`, keyed by the
gofasta subcommand/arguments and SHA-256 hashes of the reference, SAM/BAM, and
annotation inputs. Cache hits do not invoke gofasta, so the committed cache
works offline. A cache miss (new or changed input data) requires `gofasta` via
`PATH` or `GOFASTA=/path/to/gofasta`; to force regeneration use:

```bash
GOFASTA=/path/to/gofasta make refresh-gofasta-cache
```

The gofasta version is recorded in each cache entry metadata; refresh the cache
after upgrading gofasta. `make core-bench` always runs gofasta live.

## Positive dataset

The current positive suite contains **292 cases**; `make test` runs the
62-case small subset.

| Source | Cases (small) | Notes |
|---|---:|---|
| gofasta v1.2.3 | 60 (6) | 20 regions across three datasets |
| real BWA demo BAM | 20 (3) | Full and local SARS-CoV-2 regions |
| SAMv1 canonical | 2 (2) | Primary-only and all-alignments |
| CRISPResso2 BAM | 5 (3) | Full chr9/chr11, HEK3/FANCF, and a 40 bp region |
| synthetic | 205 (48) | CIGAR grid, visible characters, indels, long reads |
| **Total** | **292 (62)** | |

Expected pairwise MSAs are generated independently:
gofasta/CRISPResso2 through gofasta v1.2.3, SAMv1 through its specification
example, and synthetic cases through the fixture generator.

See [test/positive/README.md](test/positive/README.md) for provenance and
exclusions.

## Performance

On the same-SAM core workload (10 kb reference, 2 kb region), bam2msa is about
**18x faster** than gofasta for 1k–20k reads. On the 500-read CRISPResso2 BAM it
is about **19–37x faster** because it projects only the requested region instead
of building/trimming a full-reference alignment.

Benchmarks are workload-dependent. Run `make core-bench` for the current
environment.

## Scope and limitations

- Pairwise mode is the default and remains the stable output format.
- `--msa` uses a reference-anchored deterministic model. It does not perform
  sequence-aware alignment of insertion sequences.
- No consensus row in MSA output.
- No allele-frequency table.
- Annotation does not implement splice-site, UTR, intron, upstream/downstream,
  or VEP-style consequences; it does not select a canonical transcript or
  emit genotype/cohort VCF sample columns or annotation tracks in pairwise/MSA
  views. Conflicting edits within one read are reported as `complex`.
- No global MSA across multiple regions; each region is independent.
- No WASM/Web UI or Rust rewrite.
- No native Windows release yet.
- No parallel read conversion.

See [docs/releasing.md](docs/releasing.md) for the CI/release process.

## Release workflow

GitHub Actions builds and tests four targets:

- Linux x86_64
- Linux aarch64
- macOS x86_64
- macOS arm64

Every target runs the full 292-case positive suite, Crystal specs, and
MSA/VCF/annotation tests. On a `v*` tag, a draft GitHub Release is created with archives and
`SHA256SUMS`. The release is published manually after inspection.

## Attribution

- gofasta: `public/gofasta/LICENSE.gofasta`
- SAMv1 specification example:
  <https://samtools.github.io/hts-specs/SAMv1.pdf>
- CRISPResso2 smallGenome BAM/reference: see
  `test/positive/public/crispresso2/PROVENANCE.md`
- Synthetic fixtures: generated by this repository

See [CHANGELOG.md](CHANGELOG.md) for release history.
