# bam2msa

**Current version: v0.10.0 (2026-12-18)**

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

## What changed in v0.10.0

- Added the interactive Crystal TUI (`bin/bam2msa-tui`) and direct
  `bam2msa --tui` mode, plus the Python `curses` fallback (`scripts/bam2msa_tui.py`).
- Added `--highlight-ref` and `--highlight-ref-seq` reference highlighting for
  pairwise/TUI ref rows, including yellow ref highlighting and TUI color legend.
- Added persistent TUI color/filter help, expanded `?` help, and visible
  search/MAPQ input prompts.

### Earlier changes in v0.9.0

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
- Pairwise TSV output in format 1 or format 2, with optional colored SNP/indel
  display and reference-coordinate/reference-sequence highlighting.
- Deterministic reference-anchored global MSA output.
- Optional per-read SNP/indel VCF output.
- Optional per-read variant annotation from GFF3, GTF, and GenBank coding
  annotations, with genetic-code translation and combined per-read CDS
  protein-change summaries.
- Point mutations, internal deletions, insertions, terminal insertions, and
  multiple insertion sites.
- Full CIGAR operation handling: `M`, `=`, `X`, `I`, `D`, `N`, `S`, `H`, `P`.
- Read filtering by primary/secondary/supplementary status and full-region
  coverage, with configurable gap, boundary, and soft-clip characters.
- Multiple regions per invocation; each region gets independent output.
- BAM, CRAM, and SAM-on-STDIN input, including BAM/CRAM index discovery.
- Pairwise alignment metadata and paired-end labels, including read strand,
  read number, FLAG, position, MAPQ, CIGAR, reference alignment coordinates,
  soft-clip lengths, read alignment coordinates, and read length.
- Optional run-time diagnostics written to stderr.
- Independent terminal TUI viewer (`bin/bam2msa-tui`, plus `bam2msa --tui`) for
  interactive alignment browsing over SSH/bash, with optional annotation details.
- Positive dataset covering gofasta, real BWA, SAMv1, CRISPResso2, and
  synthetic CIGAR cases.

## Read selection and CIGAR handling

The accepted reads and their metadata are:

- Only reads whose reference name equals the requested region reference are
  processed.
- Unmapped reads are always skipped (`FLAG & 4`).
- `--primary-only 1` (the default) skips secondary (`FLAG & 256`) and
  supplementary (`FLAG & 2048`) records. `--primary-only 0` includes secondary
  and supplementary records as well, but still skips unmapped reads.
- Reads with `SEQ=*` are skipped.
- Reads whose reference alignment does not overlap the requested region are
  skipped.
- `--span-whole-region-read-only 1` additionally keeps only reads whose
  reference alignment starts at or before the region start and ends at or after
  the region end.
- Reads with CIGAR reference span zero are skipped.

The following CIGAR operations are supported:

| Operation | Alignment behavior |
|---|---|
| `M`, `=`, `X` | Consume query and reference; mismatches are shown as `X` in the consensus string |
| `I` | Consume query only; shown as an insertion relative to reference |
| `D` | Consume reference only; shown as a query gap/deletion |
| `N` | Consume reference only; shown as a reference skip/deletion in alignments and omitted from VCF variant output |
| `S` | Terminal soft clip; shown with `--softclip-char` where it overlaps the region |
| `H` | Terminal hard clip; not shown in the alignment, but included in read-length and read-coordinate metadata |
| `P` | Padding; consumes neither query nor reference and is ignored |

`r1_or_r2` metadata is `se` (single-end), `read1`, or `read2`, based on the
BAM FLAG bits. `read_strand` is `+` or `-`.

Format 1 and format 2 emit rows in input BAM/SAM stream order; `--msa` emits
reads in the same input order, with the reference row first.

## Requirements

- Crystal **1.22.3** (tested release toolchain)
- `samtools` available in `PATH`
- An indexed BAM/CRAM for file input
- `make` and Python 3 for the test suite
- `gofasta` is optional; parity outputs are cached under `test/cache/gofasta/`,
  so it is only needed on a cache miss or explicit cache refresh
- Optional terminal TUI: Python 3 with the standard-library `curses` module
  (no third-party Python packages)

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
- CRAM input uses the provided reference FASTA (`samtools view -T` internally).
- `samtools` must be available in `PATH` for BAM/CRAM input and reference
  header validation.
- Region references must be present in the FASTA, and BAM/CRAM reference
  lengths must match the FASTA.

## Output

### Default format 1

```text
#query_msa	ref_msa	consensus_msa	ref_cut_region	query_id	r1_or_r2	read_strand	FLAG_in_Bam	POS_in_Bam	MAPQ	CIGAR	ref_align_start	ref_align_end	softclip_left	softclip_right	read_align_start	read_align_end	read_length
```

Format 1 has 18 columns:

| # | Column | Meaning |
|---:|---|---|
| 1 | `query_msa` | Query sequence projected onto the requested region |
| 2 | `ref_msa` | Reference sequence projected onto the requested region |
| 3 | `consensus_msa` | Per-position comparison: `=` match, `X` mismatch, `I` insertion, `D` deletion; boundary/soft-clip characters are preserved |
| 4 | `ref_cut_region` | Reference name and region, as `chr:start-end` |
| 5 | `query_id` | BAM/SAM query name |
| 6 | `r1_or_r2` | `se`, `read1`, or `read2` |
| 7 | `read_strand` | Read strand, `+` or `-` |
| 8 | `FLAG_in_Bam` | Original SAM FLAG |
| 9 | `POS_in_Bam` | 1-based leftmost alignment position from the SAM record |
| 10 | `MAPQ` | Mapping quality |
| 11 | `CIGAR` | Original CIGAR string |
| 12 | `ref_align_start` | 1-based reference start of the aligned read |
| 13 | `ref_align_end` | 1-based inclusive reference end of the aligned read |
| 14 | `softclip_left` | Leading CIGAR soft-clip length |
| 15 | `softclip_right` | Trailing CIGAR soft-clip length |
| 16 | `read_align_start` | 1-based start of the aligned portion in the read's original orientation, including hard/soft clip offsets |
| 17 | `read_align_end` | 1-based inclusive end of the aligned portion in the read's original orientation, including hard/soft clip offsets |
| 18 | `read_length` | Original query length, including hard and soft clip lengths |

Additional details for the trailing metadata columns are:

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

Format 2 emits a `ref` row followed by `query` rows. It has 17 columns:

```text
#seq_type	id	alignment	consensus	r1_or_r2	read_strand	FLAG_in_Bam	POS_in_Bam	MAPQ	CIGAR	ref_align_start	ref_align_end	softclip_left	softclip_right	read_align_start	read_align_end	read_length
```

- The first column is `seq_type` (`ref` or `query`).
- The `ref` row contains `id=ref:region`, the reference sequence for the region,
  and empty metadata/consensus fields.
- `query` rows contain `id=query_id`, the query alignment in `alignment`, the
  comparison string in `consensus`, and the same metadata columns as format 1.
- With colorization enabled, `ref` row fields are green and query alignments
  use the same red/blue/magenta SNP/deletion/insertion colors as format 1.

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
- `--vcf` cannot overwrite the BAM/CRAM or reference FASTA; when annotation is
  enabled it also cannot overwrite the annotation input or `--annotation-out`
  path
- `--vcf` can be combined with `--colorize-snp-indel`; VCF itself stays plain
- `--vcf` writes through a temporary file and renames on success; failures clean
  up the temporary file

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
- `--annotation-out -` is rejected and `--annotation -` is rejected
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
- An empty region still emits its reference-only FASTA record.
- Duplicate query names are preserved; reads are not renamed.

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

## Run-time diagnostics

Use `--measure-run-time 1` to write timing information to stderr without
changing stdout:

```bash
./bin/bam2msa reference.fa sample.bam chr1:1000-1200 --measure-run-time 1 > /dev/null
```

The two diagnostics are:

```text
## read_fasta cost <seconds>
## convert_bam2msa cost <seconds>
```

`read_fasta` covers reference loading and input validation; `convert_bam2msa`
covers BAM conversion and output writing. `0` disables timing output.

## Reference highlighting

Highlight reference coordinates or exact reference-sequence occurrences in
pairwise format 1/2 and `--tui` views:

```bash
# Highlight reference coordinates (1-based absolute coordinates)
./bin/bam2msa reference.fa sample.bam chr1:1000-1200 \
  --highlight-ref chr1:1000-1050

# Highlight an exact sequence match inside the displayed region
./bin/bam2msa reference.fa sample.bam chr1:1000-1200 \
  --highlight-ref-seq ACGTACGT

# Both options take the union of hits
./bin/bam2msa reference.fa sample.bam chr1:1000-1200 \
  --highlight-ref chr1:1000-1050 --highlight-ref-seq ACGTACGT

# Combine with variant coloring (yellow ref highlight overrides ref red/blue)
./bin/bam2msa reference.fa sample.bam chr1:1000-1200 \
  --colorize-snp-indel 1 --highlight-ref chr1:1000-1050

# Same highlighting in the interactive TUI
./bin/bam2msa --tui reference.fa sample.bam chr1:1000-1200 \
  --highlight-ref chr1:1000-1050
```

Semantics:

- `--highlight-ref` accepts comma-separated 1-based inclusive regions using
  the same syntax as the output region. Intervals are intersected with the
  current output region; different chromosomes or out-of-region intervals are
  ignored. Intervals on already-loaded references are validated against the
  reference length.
- `--highlight-ref-seq` is case-insensitive and accepts only `A/C/G/T/N`.
  `N` matches only `N`. Searching is limited to the current output region:
  matches must fit completely inside the region (cross-boundary matches are
  ignored), and all overlapping occurrences are included.
- Both options can be combined; merged hits form the final mask.
- Hit bases on the reference row use a yellow background (`\x1b[43m`).
  Query rows never receive reference highlighting.
- With `--colorize-snp-indel 0`, only yellow ref highlighting is emitted;
  query/ref mismatch/deletion/insertion colors remain off.
- With `--colorize-snp-indel 1`, query rows retain their variant colors and
  ref-row highlights override mismatch/deletion colors on hit columns.
- Highlight flags automatically enable ANSI output for pairwise mode, even
  through pipes. `--msa` FASTA stays plain; invalid highlight flags still
  fail validation.
- Format 2 ref rows color hit bases yellow, non-hit bases green when
  colorization is enabled (plain when colorization is off); its existing
  legend gains `Yellow->ref-highlight` when highlighting is active.
- No new TSV columns are added.

## Terminal TUI viewer

### Direct `bam2msa --tui` mode

The main `bam2msa` binary can open the Crystal TUI directly after reading a
BAM/CRAM region, without printing pairwise/MSA output first:

```bash
./bin/bam2msa --tui reference.fa sample.bam chr1:1000-1200

# Annotation in TUI mode: --annotation-out is optional
./bin/bam2msa --tui reference.fa sample.bam chr1:1000-1200 \
  --annotation genes.gff3

# Keep writing annotation/VCF files while viewing
./bin/bam2msa --tui reference.fa sample.bam chr1:1000-1200 \
  --annotation genes.gff3 --annotation-out variants.annotation.tsv \
  --vcf variants.vcf

# MSA-derived data in the TUI
./bin/bam2msa --tui --msa reference.fa sample.bam chr1:1000-1200
```

In `--tui` mode:

- Pairwise TSV / MSA FASTA is not written to stdout; the TUI owns the screen.
- `--output-format` and `--colorize-snp-indel` do not change TUI rendering.
- `--vcf` and `--annotation-out` still write their files.
- `--annotation` can be used without `--annotation-out`; annotations are shown
  in memory.
- stdout must be an interactive terminal.
- `SAM`/`STDIN` input is supported; after reading it, the TUI reopens `/dev/tty`
  for keyboard input when needed.

### Standalone TUI binaries/scripts

There are two implementations of the same terminal viewer:

- **Crystal TUI** (`bin/bam2msa-tui`, source `src/bam2msa_tui.cr`): built with
  `make tui-build`, uses the vendored `threez/tui.cr` v0.5.2 library
  (`src/lib/tui`, MIT). This produces a standalone/static-capable binary with
  no Python runtime dependency.
- **Python TUI** (`scripts/bam2msa_tui.py`): stdlib `curses` fallback,
  included in release archives for environments with Python 3.

Both consume bam2msa format-1 TSV, format-2 TSV, or `--msa` FASTA and can
display an optional annotation TSV. Prefer `bin/bam2msa-tui` when available;
the Python script provides the same core navigation/filter workflow.

```bash
make tui-build

# From a pairwise TSV file
./bin/bam2msa reference.fa sample.bam chr1:1000-1200 > pairs.tsv
./bin/bam2msa-tui pairs.tsv

# Piped directly from bam2msa
./bin/bam2msa reference.fa sample.bam chr1:1000-1200 \
  | ./bin/bam2msa-tui

# With annotation output
./bin/bam2msa reference.fa sample.bam chr1:1000-1200 \
  --annotation genes.gff3 --annotation-out variants.annotation.tsv \
  > /dev/null
./bin/bam2msa-tui pairs.tsv --annotation variants.annotation.tsv

# MSA FASTA input
./bin/bam2msa reference.fa sample.bam chr1:1000-1200 --msa > region.fa
./bin/bam2msa-tui region.fa

# Python fallback uses the same inputs
python3 scripts/bam2msa_tui.py pairs.tsv
```

The TUI displays:

- a coordinate ruler derived from the requested genomic region
- the reference row and all reads, with horizontal scrolling for long regions
- mismatch, insertion, deletion, boundary, and soft-clip coloring
- per-read metadata and optional `read_cds` / `variant` annotation details
- current read index, filters, and alignment column range
- a persistent color legend and compact filter shortcuts (visible at 80 columns)
- optional yellow ref-highlight coloring when `--highlight-ref` or
  `--highlight-ref-seq` is used

### TUI colors

| Display | Meaning |
|---|---|
| `X` red background | mismatch |
| `D` blue background | deletion |
| `I` magenta background | insertion |
| `REF` green foreground | reference row |
| `Ybg` yellow background | reference highlight at the selected coordinate/sequence |
| `~` / `s` / other non-XID | boundary/softclip (yellow foreground) |
| `c` | toggle all colors; when off, highlight is off and legend says `colors off` |

### TUI filters

| Key | Action |
|---|---|
| `/` | filter by read ID substring; `Enter` applies, `Esc` cancels, `Backspace` deletes |
| `m` | filter by minimum MAPQ; empty input resets |
| `v` | show only reads containing SNP/insertion/deletion |
| `s` | cycle strand filter: all / `+` / `-` |
| `r` | reset all filters |
| `?` | open full help with colors, filters, input instructions, and navigation |

The active filter state is shown in the TUI header. The status bar prioritizes
filter shortcuts so they remain visible in an 80-column terminal.

Key bindings:

| Key | Action |
|---|---|
| `q` | Quit |
| `Esc` | Reset/close current filter/help (Python build also quits) |
| `j` / `k` or arrows | Next / previous read |
| `g` / `G` | First / last read |
| `PageUp` / `PageDown` | Page through reads |
| `h` / `l` or left/right | Scroll alignment columns |
| `H` / `L` | Scroll by a larger step |
| `v` | Show only reads containing SNP/insertion/deletion |
| `s` | Cycle strand filter: all / `+` / `-` |
| `/` | Filter by read ID substring |
| `m` | Filter by minimum MAPQ |
| `r` | Reset all filters |
| `i` | Toggle read metadata/details panel |
| `a` | Toggle annotation display |
| `c` | Toggle colors |
| `?` | Show key help |

Notes:

- The Crystal TUI requires `tput`/`stty` (standard Unix terminal utilities)
  and an interactive terminal; stdout must be a TTY.
- Piped stdin is supported; the TUI reads the alignment data first, then
  reopens `/dev/tty` for keyboard input.
- `--no-color` disables colors; `c` toggles them at runtime.
- Format-2 reference rows do not include insertion gap columns; the TUI
  reconstructs the reference alignment from the query consensus and reference
  sequence for display.
- Input with colorized pairwise output is accepted; ANSI escapes are stripped
  before parsing and the TUI applies its own styling.

## Character controls

| Flag | Default | Meaning |
|---|---|---|
| `--gap-char` | `-` | Internal deletion and insertion padding |
| `--boundary-char` | `~` | Reference positions outside the read alignment |
| `--softclip-char` | `s` | Terminal soft-clipped bases |

These must be single ASCII non-whitespace, non-control characters and must not
be `A`, `C`, `G`, `T`, or `N`. In `--msa` mode, boundary and soft-clip
characters are normalized to `--gap-char`.

## Main options

| Option | Description |
|---|---|
| `--msa` | Emit aligned FASTA MSA instead of pairwise TSV |
| `--tui` | Open the interactive Crystal TUI directly instead of printing alignment stdout |
| `--output-format 1\|2` | Pairwise output layout; values other than 1 or 2 fail |
| `--primary-only 0\|1` | Include all alignments or primary alignments only |
| `--span-whole-region-read-only 0\|1` | Require reads to fully span the region |
| `--colorize-snp-indel 0\|1` | Color pairwise output; 1 forces ANSI (SNP red, deletion blue, insertion magenta) |
| `--highlight-ref REGIONS` | Highlight reference-coordinate intervals in pairwise/TUI ref rows, e.g. `chr1:100-200,chr1:150-160` |
| `--highlight-ref-seq SEQ` | Highlight exact A/C/G/T/N reference-sequence matches wholly inside the current region |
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
make tui-build      # build Crystal TUI bin/bam2msa-tui using vendored tui.cr
make spec           # Crystal unit specs
make test           # specs + demo/regression + 62-case positive + MSA/color/VCF/annotation tests
make positive       # all 292 positive cases
make msa-test       # global MSA CLI tests
make color-test     # color/pipe/cut tests
make vcf-test       # per-read VCF tests against synthetic expected VCFs
make annotation-test # GFF3/GTF/GenBank annotation integration tests
make highlight-test # reference coordinate/sequence highlight tests
make tui-test       # build Crystal TUI + Python/Crystal TUI/PTY tests
make gofasta-cache-test # cache helper unit tests
make vcf-gofasta-test # gofasta VCF cross-check using cache; calls gofasta on cache miss
make annotation-gofasta-test # gofasta amino-acid cross-check using cache
make gofasta-parity-test # gofasta toPairAlign parity using cache
make refresh-gofasta-cache # rerun all live gofasta checks and rewrite test/cache/gofasta
make release-check  # specs + MSA/color/VCF/annotation/highlight/TUI tests + 292 positive cases + timing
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
- TUI: `threez/tui.cr` v0.5.2 (MIT), vendored under `src/lib/tui`

See [CHANGELOG.md](CHANGELOG.md) for release history.
