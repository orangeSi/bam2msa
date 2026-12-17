# Variant Annotation and Amino-Acid Analysis — Design

**Date:** 2026-12-17
**Branch:** `master`
**Status:** Approved design

## Goal

Add an optional annotation analysis path to `bam2msa` that annotates per-read
SNP/insertion/deletion events against coding annotations and reports combined
per-read CDS protein changes.

The feature supports:

- GFF3, GTF, and GenBank annotation input
- all overlapping CDS/transcript annotations
- per-variant detail rows and per-read/CDS protein-change summary rows
- noncoding and intergenic variants retained in the output
- NCBI genetic-code translation with standard table 1 default
- an independent TSV output that does not change existing pairwise TSV, MSA, or
  VCF output

## Non-goals

The first version does not implement:

- splice-site, UTR, intron, upstream/downstream, or VEP-style consequences
- transcript selection or canonical-transcript heuristics
- genotype calls, cohort VCFs, or sample columns in VCF
- annotation tracks or codon display inside pairwise/MSA views
- external annotation libraries or automatic database downloads
- whole-genome variant discovery outside the requested region
- stop-gain extension notation beyond the simple cases defined below

## CLI

Add:

```text
--annotation PATH
--annotation-out PATH
--annotation-format auto|gff3|gtf|genbank
--genetic-code N
```

Defaults:

- `--annotation-format` defaults to `auto`
- `--genetic-code` defaults to `0` (use annotation `transl_table`, else table 1)
- existing stdout, `--msa`, and `--vcf` behavior remain unchanged

Validation:

- `--annotation` and `--annotation-out` must be provided together.
- `--annotation-out -` is rejected.
- `--annotation-out` must not overwrite the BAM/CRAM, reference FASTA,
  annotation input, or `--vcf` path.
- `--annotation` output is plain TSV even when stdout colorization is enabled.
- Annotation works with the default pairwise mode, `--msa`, and `--vcf`.
- Annotation is extracted once per accepted read and shared with `--vcf` and the
  annotation writer when both are enabled.
- Output is written through a temporary file and renamed on success; failures
  remove the temporary file.
- Region validation happens before any annotation output is written.

## Annotation formats

The parser accepts:

- **GFF3:** `##gff-version 3`, `CDS`, `gene`, `mRNA`/`transcript` features,
  `ID`/`Parent` attributes, `phase`, and `transl_table` when present.
- **GTF:** tab-separated 9-column GTF with `CDS`, `gene`, and `transcript`
  features and `gene_id`, `transcript_id`, `gene_name` attributes.
- **GenBank:** `LOCUS`, `FEATURES`, `CDS` locations (`join`, `complement`, `<`,
  `>`), and `/gene`, `/locus_tag`, `/gene_id`, `/transcript_id`,
  `/protein_id`, `/codon_start`, `/transl_table` qualifiers.

Format detection uses the explicit `--annotation-format` value when supplied,
otherwise filename extension and content markers. Ambiguous GFF/GTF input
requires an explicit format and fails with a clear error.

The unified model stores:

```text
AnnotationModel:
  references: Hash(contig, reference sequence)
  cds_models: Array(CdsModel)
  noncoding_regions: Array(FeatureRegion)

CdsModel:
  contig, strand
  gene_id, gene_name, transcript_id, cds_id
  segments: Array(Segment)  # genomic start/end, transcription order
  phase / codon_start
  transl_table
  reference_cds, reference_protein
```

Rules:

- Features on contigs not requested by the current run are ignored.
- Features on requested contigs with coordinates outside the reference length
  fail with a clear error.
- A CDS with multiple segments is ordered in transcription direction: ascending
  genomic order for `+`, descending for `-`.
- Negative-strand CDS sequences are reverse-complemented for translation.
- `phase` and GenBank `codon_start` determine the first translated codon.
- Multiple gene/transcript/CDS annotations overlapping one variant are all
  retained.
- Malformed annotation records report the source file and line/feature where
  available.

## Genetic code

Translation is table-driven:

- CLI `--genetic-code N` overrides annotation metadata.
- Otherwise use per-CDS `transl_table`.
- Otherwise use NCBI table 1.

Supported tables are 1, 2, 3, 4, 5, 11, 12, 13, 21, and 23. Unsupported table
IDs fail with a clear error. Ambiguous codons translate to `X`; a change whose
effect cannot be determined is reported as `unknown`.

## Variant projection semantics

The annotation pipeline uses the same region-scoped variants as `Vcf.extract`:

- Only variants overlapping the requested region participate.
- A read's coding sequence is reconstructed by applying all of that read's
  non-overlapping variants to the reference CDS.
- Multiple SNPs in the same codon are translated as one combined haplotype;
  they are not independently classified as separate amino-acid changes.
- Reverse-strand edits are normalized before CDS projection.
- Insertion/deletion anchor conventions follow the existing VCF output,
  including right-anchored start-boundary events and left-anchored internal
  events.
- A deletion/insertion whose length change is not a multiple of 3 is a
  `frameshift`; downstream amino acids after a frameshift are not reported as
  independent changes, matching the useful part of gofasta behavior.
- In-frame indels are reported as `inframe_insertion` or `inframe_deletion`.
- Start-codon loss, premature stop, and stop-codon loss are reported as
  `start_lost`, `nonsense`, and `stop_lost` respectively.
- Conflicting or overlapping edits within one read are reported as `complex`
  rather than silently producing an incorrect translation.

Consequence values are:

```text
synonymous
missense
nonsense
start_lost
stop_lost
inframe_insertion
inframe_deletion
frameshift
noncoding
intergenic
complex
unknown
```

## Annotation output

The output is a TSV with a deterministic header and two row types:

- `record_type=variant`: one read variant × one overlapping annotation
- `record_type=read_cds`: one read × one CDS, containing the combined final
  protein change(s)

Columns:

```text
record_type
read_id
region
chrom
pos
ref
alt
event
read_strand
mapq
cigar
gene_id
gene_name
transcript_id
cds_id
strand
cds_position
codon_position
codon_ref
codon_alt
aa_ref
aa_alt
aa_change
consequence
```

Semantics:

- `cds_position` is the 1-based nucleotide position in the concatenated CDS,
  including bases skipped by an initial phase/codon_start.
- `codon_position` is the 1-based translated codon/amino-acid position after
  phase handling.
- For complex indels where a single `codon_ref`/`codon_alt` does not apply,
  those fields are empty and `consequence`/`aa_change` carry the classification.
- `aa_change` uses compact notation:
  - substitution: `D614G`
  - synonymous substitution: `D614=`
  - stop gain through a substitution: `Q614*`; stop loss: `*614Q`
  - in-frame deletion/insertion: `10_11del`, `10_11insAA`
  - frameshift: `10fs`
  - multiple changes in one `read_cds` row: semicolon-separated
- For a `variant` row, codon fields and AA fields describe the combined
  read-haplotype context at that variant.
- For a `read_cds` row, `pos`, `ref`, `alt`, `event`, and codon fields are
  empty; `aa_change` and `consequence` summarize the final CDS effect.
- A variant overlapping CDS is emitted once per overlapping CDS.
- A variant overlapping no CDS but overlapping a gene/transcript is emitted as
  `noncoding`; a variant overlapping no feature is `intergenic`.
- Multiple overlapping genes/transcripts for a noncoding variant are each
  emitted.
- A `read_cds` summary is emitted only for reads with at least one variant
  overlapping that CDS.

### Row order

Rows are ordered deterministically:

1. requested region order
2. BAM/SAM read order
3. for each read: variant rows in CIGAR/variant order, with overlapping
   annotations sorted by annotation start, transcript ID, and CDS ID
4. then `read_cds` summary rows in the same annotation order

No global coordinate sorting is performed.

### Examples

For a missense SNP in a CDS:

```text
variant  r1  chr1:1-200  chr1  614  A  G  SNP  +  60  100M  gene1  ...
read_cds r1  chr1:1-200  chr1                       gene1  ...  D614G  missense
```

For a noncoding SNP:

```text
variant  r1  chr1:1-200  chr1  900  C  T  SNP  +  60  100M  gene1  ...
```

with empty CDS/codon/AA fields and `consequence=noncoding`, or no gene fields
and `consequence=intergenic`.

## Architecture

New modules:

- `src/genetic_code.cr`
  - codon tables and `translate`
  - table selection and unsupported-table errors
- `src/annotation.cr`
  - GFF3/GTF/GenBank parsers
  - normalized feature/CDS model
  - feature interval lookup
- `src/variant_annotation.cr`
  - genomic edit normalization from `Vcf::Variant`
  - CDS haplotype reconstruction
  - codon/protein consequence calculation
  - annotation TSV writer with temp-file/rename lifecycle

CLI changes in `src/bam2msa_cli.cr`:

- new flags and preflight validation
- annotation loading after reference loading and before BAM conversion
- shared `Vcf.extract` results passed to VCF and annotation writers
- annotation writer lifecycle alongside the existing VCF writer

The annotation modules must not depend on Admiral or `samtools` where plain
inputs are sufficient, so parsers and consequence logic can be unit-tested.

## Testing

Add unit tests for:

- genetic-code translation and table selection
- GFF3, GTF, and GenBank parsing
- negative-strand CDS, split CDS, phase/codon_start
- multi-SNP codon haplotype translation
- missense, synonymous, nonsense, start-lost, stop-lost
- frameshift and in-frame insertions/deletions
- overlapping transcripts/CDS and noncoding/intergenic variants
- error handling and atomic output cleanup

Add integration tests with small synthetic reference/BAM/annotation fixtures for:

- all three annotation formats
- default pairwise mode, `--msa`, and `--vcf` combinations
- stdout unchanged by annotation
- no ANSI leakage into annotation TSV
- multiple regions and overlapping annotations
- invalid flags/paths and overwrite protection

Add an optional gofasta cross-check when `gofasta` is installed:

- compare supported read × CDS amino-acid changes between
  `gofasta sam variants` and `bam2msa --annotation`
- keep known gofasta boundary-indel differences as explicit exceptions

Existing `make test`, `make positive`, and `make release-check` must continue to
pass. Add an annotation test target to the release check.

## Compatibility and versioning

- Existing pairwise TSV columns and values do not change.
- Existing `--msa` FASTA and `--vcf` output do not change.
- Annotation output is opt-in through `--annotation` plus `--annotation-out`.
- Implementation should bump the version to `0.9.0` and update README and
  CHANGELOG.
