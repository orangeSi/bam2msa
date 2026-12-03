# True MSA From Pairwise Rows — Design

**Date:** 2026-12-03  
**Branch:** `feature/true-msa`  
**Status:** Approved design

## Goal

Add a deterministic global multiple-sequence alignment (MSA) mode to bam2msa.
It consumes the existing pairwise read-vs-reference alignment logic and emits
standard aligned FASTA where every row has the same length.

The first version supports:

- point mutations
- internal deletions
- reference-anchored insertions
- one MSA block per requested region
- reference as the first FASTA row

## Non-goals

The first version does not implement:

- sequence-aware alignment of insertion sequences
- MAFFT, POA, or another external MSA engine
- consensus rows
- allele-frequency tables
- concatenation of multiple regions into one MSA
- global normalization across references
- parallel execution

## Semantics

### Reference-anchored alignment

The reference defines the column skeleton. Each accepted read is projected onto
that skeleton using its existing pairwise alignment.

- A reference base position always occupies a reference column.
- A query base aligned to that reference position is emitted in the same column.
- A query deletion is emitted as `gap-char`.
- A query position outside the read alignment is emitted as `gap-char`.
- A soft clip is emitted as `gap-char`.
- An insertion is emitted in a global insertion slot associated with the
  reference boundary at which it occurs.

### Insertion slots

There are `region.length + 1` insertion slots:

- `slot 0`: before the first reference base in the region
- `slot k`: after the k-th reference base in the region
- `slot L`: after the last reference base, where `L = region.length`

For every insertion slot:

```text
slot_width[k] = max(insertion_length[k, read]) over all accepted reads
```

A read's insertion is placed at the left edge of the slot and padded on the
right with `gap-char`. A read with no insertion at that slot receives
`slot_width[k]` gap characters.

If a read contains multiple insertion runs mapped to the same slot, their
insertion characters are concatenated in read order before padding.

### Reference row

The reference row contains reference bases in reference order. It contains
`gap-char` in every insertion slot whose width is greater than zero. It never
contains boundary or soft-clip characters.

### Accepted reads

The global MSA uses exactly the reads accepted by the existing pairwise
filters:

- `--primary-only`
- `--span-whole-region-read-only`
- read/reference overlap checks
- `SEQ=*` and invalid read handling

No additional filtering is introduced in MSA mode.

### Read order

Reads appear in the same order as the input BAM/SAM stream. The implementation
must not reorder rows based on map position, read name, or strand.

## CLI

Add a boolean flag:

```text
--msa
```

Example:

```bash
bam2msa ref.fa sample.bam chr1:1000-1039 --msa
```

Behavior:

- When `--msa` is absent, existing pairwise output is unchanged.
- When `--msa` is present, pairwise output is suppressed and aligned FASTA is
  emitted.
- `--output-format` is ignored in MSA mode.
- `--colorize-snp-indel` is ignored in MSA mode.
- `--measure-run-time` continues to write timing information to stderr.
- Existing character options remain valid:
  - `--gap-char`: used for all alignment gaps and uncovered positions
  - `--boundary-char`: converted to `gap-char` in MSA output
  - `--softclip-char`: converted to `gap-char` in MSA output

The default `--gap-char -` produces standard aligned FASTA.

### Multiple regions

When multiple regions are requested, each region produces an independent
aligned FASTA block in command-line region order. There is no concatenation.

### Headers

The reference row header is:

```text
>ref_<region>
```

Example:

```text
>ref_chr1:1000-1039
```

Read headers use the query ID:

```text
>query_id
```

Duplicate query IDs are allowed if they occur in the input; no silent renaming
is performed.

### Empty regions

If a region has no accepted reads, the output contains only its reference row.

### FASTA wrapping

Aligned sequences are wrapped at 80 characters per line. The final line may be
shorter. All sequences for a region must have equal unwrapped length.

## Algorithm

For each requested region:

1. Read accepted reads from `samtools view`.
2. For each read, reuse the existing pairwise conversion to obtain:
   - `query_id`
   - `ref_msa`
   - `query_msa`
3. Convert `ref_msa` and `query_msa` into an internal row model:
   - Walk both strings together.
   - A non-gap character in `ref_msa` consumes one reference base.
   - A gap character in `ref_msa` marks one insertion column at the current
     reference boundary.
   - The corresponding `query_msa` character is appended to that slot's
     insertion string only when it is a base character. Boundary, soft-clip,
     and gap characters do not contribute to insertion-slot width.
4. Record non-empty insertion strings by slot index.
5. After all reads for the region are buffered:
   - Compute each slot width as the maximum insertion length.
   - Build the reference row with gaps in non-empty insertion slots.
   - Build each read row by interleaving reference columns and padded
     insertion slots.
6. Write the FASTA block.

The pairwise conversion remains the single source of truth for read projection,
CIGAR handling, strand handling, and metadata.

## Architecture

Add a pure Crystal module separate from CLI I/O:

```text
src/global_msa.cr
```

Suggested responsibilities:

- `GlobalMsa::SlotMap`: insertion slot storage and width calculation
- `GlobalMsa::Row`: one query row plus its per-slot insertions
- `GlobalMsa::Builder`:
  - `add(msa : MSA)`
  - `empty?`
  - `to_fasta(io : IO, gap_char : Char, region : String)`
- `GlobalMsa::Writer`: FASTA wrapping and header emission

The CLI layer:

- parses `--msa`
- constructs a `GlobalMsa::Builder` per region
- adds each accepted `MSA` result
- calls the builder after the region input is exhausted
- never prints the pairwise header in MSA mode

The module must not depend on Admiral or `samtools`. It accepts plain strings and
integers so it can be unit-tested without filesystem or process setup.

## Error handling

Fail with a clear `error: ...` message when:

- `ref_msa` and `query_msa` lengths differ
- a reference base is not found at the expected position
- an insertion slot cannot be mapped deterministically
- a row cannot be made equal in length to the reference row

No partial FASTA block should be written for a region whose construction fails.
Pairwise mode must retain its current error behavior.

## Memory and performance

The first version buffers accepted rows for one region in memory. Memory usage
is proportional to:

```text
accepted_reads × region_length
```

This is acceptable for the current positive dataset and target region sizes.
A future version may spool pairwise rows to temporary files or construct slot
widths in a first pass. Sequence-aware insertion alignment is out of scope.

## Testing

### Unit tests

Add `src/spec/global_msa_spec.cr` covering:

- reference-only MSA
- no insertions
- point mutation
- internal deletion
- single-base insertion
- insertion at slot 0 and slot L
- two reads with different insertion lengths at one slot
- two reads with different insertion sequences at one slot
- multiple insertion sites
- boundary and soft-clip characters converted to gaps
- inserted sequence shorter than slot width gets right padding
- all output rows equal length
- reference row contains only reference bases and gap characters
- deterministic output for the same input order

### CLI integration tests

Add positive fixtures for:

- a synthetic insertion case
- a synthetic deletion + point mutation case
- CRISPResso2 40 bp region
- two regions in one invocation

Each test compares the complete aligned FASTA output byte-for-byte.

Add a `make msa-test` target. It must not replace the existing pairwise
`make positive` target.

### Regression

- Existing pairwise output and `make positive` must remain unchanged.
- Existing `make test` must continue to pass.
- `make msa-test` must be added to `make release-check` before tagging any
  release that includes global MSA mode.

## Acceptance criteria

The feature is complete when:

1. `bam2msa ref.fa sample.bam region --msa` emits aligned FASTA.
2. The first row is always the reference row.
3. Every sequence in a region has the same unwrapped length.
4. Point mutations, internal deletions, and insertions are represented.
5. Insertions at the same reference boundary share one slot.
6. Insertion slots use maximum length and right-padding with gaps.
7. Boundary and soft-clip characters never appear in MSA output.
8. Multiple regions produce independent FASTA blocks.
9. Existing pairwise tests and positive accuracy tests pass.
10. New global MSA unit and CLI tests pass.
