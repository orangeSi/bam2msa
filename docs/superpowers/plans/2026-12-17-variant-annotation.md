# Variant Annotation and Amino-Acid Analysis Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Add opt-in GFF3/GTF/GenBank variant annotation that emits per-variant details and per-read/CDS protein summaries without changing existing pairwise, MSA, or VCF output.

**Architecture:** Add pure Crystal modules for genetic-code translation, annotation parsing/normalization, and variant projection. The CLI loads an annotation model once, shares per-read variants extracted by `Vcf.extract`, and writes an independent TSV through a temp-file writer.

**Tech Stack:** Crystal 1.22.3, existing Admiral CLI, Crystal spec, shell/Python test scripts, `samtools`, optional `gofasta`.

## Global Constraints

- Existing pairwise TSV columns/values, `--msa` output, and `--vcf` output must not change.
- Annotation output is opt-in via `--annotation PATH` plus `--annotation-out PATH`.
- `--annotation-out -` is rejected; outputs use temp file plus rename and clean up on failure.
- Annotation output must never contain ANSI escapes and must not overwrite BAM/CRAM, reference FASTA, annotation input, or VCF output.
- Supported annotation formats: GFF3, GTF, GenBank. Supported genetic-code tables: 1, 2, 3, 4, 5, 11, 12, 13, 21, 23; default precedence is CLI override, CDS `transl_table`, table 1.
- Multiple overlapping CDS/transcript annotations are all emitted; noncoding and intergenic variants remain in the table.
- Existing `make test`, `make positive`, and `make release-check` must pass; add annotation tests to `make test` and `make release-check`.
- Version bump to `0.9.0` is part of the final task.

---

### Task 1: Genetic Code Module

**Files:**
- Create: `src/genetic_code.cr`
- Create: `src/spec/genetic_code_spec.cr`

**Interfaces:**
- Produces:
  - `GeneticCode::SUPPORTED_TABLES : Array(Int32)`
  - `GeneticCode.supported?(table : Int32) : Bool`
  - `GeneticCode.validate!(table : Int32) : Nil`
  - `GeneticCode.translate_codon(table : Int32, codon : String) : Char`
  - `GeneticCode.translate(table : Int32, sequence : String, frame_offset : Int32 = 0) : String`

- [ ] **Step 1: Write the failing spec**

Create `src/spec/genetic_code_spec.cr`:

```crystal
require "spec"
require "../genetic_code"

describe GeneticCode do
  it "translates the standard code" do
    GeneticCode.translate_codon(1, "ATG").should eq('M')
    GeneticCode.translate_codon(1, "TAA").should eq('*')
    GeneticCode.translate_codon(1, "TGA").should eq('*')
    GeneticCode.translate(1, "ATGTTTTAA").should eq("MF*")
  end

  it "supports bacterial and mitochondrial tables" do
    GeneticCode.translate_codon(11, "GTG").should eq('V')
    GeneticCode.translate_codon(2, "TGA").should eq('W')
    GeneticCode.translate_codon(2, "AGA").should eq('*')
  end

  it "honors frame offsets and incomplete codons" do
    GeneticCode.translate(1, "AATGTTTTAA", 1).should eq("MF*")
    GeneticCode.translate(1, "ATGTT").should eq("MF")
  end

  it "returns X for ambiguous codons" do
    GeneticCode.translate_codon(1, "TAN").should eq('X')
    GeneticCode.translate_codon(1, "NNN").should eq('X')
  end

  it "rejects unsupported tables and bad offsets" do
    expect_raises(Exception, /unsupported genetic code/) { GeneticCode.validate!(99) }
    expect_raises(Exception, /frame offset/) { GeneticCode.translate(1, "ATG", 3) }
  end
end
```

- [ ] **Step 2: Run the spec to verify it fails**

Run: `cd src && CRYSTAL_CACHE_DIR=/tmp/bam2msa-crystal-cache crystal spec spec/genetic_code_spec.cr`

Expected: FAIL because `src/genetic_code.cr` does not exist.

- [ ] **Step 3: Implement `src/genetic_code.cr`**

Use a standard table string/map plus explicit overrides for the supported NCBI tables. The implementation must construct codons from `A/C/G/T` order, return `X` for `N`/non-ACGT codons, reject unsupported table IDs, and validate `frame_offset` is `0`, `1`, or `2`.

Required public interface:

```crystal
module GeneticCode
  SUPPORTED_TABLES = [1, 2, 3, 4, 5, 11, 12, 13, 21, 23]

  def self.validate!(table : Int32) : Nil
    raise "error: unsupported genetic code table #{table}" unless supported?(table)
  end

  def self.translate(table : Int32, sequence : String, frame_offset : Int32 = 0) : String
    validate!(table)
    raise "error: genetic-code frame offset must be 0, 1, or 2" unless frame_offset >= 0 && frame_offset <= 2
    upper = sequence.upcase
    out = String::Builder.new
    i = frame_offset
    while i + 3 <= upper.size
      out << translate_codon(table, upper.byte_slice(i, 3))
      i += 3
    end
    out.to_s
  end
end
```

Use the NCBI table data (standard `TTT`..`GGG` order and table-specific codon overrides). Do not silently fall back to table 1 for an unknown table.

- [ ] **Step 4: Run the spec to verify it passes**

Run: `cd src && CRYSTAL_CACHE_DIR=/tmp/bam2msa-crystal-cache crystal spec spec/genetic_code_spec.cr`

Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add src/genetic_code.cr src/spec/genetic_code_spec.cr
git commit -m "feat: add genetic code translation module"
```

---

### Task 2: Annotation Model and GFF3/GTF Parsers

**Files:**
- Create: `src/annotation.cr`
- Create: `src/annotation/gff.cr`
- Create: `src/spec/annotation_gff_spec.cr`

**Interfaces:**
- Produces:
  - `GeneAnnotation::Segment` with `start`, `finish`, `phase`
  - `GeneAnnotation::RegionFeature`
  - `GeneAnnotation::CdsModel` with `contig`, `strand`, IDs, `segments`, `phase`, `transl_table`, `reference_cds`, `reference_protein`
  - `GeneAnnotation::Model`
  - `GeneAnnotation.load(path : String, format : String, refs : Hash(String, String), genetic_code_override : Int32? = nil) : Model`

- [ ] **Step 1: Write failing parser specs**

Create `src/spec/annotation_gff_spec.cr` with `File.tempfile` or a temporary directory using `Dir.tempdir`. Test at minimum:

```crystal
require "spec"
require "file_utils"
require "../annotation"

describe GeneAnnotation do
  it "parses GFF3 genes, multiple CDS segments, and negative strand" do
    dir = File.join(Dir.tempdir, "bam2msa-annotation-gff-#{Process.pid}")
    Dir.mkdir_p(dir)
    path = File.join(dir, "test.gff3")
    File.write(path, <<-GFF)
##gff-version 3
chr1	src	gene	1	12	.	+	.	ID=gene1;Name=geneOne
chr1	src	mRNA	1	12	.	+	.	ID=tx1;Parent=gene1
chr1	src	CDS	1	6	.	+	0	ID=cds1;Parent=tx1
chr1	src	CDS	10	12	.	+	0	ID=cds1;Parent=tx1
    GFF
    model = GeneAnnotation.load(path, "gff3", {"chr1" => "ATGAAACCCGGG"})
    model.cds_models.size.should eq(1)
    cds = model.cds_models[0]
    cds.gene_id.should eq("gene1")
    cds.transcript_id.should eq("tx1")
    cds.cds_id.should eq("cds1")
    cds.reference_cds.should eq("ATGAAAGGG")
    cds.reference_protein.should eq("MKG")
    model.cds_models[0].segments.map(&.start).should eq([1, 10])
  ensure
    FileUtils.rm_rf(dir) if dir
  end

  it "parses GTF transcript grouping and noncoding features" do
    dir = File.join(Dir.tempdir, "bam2msa-annotation-gtf-#{Process.pid}")
    Dir.mkdir_p(dir)
    path = File.join(dir, "test.gtf")
    File.write(path, <<-GTF)
chr1\tsrc\tgene\t1\t12\t.\t+\t.\tgene_id "g1"; gene_name "G1";
chr1\tsrc\ttranscript\t1\t12\t.\t+\t.\tgene_id "g1"; transcript_id "t1";
chr1\tsrc\tCDS\t1\t6\t.\t+\t0\tgene_id "g1"; transcript_id "t1"; gene_name "G1";
chr1\tsrc\tCDS\t10\t12\t.\t+\t0\tgene_id "g1"; transcript_id "t1"; gene_name "G1";
chr1\tsrc\texon\t13\t20\t.\t+\t.\tgene_id "g1"; transcript_id "t1";
    GTF
    model = GeneAnnotation.load(path, "gtf", {"chr1" => "ATGAAACCCGGGAAAAAAA"})
    model.cds_models.size.should eq(1)
    model.cds_models[0].reference_protein.should eq("MKG")
    model.regions.any? { |r| r.gene_id == "g1" && r.transcript_id == "t1" }.should be_true
  ensure
    FileUtils.rm_rf(dir) if dir
  end

  it "sorts negative-strand segments and reverse-complements the CDS" do
    dir = File.join(Dir.tempdir, "bam2msa-annotation-neg-#{Process.pid}")
    Dir.mkdir_p(dir)
    path = File.join(dir, "neg.gff3")
    File.write(path, <<-GFF)
##gff-version 3
chr1	src	mRNA	1	12	.	-	.	ID=tx2;Parent=gene2
chr1	src	CDS	1	6	.	-	0	ID=cds2;Parent=tx2
chr1	src	CDS	10	12	.	-	0	ID=cds2;Parent=tx2
    GFF
    model = GeneAnnotation.load(path, "gff3", {"chr1" => "ATGAAAGGGTTT"})
    cds = model.cds_models[0]
    cds.segments.map(&.start).should eq([10, 1])
    cds.reference_cds.should eq("AAACCCTTT")
    cds.reference_protein.should eq("KPF")
  ensure
    FileUtils.rm_rf(dir) if dir
  end
end
```

- [ ] **Step 2: Run the spec to verify it fails**

Run: `cd src && CRYSTAL_CACHE_DIR=/tmp/bam2msa-crystal-cache crystal spec spec/annotation_gff_spec.cr`

Expected: FAIL because `src/annotation.cr` and parsers do not exist.

- [ ] **Step 3: Implement model and GFF3/GTF parsing**

Create `src/annotation.cr` with:

```crystal
require "./genetic_code"
require "./annotation/gff"

module GeneAnnotation
  record Segment, start : Int32, finish : Int32, phase : Int32

  record RegionFeature,
    contig : String, start : Int32, finish : Int32, strand : Char,
    gene_id : String, gene_name : String, transcript_id : String, feature_type : String

  class CdsModel
    getter contig, strand, gene_id, gene_name, transcript_id, cds_id : String
    getter segments : Array(Segment)
    getter phase : Int32
    getter transl_table : Int32
    getter reference_cds : String
    getter reference_protein : String

    def initialize(@contig, @strand, @gene_id, @gene_name, @transcript_id, @cds_id,
                   @segments, @phase, @transl_table, reference : String)
      # Build reference_cds in transcription order, reverse-complement for '-'.
      # Build reference_protein with GeneticCode.translate(@transl_table, @reference_cds, @phase).
    end
  end

  class Model
    getter cds_models : Array(CdsModel)
    getter regions : Array(RegionFeature)

    def initialize(@cds_models, @regions)
    end

    def cds_overlapping(contig : String, start : Int32, finish : Int32) : Array(CdsModel)
      @cds_models.select do |cds|
        next false unless cds.contig == contig
        cds_min = cds.segments.min_of(&.start)
        cds_max = cds.segments.max_of(&.finish)
        cds_min <= finish && cds_max >= start
      end
    end

    def regions_overlapping(contig : String, start : Int32, finish : Int32) : Array(RegionFeature)
      @regions.select do |feature|
        feature.contig == contig && feature.start <= finish && feature.finish >= start
      end
    end
  end

  def self.load(path : String, format : String, refs : Hash(String, String),
                genetic_code_override : Int32? = nil) : Model
    case format.downcase
    when "gff3" then Gff.parse(path, refs, genetic_code_override, gff3: true)
    when "gtf" then Gff.parse(path, refs, genetic_code_override, gff3: false)
    when "auto" then raise "error: annotation format auto-detection requires Task 3"
    else raise "error: unsupported annotation format #{format}"
    end
  end
end
```

Implement `src/annotation/gff.cr`:

- Parse tab-separated lines, skip comments/directives.
- Parse GFF3 `key=value;...` attributes, including URL decoding `%XX`; GTF `key "value";`.
- Parse `phase` for CDS records; use `0` when missing for GTF/GFF.
- Group CDS by `(contig, strand, transcript_id)`; resolve gene/transcript IDs and names from attributes and parent links; fallback IDs must be deterministic.
- Sort segments in transcription order; validate coordinates and non-overlap.
- Create `RegionFeature` for gene/transcript/mRNA/lnc_RNA/tRNA/rRNA/ncRNA features as present.
- Reject malformed coordinate lines with `error: <path>:<line>: ...`.

- [ ] **Step 4: Run specs**

Run: `cd src && CRYSTAL_CACHE_DIR=/tmp/bam2msa-crystal-cache crystal spec spec/annotation_gff_spec.cr`

Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add src/annotation.cr src/annotation/gff.cr src/spec/annotation_gff_spec.cr
git commit -m "feat: add GFF3 and GTF annotation parser"
```

---

### Task 3: GenBank Parser, Auto-Detection, and Model Validation

**Files:**
- Create: `src/annotation/genbank.cr`
- Create: `src/spec/annotation_genbank_spec.cr`
- Modify: `src/annotation.cr`

**Interfaces:**
- Produces:
  - `GeneAnnotation::Genbank.parse(path : String, refs : Hash(String, String), genetic_code_override : Int32? = nil) : GeneAnnotation::Model`
  - `GeneAnnotation.load` supports `"genbank"` and `"auto"`

- [ ] **Step 1: Write failing GenBank and auto-detect specs**

Test a GenBank CDS with `join`, `complement`, `/gene`, `/locus_tag`, `/transcript_id`, `/codon_start`, `/transl_table`; test auto-detection for GFF3, GTF, and GenBank files; test malformed/out-of-bounds annotation errors.

Use a fixture equivalent to:

```text
LOCUS       TEST                    12 bp    DNA     linear   UNK
FEATURES             Location/Qualifiers
     CDS             join(1..6,10..12)
                     /gene="geneOne"
                     /locus_tag="g1"
                     /transcript_id="tx1"
                     /protein_id="p1"
                     /transl_table=11
ORIGIN
        1 atgaaacccg gg
//
```

Expected model: one CDS, `segments` 1..6 and 10..12, `gene_name == "geneOne"`, `gene_id == "g1"`, `transcript_id == "tx1"`, `cds_id == "p1"`, table 11.

- [ ] **Step 2: Run spec to verify failure**

Run: `cd src && CRYSTAL_CACHE_DIR=/tmp/bam2msa-crystal-cache crystal spec spec/annotation_genbank_spec.cr`

Expected: FAIL because GenBank parser/auto-detection is absent.

- [ ] **Step 3: Implement GenBank parser and auto-detection**

Implement `src/annotation/genbank.cr` handling:

- `LOCUS` record names and lengths (ignore record sequences; use input reference FASTA).
- Multi-line `FEATURES` locations and qualifiers.
- `complement(...)`, `join(...)`, nested combinations, `<`/`>` partial markers, ranges.
- `/gene`, `/locus_tag`, `/gene_id`, `/transcript_id`, `/protein_id`, `/codon_start`, `/transl_table`.
- Multiple CDS features and noncoding gene/mRNA features.
- Clear errors for malformed locations and coordinates outside requested reference contigs.

Update `src/annotation.cr`:

```crystal
when "genbank", "gb", "gbk" then Genbank.parse(path, refs, genetic_code_override)
when "auto"
  format = GeneAnnotation.detect_format(path)
  load(path, format, refs, genetic_code_override)
```

`detect_format` checks content markers before extension:

- `LOCUS` + `FEATURES` => `"genbank"`
- `##gff-version 3` or `ID=`/`Parent=` attributes => `"gff3"`
- `gene_id "` / `transcript_id "` => `"gtf"`
- ambiguous GFF/GTF => raise `error: cannot detect annotation format; pass --annotation-format`

- [ ] **Step 4: Run GenBank spec and all annotation specs**

Run: `cd src && CRYSTAL_CACHE_DIR=/tmp/bam2msa-crystal-cache crystal spec spec/annotation_genbank_spec.cr spec/annotation_gff_spec.cr`

Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add src/annotation.cr src/annotation/genbank.cr src/spec/annotation_genbank_spec.cr
git commit -m "feat: add GenBank parser and annotation format detection"
```

---

### Task 4: Genomic Edit Normalization and Variant-to-CDS Projection

**Files:**
- Modify: `src/vcf.cr`
- Create: `src/variant_annotation.cr`
- Create: `src/spec/variant_annotation_spec.cr`

**Interfaces:**
- Modify `Vcf::Variant` to carry `anchor_side : String` (`"left"`, `"right"`, `"none"`). Update every `Variant.new` call in `src/vcf.cr`.
- Produces:
  - `VariantAnnotation::Edit` with `kind`, `start`, `finish`, `ref`, `alt`, `inserted`, `deleted`, `anchor_side`
  - `VariantAnnotation::ReadMeta` with `read_id`, `region`, `chrom`, `read_strand`, `mapq`, `cigar`
  - `VariantAnnotation::Row` with the 24 TSV fields from the spec
  - `VariantAnnotation::Annotator.new(model, genetic_code_override)` and `annotate(meta, variants)`
  - `VariantAnnotation::Writer`

- [ ] **Step 1: Write failing normalization/consequence specs**

Create `src/spec/variant_annotation_spec.cr` testing:

1. SNP `A` -> `G` in a codon changes AA (`missense`).
2. Synonymous SNP reports `synonymous` and `aa_change` ending `=`.
3. Stop gain reports `nonsense`; start lost reports `start_lost`.
4. Two SNPs in the same codon are translated together, not independently.
5. In-frame 3-base deletion/insertion reports `inframe_deletion`/`inframe_insertion`.
6. 1-base insertion/deletion reports `frameshift` and does not report downstream AAs.
7. Negative-strand CDS variant maps to correct codon and AA.
8. Variant outside CDS but inside gene reports `noncoding`; no feature reports `intergenic`.
9. Overlapping CDS produces one detail row per CDS and one `read_cds` summary per read×CDS.

Use small `GeneAnnotation::Model` instances constructed directly or via temporary GFF3 files.

- [ ] **Step 2: Run spec to verify failure**

Run: `cd src && CRYSTAL_CACHE_DIR=/tmp/bam2msa-crystal-cache crystal spec spec/variant_annotation_spec.cr`

Expected: FAIL because module/types do not exist.

- [ ] **Step 3: Implement edit normalization**

Add `anchor_side` to `Vcf::Variant` and set it in `Vcf.extract`:

- SNP: `"none"`
- INS at `ref_pos > 0`: left anchor; `Vcf.extract` emits `anchor + inserted`, `anchor_side = "left"`
- INS at `ref_pos == 0`: right anchor; emits `inserted + anchor`, `anchor_side = "right"`
- DEL at `ref_pos > 0`: left anchor; emits `anchor + deleted`, `anchor_side = "left"`
- DEL at `ref_pos == 0`: right anchor; emits `deleted + right_anchor`, `anchor_side = "right"`

Implement `VariantAnnotation.edits(variants)`:

```crystal
record Edit,
  kind : String, start : Int32, finish : Int32,
  ref : String, alt : String,
  inserted : String, deleted : String,
  anchor_side : String
```

Rules:

- SNP: `start = finish = POS`, `ref = VCF REF`, `alt = VCF ALT`
- Left-anchored INS: insertion occurs after `POS`; `inserted = ALT[REF.size..]`
- Right-anchored INS at start: insertion occurs before `POS`; `inserted = ALT[0...-REF.size]`
- Left-anchored DEL: first deleted position is `POS + REF.size - ALT.size`; `deleted = REF[1..]`
- Right-anchored DEL at start: first deleted position is `POS`; `deleted = REF[0...-ALT.size]`

- [ ] **Step 4: Implement CDS projection and consequences**

Create `src/variant_annotation.cr` with:

- `CdsProjection` helper:
  - Map each CDS segment to a transcription-ordered list of genomic positions and CDS offsets.
  - Account for reverse strand by reverse-complementing reference and edits.
  - Apply SNP, DEL, INS edits to the CDS; return mutated CDS and per-edit mapping.
  - Detect overlapping/conflicting edits in one read and produce `complex`.
- Consequence classification:
  - Compare reference CDS/protein with mutated CDS/protein.
  - Apply precedence: `frameshift` > `nonsense` > `start_lost` > `stop_lost` > `inframe_insertion`/`inframe_deletion` > `missense` > `synonymous`.
  - `unknown` for ambiguous `X` codons; `complex` for conflicting edits.
  - Frameshift stops reporting downstream AAs.
- Detail row construction:
  - For each variant, find all overlapping CDS via `Model#cds_overlapping`.
  - Emit one row per CDS with combined-haplotype codon/AA context.
  - If no CDS overlap, find overlapping `RegionFeature` and emit `noncoding` rows; else one `intergenic` row.
- Summary construction:
  - For each read×CDS that has at least one overlapping edit, emit one `read_cds` row with final `aa_change` and `consequence`.
  - Multiple AA changes are semicolon-separated.
- Implement `VariantAnnotation::Writer` with header exactly matching the 24 columns in the spec, tab/newline sanitization, temp path `#{path}.tmp.#{Process.pid}`, `finish` rename, and `abort` cleanup.

- [ ] **Step 5: Run specs**

Run: `cd src && CRYSTAL_CACHE_DIR=/tmp/bam2msa-crystal-cache crystal spec spec/variant_annotation_spec.cr`

Expected: PASS.

- [ ] **Step 6: Commit**

```bash
git add src/vcf.cr src/variant_annotation.cr src/spec/variant_annotation_spec.cr
git commit -m "feat: add genomic edit normalization and variant annotation engine"
```

---

### Task 5: CLI Wiring, Integration Fixtures, and Documentation

**Files:**
- Modify: `src/bam2msa.cr`
- Modify: `src/bam2msa_cli.cr`
- Create: `test/annotation.sh`
- Create: `test/annotation/fixtures/...` (small GFF3/GTF/GenBank files and expected TSV fixtures)
- Modify: `Makefile`
- Modify: `README.md`
- Modify: `CHANGELOG.md`

**Interfaces:**
- Consumes Task 1–4 modules.
- Produces CLI flags and `make annotation-test`.

- [ ] **Step 1: Add failing CLI integration tests**

Create `test/annotation.sh` with `set -eu`, finding `BAM2MSA`, using existing synthetic reference/BAM fixtures (`test/positive/synthetic/ref.fa`, `test/positive/synthetic/cases/.../sample.bam`) and annotation fixtures that define simple CDS models.

Cover:

```bash
--annotation test.gff3 --annotation-out out.gff3.tsv
--annotation test.gtf --annotation-out out.gtf.tsv
--annotation test.gb --annotation-out out.gb.tsv
--annotation test.gff3 --annotation-out out.tsv --vcf out.vcf
--annotation test.gff3 --annotation-out out.tsv --msa
--annotation-format gff3
--genetic-code 11
```

Assertions:

- expected TSV matches `cmp`
- existing pairwise stdout is byte-identical with/without annotation
- existing `--vcf` is byte-identical with/without annotation
- no `ESC` byte in annotation TSV even with `--colorize-snp-indel 1`
- `--annotation` without `--annotation-out` fails before writing stdout
- `--annotation-out -` fails
- output path equal to BAM/reference/annotation/VCF is rejected
- invalid annotation format/genetic code fails with `error:`

- [ ] **Step 2: Run integration test to verify failure**

Run: `BAM2MSA=$(pwd)/bin/bam2msa sh test/annotation.sh`

Expected: FAIL because CLI flags/modules are not wired.

- [ ] **Step 3: Wire CLI**

Modify `src/bam2msa.cr` `VALUE_FLAGS` to include:

```crystal
"--annotation",
"--annotation-out",
"--annotation-format",
"--genetic-code",
```

Modify `src/bam2msa_cli.cr`:

- require `annotation` and `variant_annotation`
- add flags:

```crystal
define_flag annotation : String, default: "", description: "GFF3, GTF, or GenBank annotation input"
define_flag annotation_out : String, default: "", description: "write per-read variant annotation TSV to this file"
define_flag annotation_format : String, default: "auto", description: "annotation format: auto, gff3, gtf, or genbank"
define_flag genetic_code : Int32, default: 0_i32, description: "override NCBI genetic code table; 0 uses annotation or table 1"
```

- preflight validate both annotation paths together, reject `-`, resolve outputs, verify output does not equal input paths, validate format value and genetic-code value.
- load `GeneAnnotation.load` after reference loading and before BAM conversion.
- create `VariantAnnotation::Annotator` and `VariantAnnotation::Writer` when enabled; clean up writer in the existing rescue path.
- change `bam2msa_oneline` to extract variants whenever either VCF or annotation writer is enabled, then write VCF and annotate the same variant array.
- pass annotation writer/annotator through `convert_bam2msa`, `process_sam_line`, `collect_msa_line`, `process_oneline_of_bam`, and `bam2msa_oneline`.
- ensure annotation works in pairwise and `--msa` mode, and does not alter stdout.

- [ ] **Step 4: Add Makefile target and docs**

Add `.PHONY` target `annotation-test`:

```make
annotation-test: build
	BAM2MSA=$(abspath $(BIN)) sh test/annotation.sh
```

Add `annotation-test` to `test` and `release-check`. Update README with flags, formats, output columns, notation, limitations, and examples. Update CHANGELOG with the new feature. Bump CLI version to `0.9.0` in `src/bam2msa_cli.cr` and README.

- [ ] **Step 5: Run tests**

Run:

```bash
make annotation-test
make test
make positive
make release-check
```

Expected: all pass.

- [ ] **Step 6: Commit**

```bash
git add src/bam2msa.cr src/bam2msa_cli.cr test/annotation.sh test/annotation Makefile README.md CHANGELOG.md
git commit -m "feat: add variant annotation CLI and output"
```

---

### Task 6: Optional gofasta Amino-Acid Cross-Check

**Files:**
- Create: `test/annotation_gofasta.py`
- Modify: `Makefile`

**Interfaces:**
- Consumes `gofasta sam variants` (optional, only when `gofasta` exists) and `bam2msa --annotation-out`.

- [ ] **Step 1: Add optional cross-check script**

Create `test/annotation_gofasta.py` that:

- skips with exit 0 if `GOFASTA`/`gofasta` is unavailable
- uses a single-contig synthetic reference, a minimal GFF3/GenBank annotation, and a synthetic BAM with known coding SNP cases
- runs `gofasta sam variants -s sample.sam -r ref.fa -a annotation.gff`
- parses gofasta `aa:` entries and compares per-read amino-acid changes with `read_cds` summary rows from `bam2msa --annotation --annotation-out`
- treats known gofasta boundary-indel differences as explicit exceptions, while failing on unexpected differences

- [ ] **Step 2: Add optional target**

Add `annotation-gofasta-test` to Makefile, not required in CI unless gofasta is installed:

```make
annotation-gofasta-test: build
	BAM2MSA=$(abspath $(BIN)) GOFASTA="$(if $(GOFASTA),$(GOFASTA),gofasta)" python3 test/annotation_gofasta.py
```

- [ ] **Step 3: Run target and full checks**

Run:

```bash
make annotation-gofasta-test GOFASTA=/path/to/gofasta
make annotation-test
make test
make positive
make release-check
```

Expected: all pass, or skip cleanly when gofasta is unavailable.

- [ ] **Step 4: Commit**

```bash
git add test/annotation_gofasta.py Makefile
git commit -m "test: add optional gofasta amino-acid cross-check"
```

---

## Self-Review

- Spec coverage: CLI flags, GFF3/GTF/GenBank parsing, genetic-code tables, per-variant and read-CDS output, noncoding preservation, overlap policy, atomic writer, tests, docs/version, and optional gofasta check are mapped to Tasks 1–6.
- Placeholder scan: no TBD/TODO/unspecified test placeholders; tasks include concrete interfaces, commands, and assertions.
- Type consistency: `GeneAnnotation::Model`, `CdsModel`, `Segment`, `RegionFeature`, `VariantAnnotation::Edit`, `ReadMeta`, `Row`, `Annotator`, and `Writer` names are used consistently across tasks.
