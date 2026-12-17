require "spec"
require "file_utils"
require "../annotation"
require "../vcf"
require "../variant_annotation"

private def test_cds(
  segments : Array(GeneAnnotation::Segment),
  reference : String,
  strand : String = "+",
  gene_id : String = "gene1",
  gene_name : String = "GeneOne",
  transcript_id : String = "tx1",
  cds_id : String = "cds1",
  phase : Int32 = 0,
  table : Int32 = 1,
  contig : String = "chr1",
) : GeneAnnotation::CdsModel
  GeneAnnotation::CdsModel.new(
    contig, strand, gene_id, gene_name, transcript_id, cds_id,
    segments, phase, table, reference
  )
end

private def test_model(cds_models : Array(GeneAnnotation::CdsModel),
                       regions : Array(GeneAnnotation::RegionFeature) = [] of GeneAnnotation::RegionFeature) : GeneAnnotation::Model
  GeneAnnotation::Model.new(cds_models, regions)
end

private def test_meta(chrom : String = "chr1", read_id : String = "r1") : VariantAnnotation::ReadMeta
  VariantAnnotation::ReadMeta.new(read_id, "#{chrom}:1-100", chrom, "+", 60, "9M")
end

private def test_snp(pos : Int32, ref : String, alt : String, chrom : String = "chr1", read_id : String = "r1") : Vcf::Variant
  Vcf::Variant.new(chrom, pos, ref, alt, "SNP", read_id, "+", 60, "9M", "none")
end

private def test_del(pos : Int32, ref : String, alt : String, anchor_side : String, chrom : String = "chr1", read_id : String = "r1") : Vcf::Variant
  Vcf::Variant.new(chrom, pos, ref, alt, "DEL", read_id, "+", 60, "9M", anchor_side)
end

private def test_ins(pos : Int32, ref : String, alt : String, anchor_side : String, chrom : String = "chr1", read_id : String = "r1") : Vcf::Variant
  Vcf::Variant.new(chrom, pos, ref, alt, "INS", read_id, "+", 60, "9M", anchor_side)
end

private def variant_rows(rows : Array(VariantAnnotation::Row)) : Array(VariantAnnotation::Row)
  rows.select { |row| row.record_type == "variant" }
end

private def read_cds_rows(rows : Array(VariantAnnotation::Row)) : Array(VariantAnnotation::Row)
  rows.select { |row| row.record_type == "read_cds" }
end

describe VariantAnnotation do
  it "normalizes SNP and left/right anchored insertions and deletions" do
    edits = VariantAnnotation.edits([test_snp(4, "A", "G")])
    edits.size.should eq(1)
    snp = edits[0]
    snp.kind.should eq("SNP")
    snp.start.should eq(4)
    snp.finish.should eq(4)
    snp.ref.should eq("A")
    snp.alt.should eq("G")
    snp.inserted.should eq("")
    snp.deleted.should eq("")
    snp.anchor_side.should eq("none")

    ins_left = VariantAnnotation.edits([test_ins(3, "G", "GCCC", "left")])[0]
    ins_left.kind.should eq("INS")
    ins_left.start.should eq(3)
    ins_left.finish.should eq(3)
    ins_left.inserted.should eq("CCC")
    ins_left.anchor_side.should eq("left")

    ins_right = VariantAnnotation.edits([test_ins(1, "A", "CCCA", "right")])[0]
    ins_right.start.should eq(1)
    ins_right.finish.should eq(1)
    ins_right.inserted.should eq("CCC")
    ins_right.anchor_side.should eq("right")

    del_left = VariantAnnotation.edits([test_del(3, "GAAA", "G", "left")])[0]
    del_left.kind.should eq("DEL")
    del_left.start.should eq(4)
    del_left.finish.should eq(6)
    del_left.deleted.should eq("AAA")
    del_left.anchor_side.should eq("left")

    del_right = VariantAnnotation.edits([test_del(1, "AAAC", "C", "right")])[0]
    del_right.start.should eq(1)
    del_right.finish.should eq(3)
    del_right.deleted.should eq("AAA")
    del_right.anchor_side.should eq("right")
  end

  it "sets anchor_side in Vcf.extract without changing variant coordinates" do
    ref = "ATGAAATTT"
    region = Region.new("chr1", 1, 9)

    cigar = Cigar.new("3M1I6M")
    variants = Vcf.extract(cigar, "ATGCAAATTT", ref, 1, region, 0, 60, "r1", "3M1I6M")
    variants.size.should eq(1)
    variants[0].event.should eq("INS")
    variants[0].pos.should eq(3)
    variants[0].ref.should eq("G")
    variants[0].alt.should eq("GC")
    variants[0].anchor_side.should eq("left")

    cigar = Cigar.new("1I9M")
    variants = Vcf.extract(cigar, "CATGAAATTT", ref, 1, region, 0, 60, "r1", "1I9M")
    variants.size.should eq(1)
    variants[0].event.should eq("INS")
    variants[0].pos.should eq(1)
    variants[0].ref.should eq("A")
    variants[0].alt.should eq("CA")
    variants[0].anchor_side.should eq("right")

    ref12 = "ATGAAATTTCCC"
    region12 = Region.new("chr1", 1, 12)
    cigar = Cigar.new("3M3D6M")
    variants = Vcf.extract(cigar, "ATGTTTCCC", ref12, 1, region12, 0, 60, "r1", "3M3D6M")
    variants.size.should eq(1)
    variants[0].event.should eq("DEL")
    variants[0].pos.should eq(3)
    variants[0].ref.should eq("GAAA")
    variants[0].alt.should eq("G")
    variants[0].anchor_side.should eq("left")

    ref12 = "AAACCCGGGTTT"
    cigar = Cigar.new("3D9M")
    variants = Vcf.extract(cigar, "CCCGGGTTT", ref12, 1, region12, 0, 60, "r1", "3D9M")
    variants.size.should eq(1)
    variants[0].event.should eq("DEL")
    variants[0].pos.should eq(1)
    variants[0].ref.should eq("AAAC")
    variants[0].alt.should eq("C")
    variants[0].anchor_side.should eq("right")
  end

  it "reports missense, synonymous, nonsense, start_lost, and stop_lost SNPs" do
    cds = test_cds([GeneAnnotation::Segment.new(1, 9, 0)], "ATGAAATTT")
    model = test_model([cds])
    annotator = VariantAnnotation::Annotator.new(model, nil)

    rows = annotator.annotate(test_meta, [test_snp(4, "A", "G")])
    detail = variant_rows(rows)[0]
    detail.consequence.should eq("missense")
    detail.codon_ref.should eq("AAA")
    detail.codon_alt.should eq("GAA")
    detail.aa_ref.should eq("K")
    detail.aa_alt.should eq("E")
    detail.aa_change.should eq("K2E")
    detail.cds_position.should eq("4")
    detail.codon_position.should eq("2")
    summary = read_cds_rows(rows)[0]
    summary.aa_change.should eq("K2E")
    summary.consequence.should eq("missense")

    rows = annotator.annotate(test_meta, [test_snp(6, "A", "G")])
    detail = variant_rows(rows)[0]
    detail.consequence.should eq("synonymous")
    detail.aa_change.should eq("K2=")
    detail.aa_change.ends_with?("=").should be_true

    rows = annotator.annotate(test_meta, [test_snp(4, "A", "T")])
    detail = variant_rows(rows)[0]
    detail.consequence.should eq("nonsense")
    detail.aa_change.should eq("K2*")

    rows = annotator.annotate(test_meta, [test_snp(2, "T", "C")])
    detail = variant_rows(rows)[0]
    detail.consequence.should eq("start_lost")
    detail.aa_ref.should eq("M")

    stop_cds = test_cds([GeneAnnotation::Segment.new(1, 9, 0)], "ATGAAATAA")
    stop_annotator = VariantAnnotation::Annotator.new(test_model([stop_cds]), nil)
    rows = stop_annotator.annotate(test_meta, [test_snp(7, "T", "C")])
    detail = variant_rows(rows)[0]
    detail.consequence.should eq("stop_lost")
    detail.aa_change.should eq("*3Q")
  end

  it "translates two SNPs in the same codon as one combined haplotype" do
    cds = test_cds([GeneAnnotation::Segment.new(1, 9, 0)], "ATGAAATTT")
    annotator = VariantAnnotation::Annotator.new(test_model([cds]), nil)
    variants = [test_snp(4, "A", "G"), test_snp(5, "A", "T")]

    rows = annotator.annotate(test_meta, variants)
    details = variant_rows(rows)
    details.size.should eq(2)
    details.each do |detail|
      detail.codon_ref.should eq("AAA")
      detail.codon_alt.should eq("GTA")
      detail.aa_ref.should eq("K")
      detail.aa_alt.should eq("V")
      detail.aa_change.should eq("K2V")
      detail.consequence.should eq("missense")
    end
    summaries = read_cds_rows(rows)
    summaries.size.should eq(1)
    summaries[0].aa_change.should eq("K2V")
    summaries[0].consequence.should eq("missense")
  end

  it "reports in-frame deletion and insertion without frameshift" do
    cds = test_cds([GeneAnnotation::Segment.new(1, 9, 0)], "ATGAAATTT")
    annotator = VariantAnnotation::Annotator.new(test_model([cds]), nil)

    rows = annotator.annotate(test_meta, [test_del(3, "GAAA", "G", "left")])
    detail = variant_rows(rows)[0]
    detail.consequence.should eq("inframe_deletion")
    detail.aa_change.should contain("del")
    detail.codon_ref.should eq("")
    detail.codon_alt.should eq("")
    summary = read_cds_rows(rows)[0]
    summary.consequence.should eq("inframe_deletion")
    summary.aa_change.should contain("del")

    rows = annotator.annotate(test_meta, [test_ins(3, "G", "GCCC", "left")])
    detail = variant_rows(rows)[0]
    detail.consequence.should eq("inframe_insertion")
    detail.aa_change.should contain("ins")
    summary = read_cds_rows(rows)[0]
    summary.consequence.should eq("inframe_insertion")
    summary.aa_change.should contain("ins")
  end

  it "keeps in-frame indels upstream of a stop codon from becoming nonsense or stop_lost" do
    cds = test_cds([GeneAnnotation::Segment.new(1, 12, 0)], "ATGAAATTTTAA")
    cds.reference_protein.should eq("MKF*")
    annotator = VariantAnnotation::Annotator.new(test_model([cds]), nil)

    rows = annotator.annotate(test_meta, [test_del(3, "GAAA", "G", "left")])
    detail = variant_rows(rows)[0]
    detail.consequence.should eq("inframe_deletion")
    detail.aa_change.should eq("2del")
    summary = read_cds_rows(rows)[0]
    summary.consequence.should eq("inframe_deletion")
    summary.aa_change.should eq("2del")

    rows = annotator.annotate(test_meta, [test_ins(3, "G", "GCCC", "left")])
    detail = variant_rows(rows)[0]
    detail.consequence.should eq("inframe_insertion")
    summary = read_cds_rows(rows)[0]
    summary.consequence.should eq("inframe_insertion")
    summary.aa_change.should eq("1_2insP")

    rows = annotator.annotate(test_meta, [test_del(3, "GAAA", "G", "left"), test_snp(10, "T", "C")])
    details = variant_rows(rows)
    details[0].consequence.should eq("inframe_deletion")
    details[1].consequence.should eq("stop_lost")
    summary = read_cds_rows(rows)[0]
    summary.consequence.should eq("stop_lost")
    summary.aa_change.should eq("2del;*4Q")

    rows = annotator.annotate(test_meta, [test_del(3, "GAAA", "G", "left"), test_snp(8, "T", "A"), test_snp(9, "T", "A")])
    summary = read_cds_rows(rows)[0]
    summary.consequence.should eq("nonsense")
  end

  it "reports start_lost, nonsense, and stop_lost for in-frame indels on both strands" do
    plus_cds = test_cds([GeneAnnotation::Segment.new(1, 12, 0)], "ATGAAATTTTAA")
    plus_annotator = VariantAnnotation::Annotator.new(test_model([plus_cds]), nil)

    # Start-codon deletion and insertion, stop-codon deletion and insertion on + strand.
    {
      {test_del(1, "ATGA", "A", "right"), "start_lost"},
      {test_ins(1, "A", "CCCA", "right"), "start_lost"},
      {test_del(9, "TTAA", "T", "left"), "stop_lost"},
      {test_ins(3, "G", "GTAA", "left"), "nonsense"},
    }.each do |variant, expected|
      rows = plus_annotator.annotate(test_meta, [variant])
      detail = variant_rows(rows)[0]
      detail.consequence.should eq(expected)
      summary = read_cds_rows(rows)[0]
      summary.consequence.should eq(expected)
    end

    minus_genomic = "TTAAAATTTCAT"
    minus_cds = test_cds([GeneAnnotation::Segment.new(1, 12, 0)], minus_genomic, strand: "-")
    minus_cds.reference_cds.should eq("ATGAAATTTTAA")
    minus_annotator = VariantAnnotation::Annotator.new(test_model([minus_cds]), nil)

    # Start-codon deletion and insertion, stop-codon deletion and insertion on - strand.
    {
      {test_del(9, "TCAT", "T", "left"), "start_lost"},
      {test_ins(12, "T", "TTTT", "left"), "start_lost"},
      {test_del(1, "TTAA", "A", "right"), "stop_lost"},
      {test_ins(9, "T", "TTTA", "left"), "nonsense"},
    }.each do |variant, expected|
      rows = minus_annotator.annotate(test_meta, [variant])
      detail = variant_rows(rows)[0]
      detail.consequence.should eq(expected)
      summary = read_cds_rows(rows)[0]
      summary.consequence.should eq(expected)
    end
  end

  it "reports frameshift for one-base insertions and deletions without downstream AAs" do
    cds = test_cds([GeneAnnotation::Segment.new(1, 9, 0)], "ATGAAATTT")
    annotator = VariantAnnotation::Annotator.new(test_model([cds]), nil)

    rows = annotator.annotate(test_meta, [test_ins(3, "G", "GA", "left")])
    detail = variant_rows(rows)[0]
    detail.consequence.should eq("frameshift")
    detail.aa_change.should eq("2fs")
    details = read_cds_rows(rows)
    details[0].consequence.should eq("frameshift")
    details[0].aa_change.should eq("2fs")

    rows = annotator.annotate(test_meta, [test_del(3, "GA", "G", "left")])
    detail = variant_rows(rows)[0]
    detail.consequence.should eq("frameshift")
    detail.aa_change.should eq("2fs")
    summary = read_cds_rows(rows)[0]
    summary.consequence.should eq("frameshift")
    summary.aa_change.should eq("2fs")
  end

  it "maps a negative-strand CDS variant to the correct codon and amino acid" do
    genomic = "AAATTTCAT"
    cds = test_cds([GeneAnnotation::Segment.new(1, 9, 0)], genomic, strand: "-")
    cds.reference_cds.should eq("ATGAAATTT")
    annotator = VariantAnnotation::Annotator.new(test_model([cds]), nil)

    rows = annotator.annotate(test_meta, [test_snp(6, "T", "C")])
    detail = variant_rows(rows)[0]
    detail.consequence.should eq("missense")
    detail.codon_ref.should eq("AAA")
    detail.codon_alt.should eq("GAA")
    detail.aa_ref.should eq("K")
    detail.aa_alt.should eq("E")
    detail.aa_change.should eq("K2E")
    detail.cds_position.should eq("4")
    detail.codon_position.should eq("2")
    detail.strand.should eq("-")
  end

  it "handles negative-strand indels in transcription orientation" do
    genomic = "AAATTTCAT"
    cds = test_cds([GeneAnnotation::Segment.new(1, 9, 0)], genomic, strand: "-")
    annotator = VariantAnnotation::Annotator.new(test_model([cds]), nil)

    rows = annotator.annotate(test_meta, [test_del(3, "ATTT", "A", "left")])
    detail = variant_rows(rows)[0]
    detail.consequence.should eq("inframe_deletion")
    detail.aa_change.should eq("2del")

    rows = annotator.annotate(test_meta, [test_ins(3, "A", "ACCC", "left")])
    detail = variant_rows(rows)[0]
    detail.consequence.should eq("inframe_insertion")
    detail.aa_change.should eq("2_3insG")
  end

  it "reports complex for conflicting edits in one read" do
    cds = test_cds([GeneAnnotation::Segment.new(1, 9, 0)], "ATGAAATTT")
    annotator = VariantAnnotation::Annotator.new(test_model([cds]), nil)
    rows = annotator.annotate(test_meta, [test_snp(4, "A", "G"), test_snp(4, "A", "T")])
    variant_rows(rows).each do |detail|
      detail.consequence.should eq("complex")
      detail.aa_change.should eq("complex")
    end
    summaries = read_cds_rows(rows)
    summaries.size.should eq(1)
    summaries[0].consequence.should eq("complex")
    summaries[0].aa_change.should eq("complex")
  end

  it "handles split CDS segments and phase offsets" do
    split_cds = test_cds(
      [GeneAnnotation::Segment.new(1, 3, 0), GeneAnnotation::Segment.new(7, 9, 0)],
      "ATGCCCTTT"
    )
    split_cds.reference_cds.should eq("ATGTTT")
    annotator = VariantAnnotation::Annotator.new(test_model([split_cds]), nil)

    rows = annotator.annotate(test_meta, [test_snp(8, "T", "C")])
    detail = variant_rows(rows)[0]
    detail.codon_ref.should eq("TTT")
    detail.codon_alt.should eq("TCT")
    detail.aa_change.should eq("F2S")
    detail.cds_position.should eq("5")
    detail.codon_position.should eq("2")

    phase_cds = test_cds(
      [GeneAnnotation::Segment.new(1, 10, 1)],
      "AATGAAAGGG",
      phase: 1
    )
    phase_cds.reference_protein.should eq("MKG")
    annotator = VariantAnnotation::Annotator.new(test_model([phase_cds]), nil)
    rows = annotator.annotate(test_meta, [test_snp(5, "A", "G")])
    detail = variant_rows(rows)[0]
    detail.codon_ref.should eq("AAA")
    detail.codon_alt.should eq("GAA")
    detail.aa_change.should eq("K2E")
    detail.cds_position.should eq("5")
    detail.codon_position.should eq("2")
  end

  it "reports noncoding and intergenic variants and preserves all overlapping CDS rows" do
    cds_a = test_cds(
      [GeneAnnotation::Segment.new(1, 9, 0)],
      "ATGAAATTT",
      transcript_id: "txA",
      cds_id: "cdsA",
      gene_id: "geneA",
      gene_name: "GeneA"
    )
    cds_b = test_cds(
      [GeneAnnotation::Segment.new(1, 9, 0)],
      "ATGAAATTT",
      transcript_id: "txB",
      cds_id: "cdsB",
      gene_id: "geneB",
      gene_name: "GeneB"
    )
    region = GeneAnnotation::RegionFeature.new(
      "chr1", 1, 20, '+', "geneNC", "GeneNC", "txNC", "gene"
    )
    model = test_model([cds_b, cds_a], [region])
    annotator = VariantAnnotation::Annotator.new(model, nil)

    rows = annotator.annotate(test_meta, [test_snp(4, "A", "G")])
    details = variant_rows(rows)
    details.size.should eq(2)
    details.map(&.transcript_id).should eq(["txA", "txB"])
    details.map(&.gene_id).should eq(["geneA", "geneB"])
    details.map(&.consequence).should eq(["missense", "missense"])
    summaries = read_cds_rows(rows)
    summaries.size.should eq(2)
    summaries.map(&.record_type).should eq(["read_cds", "read_cds"])
    summaries.map(&.transcript_id).should eq(["txA", "txB"])
    rows.map(&.record_type).should eq(["variant", "variant", "read_cds", "read_cds"])

    noncoding_rows = annotator.annotate(test_meta, [test_snp(15, "A", "G")])
    noncoding = variant_rows(noncoding_rows)
    noncoding.size.should eq(1)
    noncoding[0].consequence.should eq("noncoding")
    noncoding[0].gene_id.should eq("geneNC")
    noncoding[0].transcript_id.should eq("txNC")
    noncoding[0].cds_id.should eq("")
    noncoding[0].cds_position.should eq("")
    noncoding[0].codon_ref.should eq("")
    noncoding[0].aa_change.should eq("")
    read_cds_rows(noncoding_rows).should be_empty

    intergenic_rows = annotator.annotate(test_meta, [test_snp(25, "A", "G")])
    intergenic = variant_rows(intergenic_rows)
    intergenic.size.should eq(1)
    intergenic[0].consequence.should eq("intergenic")
    intergenic[0].gene_id.should eq("")
    intergenic[0].transcript_id.should eq("")
    intergenic[0].cds_id.should eq("")

    split_cds = test_cds(
      [GeneAnnotation::Segment.new(1, 3, 0), GeneAnnotation::Segment.new(7, 9, 0)],
      "ATGCCCTTT"
    )
    split_model = test_model([split_cds], [region])
    split_annotator = VariantAnnotation::Annotator.new(split_model, nil)
    intron_rows = split_annotator.annotate(test_meta, [test_snp(5, "C", "A")])
    intron_detail = variant_rows(intron_rows)[0]
    intron_detail.consequence.should eq("noncoding")
  end

  it "writes the 24-column TSV atomically with sanitization" do
    dir = File.join(Dir.tempdir, "bam2msa-variant-annotation-#{Process.pid}")
    Dir.mkdir_p(dir)
    path = File.join(dir, "out.tsv")
    tmp_path = "#{path}.tmp.#{Process.pid}"

    writer = VariantAnnotation::Writer.new(path)
    File.exists?(tmp_path).should be_true
    File.exists?(path).should be_false

    row = VariantAnnotation::Row.new(
      "variant", "r1", "chr1:1-9", "chr1", "4", "A", "G", "SNP", "+", "60",
      "9M", "gene1", "Gene\tName\nX\e[31m\u0007", "tx1", "cds1", "+", "4", "2", "AAA", "GAA",
      "K", "E", "K2E", "missense"
    )
    writer.write(row)
    writer.finish

    File.exists?(tmp_path).should be_false
    File.exists?(path).should be_true
    lines = File.read(path).lines
    lines.size.should eq(2)
    lines[0].split('\t').should eq([
      "record_type", "read_id", "region", "chrom", "pos", "ref", "alt", "event",
      "read_strand", "mapq", "cigar", "gene_id", "gene_name", "transcript_id",
      "cds_id", "strand", "cds_position", "codon_position", "codon_ref",
      "codon_alt", "aa_ref", "aa_alt", "aa_change", "consequence",
    ])
    fields = lines[1].split('\t')
    fields.size.should eq(24)
    fields[12].should eq("Gene Name X [31m ")

    abort_path = File.join(dir, "abort.tsv")
    abort_tmp = "#{abort_path}.tmp.#{Process.pid}"
    abort_writer = VariantAnnotation::Writer.new(abort_path)
    File.exists?(abort_tmp).should be_true
    abort_writer.abort
    File.exists?(abort_tmp).should be_false
    File.exists?(abort_path).should be_false
  ensure
    FileUtils.rm_rf(dir) if dir
  end
end
