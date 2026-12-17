require "spec"
require "file_utils"
require "../annotation"

def gb_feature(key : String, location : String) : String
  "     #{key.ljust(16)}#{location}"
end

def gb_qualifier(text : String) : String
  "                     #{text}"
end

describe GeneAnnotation do
  it "parses GenBank CDS with join and qualifiers" do
    dir = File.join(Dir.tempdir, "bam2msa-annotation-genbank-#{Process.pid}")
    Dir.mkdir_p(dir)
    path = File.join(dir, "test.gb")
    File.write(path, [
      "LOCUS       TEST                    12 bp    DNA     linear   UNK",
      "FEATURES             Location/Qualifiers",
      gb_feature("CDS", "join(1..6,10..12)"),
      gb_qualifier("/gene=\"geneOne\""),
      gb_qualifier("/locus_tag=\"g1\""),
      gb_qualifier("/transcript_id=\"tx1\""),
      gb_qualifier("/protein_id=\"p1\""),
      gb_qualifier("/transl_table=11"),
      "ORIGIN",
      "        1 atgaaacccg gg",
      "//",
    ].join("\n") + "\n")
    model = GeneAnnotation.load(path, "genbank", {"TEST" => "ATGAAACCCGGG"})
    model.cds_models.size.should eq(1)
    cds = model.cds_models[0]
    cds.contig.should eq("TEST")
    cds.strand.should eq("+")
    cds.segments.map { |s| {s.start, s.finish} }.should eq([{1, 6}, {10, 12}])
    cds.gene_name.should eq("geneOne")
    cds.gene_id.should eq("g1")
    cds.transcript_id.should eq("tx1")
    cds.cds_id.should eq("p1")
    cds.transl_table.should eq(11)
    cds.phase.should eq(0)
    cds.reference_cds.should eq("ATGAAAGGG")
    cds.reference_protein.should eq("MKG")
  ensure
    FileUtils.rm_rf(dir) if dir
  end

  it "handles complement, nested join, partial markers, multi-line features, codon_start, and noncoding regions" do
    dir = File.join(Dir.tempdir, "bam2msa-annotation-genbank-complex-#{Process.pid}")
    Dir.mkdir_p(dir)
    path = File.join(dir, "complex.gb")
    File.write(path, [
      "LOCUS       TEST                    30 bp    DNA     linear   UNK",
      "FEATURES             Location/Qualifiers",
      gb_feature("gene", "complement(join(1..6,10..12))"),
      gb_qualifier("/gene=\"geneTwo\""),
      gb_qualifier("/locus_tag=\"g2\""),
      gb_feature("mRNA", "complement(join(1..6,10..12))"),
      gb_qualifier("/gene=\"geneTwo\""),
      gb_qualifier("/locus_tag=\"g2\""),
      gb_qualifier("/transcript_id=\"tx2\""),
      gb_feature("CDS", "complement(join(1..6,"),
      "                     10..12))",
      gb_qualifier("/gene=\"geneTwo\""),
      gb_qualifier("/locus_tag=\"g2\""),
      gb_qualifier("/transcript_id=\"tx2\""),
      gb_qualifier("/protein_id=\"p2\""),
      gb_qualifier("/note=\"multi-line"),
      "                     note\"",
      gb_qualifier("/codon_start=2"),
      gb_qualifier("/transl_table=1"),
      gb_feature("CDS", "<13..>21"),
      gb_qualifier("/gene_id=\"g3\""),
      gb_qualifier("/gene=\"geneThree\""),
      gb_qualifier("/transcript_id=\"tx3\""),
      gb_qualifier("/transl_table=11"),
      "ORIGIN",
      "        1 atgaaacccg ggaaaaaaaa aaaaaaaaaa",
      "//",
    ].join("\n") + "\n")
    reference = "ATGAAACCCGGG" + ("A" * 18)
    model = GeneAnnotation.load(path, "genbank", {"TEST" => reference})
    model.cds_models.size.should eq(2)

    minus = model.cds_models[0]
    minus.transcript_id.should eq("tx2")
    minus.strand.should eq("-")
    minus.segments.map { |s| {s.start, s.finish} }.should eq([{10, 12}, {1, 6}])
    minus.phase.should eq(1)
    minus.reference_cds.should eq("CCCTTTCAT")
    minus.reference_protein.should eq("PF")
    minus.transl_table.should eq(1)

    partial = model.cds_models[1]
    partial.transcript_id.should eq("tx3")
    partial.gene_id.should eq("g3")
    partial.gene_name.should eq("geneThree")
    partial.cds_id.should eq("cds_tx3")
    partial.strand.should eq("+")
    partial.segments.map { |s| {s.start, s.finish} }.should eq([{13, 21}])
    partial.reference_protein.should eq("KKK")
    partial.transl_table.should eq(11)

    model.regions.size.should eq(2)
    gene = model.regions.find { |r| r.feature_type == "gene" }.not_nil!
    gene.start.should eq(1)
    gene.finish.should eq(12)
    gene.strand.should eq('-')
    gene.gene_id.should eq("g2")
    gene.gene_name.should eq("geneTwo")
    gene.transcript_id.should eq("")

    mrna = model.regions.find { |r| r.feature_type == "mRNA" }.not_nil!
    mrna.start.should eq(1)
    mrna.finish.should eq(12)
    mrna.strand.should eq('-')
    mrna.gene_id.should eq("g2")
    mrna.gene_name.should eq("geneTwo")
    mrna.transcript_id.should eq("tx2")
  ensure
    FileUtils.rm_rf(dir) if dir
  end

  it "rejects empty GenBank annotation files and recognizes .gbff" do
    dir = File.join(Dir.tempdir, "bam2msa-annotation-genbank-empty-#{Process.pid}")
    Dir.mkdir_p(dir)

    empty = File.join(dir, "empty.gbff")
    File.write(empty, "")
    GeneAnnotation.detect_format(empty).should eq("genbank")
    ex = expect_raises(Exception) do
      GeneAnnotation.load(empty, "auto", {"TEST" => "ATGAAA"})
    end
    message = ex.message.not_nil!
    message.should contain("#{empty}:")
    message.should contain("empty GenBank annotation file")

    no_features = File.join(dir, "no_features.gb")
    File.write(no_features, "LOCUS       TEST                     6 bp    DNA     linear   UNK\nFEATURES             Location/Qualifiers\nORIGIN\n//\n")
    ex2 = expect_raises(Exception) do
      GeneAnnotation.load(no_features, "genbank", {"TEST" => "ATGAAA"})
    end
    ex2.message.not_nil!.should contain("empty GenBank annotation file")
  ensure
    FileUtils.rm_rf(dir) if dir
  end

  it "auto-detects GenBank, GFF3, and GTF files" do
    dir = File.join(Dir.tempdir, "bam2msa-annotation-auto-#{Process.pid}")
    Dir.mkdir_p(dir)

    gb_path = File.join(dir, "auto.gb")
    File.write(gb_path, [
      "LOCUS       TEST                    12 bp    DNA     linear   UNK",
      "FEATURES             Location/Qualifiers",
      gb_feature("CDS", "join(1..6,10..12)"),
      gb_qualifier("/gene=\"geneOne\""),
      gb_qualifier("/locus_tag=\"g1\""),
      gb_qualifier("/transcript_id=\"tx1\""),
      gb_qualifier("/protein_id=\"p1\""),
      "ORIGIN",
      "        1 atgaaacccg gg",
      "//",
    ].join("\n") + "\n")
    gb_model = GeneAnnotation.load(gb_path, "auto", {"TEST" => "ATGAAACCCGGG"})
    gb_model.cds_models.size.should eq(1)
    gb_model.cds_models[0].transcript_id.should eq("tx1")

    gff3_path = File.join(dir, "noheader.txt")
    File.write(gff3_path, <<-GFF)
    chr1	src	gene	1	12	.	+	.	ID=gene1;Name=geneOne
    chr1	src	mRNA	1	12	.	+	.	ID=tx1;Parent=gene1
    chr1	src	CDS	1	6	.	+	0	ID=cds1;Parent=tx1
    chr1	src	CDS	10	12	.	+	0	ID=cds1;Parent=tx1
    GFF
    gff3_model = GeneAnnotation.load(gff3_path, "auto", {"chr1" => "ATGAAACCCGGG"})
    gff3_model.cds_models.size.should eq(1)
    gff3_model.cds_models[0].transcript_id.should eq("tx1")

    gtf_path = File.join(dir, "auto.txt")
    File.write(gtf_path, <<-GTF)
    chr1	src	gene	1	12	.	+	.	gene_id "g1"; gene_name "G1";
    chr1	src	CDS	1	6	.	+	0	gene_id "g1"; transcript_id "t1";
    chr1	src	CDS	10	12	.	+	0	gene_id "g1"; transcript_id "t1";
    GTF
    gtf_model = GeneAnnotation.load(gtf_path, "auto", {"chr1" => "ATGAAACCCGGG"})
    gtf_model.cds_models.size.should eq(1)
    gtf_model.cds_models[0].transcript_id.should eq("t1")

    ext_gtf_path = File.join(dir, "extension.gtf")
    File.write(ext_gtf_path, "chr1\tsrc\tCDS\t1\t6\t.\t+\t0\t.\n")
    ext_gtf_model = GeneAnnotation.load(ext_gtf_path, "auto", {"chr1" => "ATGAAA"})
    ext_gtf_model.cds_models.size.should eq(1)
  ensure
    FileUtils.rm_rf(dir) if dir
  end

  it "rejects ambiguous or unrecognized content during auto-detection" do
    dir = File.join(Dir.tempdir, "bam2msa-annotation-auto-ambiguous-#{Process.pid}")
    Dir.mkdir_p(dir)
    path = File.join(dir, "ambiguous.txt")
    File.write(path, [
      "##gff-version 3",
      "chr1\tsrc\tCDS\t1\t6\t.\t+\t0\tID=cds1; gene_id \"g1\";",
    ].join("\n") + "\n")
    ex = expect_raises(Exception) do
      GeneAnnotation.load(path, "auto", {"chr1" => "ATGAAA"})
    end
    ex.message.not_nil!.should contain("error: cannot detect annotation format; pass --annotation-format")

    unknown = File.join(dir, "unknown.txt")
    File.write(unknown, "not an annotation\n")
    ex2 = expect_raises(Exception) do
      GeneAnnotation.load(unknown, "auto", {"chr1" => "ATGAAA"})
    end
    ex2.message.not_nil!.should contain("error: cannot detect annotation format; pass --annotation-format")
  ensure
    FileUtils.rm_rf(dir) if dir
  end

  it "rejects malformed GenBank locations and out-of-bounds coordinates" do
    dir = File.join(Dir.tempdir, "bam2msa-annotation-genbank-bad-#{Process.pid}")
    Dir.mkdir_p(dir)

    malformed = File.join(dir, "malformed.gb")
    File.write(malformed, [
      "LOCUS       TEST                    12 bp    DNA     linear   UNK",
      "FEATURES             Location/Qualifiers",
      gb_feature("CDS", "join(1..6,oops)"),
      "//",
    ].join("\n") + "\n")
    ex = expect_raises(Exception) do
      GeneAnnotation.load(malformed, "genbank", {"TEST" => "ATGAAACCCGGG"})
    end
    message = ex.message.not_nil!
    message.should contain("#{malformed}:3:")
    message.should contain("malformed location")

    bounds = File.join(dir, "bounds.gb")
    File.write(bounds, [
      "LOCUS       TEST                    12 bp    DNA     linear   UNK",
      "FEATURES             Location/Qualifiers",
      gb_feature("CDS", "1..20"),
      "//",
    ].join("\n") + "\n")
    ex2 = expect_raises(Exception) do
      GeneAnnotation.load(bounds, "genbank", {"TEST" => "ATGAAACCCGGG"})
    end
    message2 = ex2.message.not_nil!
    message2.should contain("#{bounds}:3:")
    message2.should contain("exceeds reference length")

    bad_table = File.join(dir, "table.gb")
    File.write(bad_table, [
      "LOCUS       TEST                    12 bp    DNA     linear   UNK",
      "FEATURES             Location/Qualifiers",
      gb_feature("CDS", "1..6"),
      gb_qualifier("/transl_table=99"),
      "//",
    ].join("\n") + "\n")
    ex3 = expect_raises(Exception) do
      GeneAnnotation.load(bad_table, "genbank", {"TEST" => "ATGAAA"})
    end
    ex3.message.not_nil!.should contain("unsupported genetic code table 99")
  ensure
    FileUtils.rm_rf(dir) if dir
  end

  it "ignores GenBank records on unrequested contigs and honors genetic-code overrides" do
    dir = File.join(Dir.tempdir, "bam2msa-annotation-genbank-filter-#{Process.pid}")
    Dir.mkdir_p(dir)
    path = File.join(dir, "multi.gb")
    File.write(path, [
      "LOCUS       OTHER                   6 bp    DNA     linear   UNK",
      "FEATURES             Location/Qualifiers",
      gb_feature("CDS", "1..6"),
      gb_qualifier("/gene=\"other\""),
      "//",
      "LOCUS       TEST                    6 bp    DNA     linear   UNK",
      "FEATURES             Location/Qualifiers",
      gb_feature("CDS", "1..6"),
      gb_qualifier("/gene=\"geneOne\""),
      gb_qualifier("/transl_table=11"),
      "//",
    ].join("\n") + "\n")
    ignored = GeneAnnotation.load(path, "genbank", {"TEST" => "ATGAAA"})
    ignored.cds_models.size.should eq(1)
    ignored.cds_models[0].contig.should eq("TEST")

    overridden = GeneAnnotation.load(path, "genbank", {"TEST" => "ATGAAA"}, 2)
    overridden.cds_models[0].transl_table.should eq(2)
  ensure
    FileUtils.rm_rf(dir) if dir
  end
end
