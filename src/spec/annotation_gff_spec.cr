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
    cds.reference_cds.should eq("AAATTTCAT")
    cds.reference_protein.should eq("KFH")
  ensure
    FileUtils.rm_rf(dir) if dir
  end

  it "decodes percent-encoded GFF3 attributes and resolves parent links" do
    dir = File.join(Dir.tempdir, "bam2msa-annotation-escape-#{Process.pid}")
    Dir.mkdir_p(dir)
    path = File.join(dir, "escape.gff3")
    File.write(path, <<-GFF)
    ##gff-version 3
    chr1	src	gene	1	9	.	+	.	ID=gene%3A1;Name=gene%20one
    chr1	src	mRNA	1	9	.	+	.	ID=tx%3A1;Parent=gene%3A1
    chr1	src	CDS	1	9	.	+	0	ID=cds%3A1;Parent=tx%3A1
    GFF
    model = GeneAnnotation.load(path, "gff3", {"chr1" => "ATGAAACCC"})
    cds = model.cds_models[0]
    cds.gene_id.should eq("gene:1")
    cds.gene_name.should eq("gene one")
    cds.transcript_id.should eq("tx:1")
    cds.cds_id.should eq("cds:1")
    model.regions.any? { |r| r.feature_type == "gene" && r.gene_id == "gene:1" }.should be_true
  ensure
    FileUtils.rm_rf(dir) if dir
  end

  it "rejects malformed coordinate lines with path and line number" do
    dir = File.join(Dir.tempdir, "bam2msa-annotation-bad-#{Process.pid}")
    Dir.mkdir_p(dir)
    path = File.join(dir, "bad.gff3")
    File.write(path, <<-GFF)
    ##gff-version 3
    chr1	src	CDS	notanint	6	.	+	0	ID=cds1
    GFF
    ex = expect_raises(Exception) do
      GeneAnnotation.load(path, "gff3", {"chr1" => "ATGAAA"})
    end
    ex.message.not_nil!.should contain("#{path}:2:")
  ensure
    FileUtils.rm_rf(dir) if dir
  end
end
