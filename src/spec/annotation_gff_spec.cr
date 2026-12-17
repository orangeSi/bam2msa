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
    model = GeneAnnotation.load(path, "gtf", {"chr1" => "ATGAAACCCGGGAAAAAAAA"})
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

  it "ignores features on unrequested contigs" do
    dir = File.join(Dir.tempdir, "bam2msa-annotation-skip-#{Process.pid}")
    Dir.mkdir_p(dir)
    path = File.join(dir, "skip.gff3")
    File.write(path, <<-GFF)
    ##gff-version 3
    chr2	src	gene	1	9	.	+	.	ID=geneX;Name=GeneX
    chr2	src	mRNA	1	9	.	+	.	ID=txX;Parent=geneX
    chr2	src	CDS	1	9	.	+	0	ID=cdsX;Parent=txX
    GFF
    model = GeneAnnotation.load(path, "gff3", {"chr1" => "ATGAAA"})
    model.cds_models.should be_empty
    model.regions.should be_empty
  ensure
    FileUtils.rm_rf(dir) if dir
  end

  it "rejects region features beyond reference length" do
    dir = File.join(Dir.tempdir, "bam2msa-annotation-region-bounds-#{Process.pid}")
    Dir.mkdir_p(dir)
    path = File.join(dir, "bounds.gff3")
    File.write(path, <<-GFF)
    ##gff-version 3
    chr1	src	gene	1	20	.	+	.	ID=gene1
    GFF
    ex = expect_raises(Exception) do
      GeneAnnotation.load(path, "gff3", {"chr1" => "ATGAAA"})
    end
    message = ex.message.not_nil!
    message.should contain("#{path}:2:")
    message.should contain("exceeds reference length")
  ensure
    FileUtils.rm_rf(dir) if dir
  end

  it "rejects overlapping CDS segments" do
    dir = File.join(Dir.tempdir, "bam2msa-annotation-overlap-#{Process.pid}")
    Dir.mkdir_p(dir)
    path = File.join(dir, "overlap.gff3")
    File.write(path, <<-GFF)
    ##gff-version 3
    chr1	src	mRNA	1	20	.	+	.	ID=tx1;Parent=g1
    chr1	src	CDS	1	6	.	+	0	ID=cds1;Parent=tx1
    chr1	src	CDS	5	9	.	+	0	ID=cds1;Parent=tx1
    GFF
    ex = expect_raises(Exception) do
      GeneAnnotation.load(path, "gff3", {"chr1" => "ATGAAACCCGGGAAAAAAAA"})
    end
    message = ex.message.not_nil!
    message.should contain("#{path}:4:")
    message.should contain("overlapping CDS segments")
  ensure
    FileUtils.rm_rf(dir) if dir
  end

  it "preserves CDS phase when translating the reference protein" do
    dir = File.join(Dir.tempdir, "bam2msa-annotation-phase-#{Process.pid}")
    Dir.mkdir_p(dir)
    path = File.join(dir, "phase.gff3")
    File.write(path, <<-GFF)
    ##gff-version 3
    chr1	src	mRNA	1	10	.	+	.	ID=tx1;Parent=g1
    chr1	src	CDS	1	10	.	+	1	ID=cds1;Parent=tx1
    GFF
    model = GeneAnnotation.load(path, "gff3", {"chr1" => "AATGAAAGGG"})
    cds = model.cds_models[0]
    cds.phase.should eq(1)
    cds.reference_cds.should eq("AATGAAAGGG")
    cds.reference_protein.should eq("MKG")
  ensure
    FileUtils.rm_rf(dir) if dir
  end

  it "splits multiple GFF3 parents before URL decoding" do
    dir = File.join(Dir.tempdir, "bam2msa-annotation-parents-#{Process.pid}")
    Dir.mkdir_p(dir)
    path = File.join(dir, "parents.gff3")
    File.write(path, <<-GFF)
    ##gff-version 3
    chr1	src	gene	1	9	.	+	.	ID=gene1;Name=G
    chr1	src	mRNA	1	9	.	+	.	ID=tx%2C1;Parent=gene1
    chr1	src	mRNA	1	9	.	+	.	ID=tx2;Parent=gene1
    chr1	src	CDS	1	9	.	+	0	ID=cds1;Parent=tx%2C1,tx2
    GFF
    model = GeneAnnotation.load(path, "gff3", {"chr1" => "ATGAAACCC"})
    model.cds_models.size.should eq(2)
    model.cds_models.map(&.transcript_id).sort.should eq(["tx,1", "tx2"])
  ensure
    FileUtils.rm_rf(dir) if dir
  end

  it "rejects non-integer transl_table attributes" do
    dir = File.join(Dir.tempdir, "bam2msa-annotation-table-#{Process.pid}")
    Dir.mkdir_p(dir)
    path = File.join(dir, "table.gff3")
    File.write(path, <<-GFF)
    ##gff-version 3
    chr1	src	mRNA	1	9	.	+	.	ID=tx1;Parent=g1
    chr1	src	CDS	1	9	.	+	0	ID=cds1;Parent=tx1;transl_table=abc
    GFF
    ex = expect_raises(Exception) do
      GeneAnnotation.load(path, "gff3", {"chr1" => "ATGAAACCC"})
    end
    message = ex.message.not_nil!
    message.should contain("#{path}:3:")
    message.should contain("transl_table")
  ensure
    FileUtils.rm_rf(dir) if dir
  end

  it "does not merge GTF CDS records without transcript_id" do
    dir = File.join(Dir.tempdir, "bam2msa-annotation-gtf-fallback-#{Process.pid}")
    Dir.mkdir_p(dir)
    path = File.join(dir, "fallback.gtf")
    File.write(path, <<-GTF)
    chr1	src	CDS	1	6	.	+	0	gene_id "g1";
    chr1	src	CDS	10	12	.	+	0	gene_id "g1";
    GTF
    model = GeneAnnotation.load(path, "gtf", {"chr1" => "ATGAAACCCGGG"})
    model.cds_models.size.should eq(2)
  ensure
    FileUtils.rm_rf(dir) if dir
  end
end
