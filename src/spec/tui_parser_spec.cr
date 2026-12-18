require "spec"
require "../tui_parser"

describe TuiData do
  it "parses format 1 TSV and filters rows" do
    text = [
      "#query_msa\tref_msa\tconsensus_msa\tref_cut_region\tquery_id\tr1_or_r2\tread_strand\tFLAG_in_Bam\tPOS_in_Bam\tMAPQ\tCIGAR\tref_align_start\tref_align_end\tsoftclip_left\tsoftclip_right\tread_align_start\tread_align_end\tread_length",
      "A-CGT\tATCGT\t=D===\tchr1:10-14\tr1\tse\t+\t0\t10\t60\t5M\t10\t14\t0\t0\t1\t5\t5",
      "AGCGT\tATCGT\t=X===\tchr1:10-14\tr2\tread1\t-\t16\t10\t20\t5M\t10\t14\t0\t0\t1\t5\t5",
      "ATCGT\tATCGT\t=====\tchr1:10-14\tr3\tse\t+\t0\t10\t60\t5M\t10\t14\t0\t0\t1\t5\t5",
    ].join("\n")
    data = TuiData.parse_input(text)
    data.format.should eq("format1")
    data.rows.size.should eq(3)
    data.rows[0].is_variant?.should be_true
    data.rows[2].is_variant?.should be_false
    TuiData.filter_rows(data.rows, query_text: "r2").map(&.query_id).should eq(["r2"])
    TuiData.filter_rows(data.rows, strand: "+").map(&.query_id).should eq(["r1", "r3"])
    TuiData.filter_rows(data.rows, only_variant: true).map(&.query_id).should eq(["r1", "r2"])
    TuiData.filter_rows(data.rows, min_mapq: 50).map(&.query_id).should eq(["r1", "r3"])
  end

  it "reconstructs reference alignment for format 2" do
    text = [
      "#seq_type\tid\talignment\tconsensus\tr1_or_r2\tread_strand\tFLAG_in_Bam\tPOS_in_Bam\tMAPQ\tCIGAR\tref_align_start\tref_align_end\tsoftclip_left\tsoftclip_right\tread_align_start\tread_align_end\tread_length",
      "ref\tchr1:10-14\tATCGT\t\t\t\t\t\t\t\t\t\t\t\t\t\t",
      "query\tr1\tA-CGT\t=D===\tse\t+\t0\t10\t60\t5M\t10\t14\t0\t0\t1\t5\t5",
    ].join("\n")
    data = TuiData.parse_input(text)
    data.format.should eq("format2")
    data.rows.size.should eq(1)
    data.rows[0].region.should eq("chr1:10-14")
    data.rows[0].ref_msa.should eq("ATCGT")
    data.rows[0].query_id.should eq("r1")
  end

  it "parses MSA FASTA and annotation TSV" do
    data = TuiData.parse_input(">ref_chr1:1-4\nACGT\n>r1\nA-GT\n>r2\nACGA\n")
    data.format.should eq("msa")
    data.rows[0].region.should eq("chr1:1-4")
    data.rows[0].consensus.should eq("=D==")
    data.rows[1].consensus.should eq("===X")

    notes = TuiData.parse_annotation("record_type\tread_id\tpos\tevent\tgene_name\taa_change\tconsequence\nread_cds\tr1\t\t\tGeneOne\tP1T\tmissense\n")
    notes["r1"].summaries.should eq(["GeneOne: P1T (missense)"])
  end

  it "maps reference coordinates and builds a ruler" do
    row = TuiData::Row.new("r", "ACGGT", "AC-GT", "==I==", "chr1:10-13")
    TuiData.reference_coordinates(row).should eq([10, 11, nil, 12, 13])
    ruler = TuiData.build_ruler(TuiData::Row.new("r", "A" * 30, "A" * 30, "=" * 30, "chr1:10-39"), 0, 25)
    ruler.includes?("10").should be_true
    ruler.includes?("20").should be_true
  end
end
