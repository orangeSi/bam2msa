require "spec"
require "../global_msa"

private def render(builder : GlobalMsa::Builder, region = "chr1:1-4") : String
  io = IO::Memory.new
  builder.to_fasta(region, io)
  io.to_s
end

describe GlobalMsa::Builder do
  it "emits a reference-only MSA" do
    builder = GlobalMsa::Builder.new("ACGT", '-')
    render(builder).should eq(">ref_chr1:1-4\nACGT\n")
  end

  it "keeps point mutations and deletions" do
    builder = GlobalMsa::Builder.new("ACGT", '-')
    builder.add("r1", "ACGT", "ATGT", '~', 's')
    builder.add("r2", "ACGT", "A-GT", '~', 's')
    render(builder).should eq(
      ">ref_chr1:1-4\nACGT\n>r1\nATGT\n>r2\nA-GT\n"
    )
  end

  it "aligns insertions at one site and pads shorter rows" do
    builder = GlobalMsa::Builder.new("ACGT", '-')
    builder.add("r1", "AC--GT", "ACGGGT", '~', 's')
    builder.add("r2", "ACGT", "ACGT", '~', 's')
    builder.add("r3", "A-CGT", "ATCGT", '~', 's')
    render(builder).should eq(
      ">ref_chr1:1-4\nA-C--GT\n>r1\nA-CGGGT\n>r2\nA-C--GT\n>r3\nATC--GT\n"
    )
  end

  it "aligns insertions at the start and end" do
    builder = GlobalMsa::Builder.new("ACGT", '-')
    builder.add("start", "-ACGT", "TACGT", '~', 's')
    builder.add("end", "ACGT-", "ACGTA", '~', 's')
    render(builder).should eq(
      ">ref_chr1:1-4\n-ACGT-\n>start\nTACGT-\n>end\n-ACGTA\n"
    )
  end

  it "converts boundary and softclip characters to gaps" do
    builder = GlobalMsa::Builder.new("ACGT", '-')
    builder.add("r1", "ACGT", "A~GT", '~', 's')
    builder.add("r2", "ACGT", "AsGT", '~', 's')
    render(builder).should eq(
      ">ref_chr1:1-4\nACGT\n>r1\nA-GT\n>r2\nA-GT\n"
    )
  end

  it "rejects a non-positive FASTA wrap width" do
    builder = GlobalMsa::Builder.new("ACGT", '-')
    [-1, 0].each do |width|
      io = IO::Memory.new
      expect_raises(Exception, "error: MSA FASTA wrap width must be positive") do
        builder.to_fasta("chr1:1-4", io, width)
      end
      io.to_s.should eq("")
    end
  end

  it "wraps FASTA sequence lines at 80 characters" do
    reference = "A" * 81
    builder = GlobalMsa::Builder.new(reference, '-')
    builder.add("r1", reference, reference, '~', 's')
    render(builder, "chr1:1-81").should eq(
      ">ref_chr1:1-81\n#{"A" * 80}\nA\n>r1\n#{"A" * 80}\nA\n"
    )
  end
end
