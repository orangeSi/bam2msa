require "spec"
require "../cigar"

describe Cigar do
  it "parses hard clips without consuming query or reference" do
    c = Cigar.new("10H29M10H")
    c.ref_span.should eq(29)
    c.query_span.should eq(29)
    c.head_soft_clip.should eq(0)
    c.tail_soft_clip.should eq(0)
  end

  it "parses padding without consuming query or reference" do
    c = Cigar.new("14M1P15M")
    c.ref_span.should eq(29)
    c.query_span.should eq(29)
  end

  it "tracks terminal soft clips and internal indels" do
    c = Cigar.new("5S10M3I2D5S")
    c.ref_span.should eq(12)
    c.query_span.should eq(23)
    c.head_soft_clip.should eq(5)
    c.tail_soft_clip.should eq(5)
  end

  it "tracks hard clips separately from soft clips" do
    c = Cigar.new("3H2S10M2S3H")
    c.head_hard_clip.should eq(3)
    c.tail_hard_clip.should eq(3)
    c.head_soft_clip.should eq(2)
    c.tail_soft_clip.should eq(2)
  end

  it "computes the reference end" do
    Cigar.new("29M").ref_end(15).should eq(43)
  end

  it "rejects unsupported operations" do
    expect_raises(Exception, /unsupported operation/) { Cigar.new("10M2B") }
  end

  it "rejects zero-length operations" do
    expect_raises(Exception, /zero length/) { Cigar.new("0M") }
  end
end
