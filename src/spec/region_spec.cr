require "spec"
require "../region"

describe Region do
  it "parses a normal region" do
    r = Region.parse("chr1:15-43")
    r.ref.should eq("chr1")
    r.start.should eq(15)
    r.end.should eq(43)
    r.length.should eq(29)
    r.to_s.should eq("chr1:15-43")
  end

  it "normalizes reversed coordinates" do
    r = Region.parse("chr1:43-15")
    r.start.should eq(15)
    r.end.should eq(43)
  end

  it "rejects zero-based starts" do
    expect_raises(Exception, /start must be >= 1/) { Region.parse("chr1:0-10") }
  end

  it "rejects malformed regions" do
    expect_raises(Exception, /not support region/) { Region.parse("chr1:all") }
  end

  it "rejects an empty region list" do
    expect_raises(Exception, /no valid region/) { Region.parse_regions(" , ") }
  end

  it "parses a comma-separated list and trims whitespace" do
    regions = Region.parse_regions("chr1:1-2, chr1:3-4")
    regions.size.should eq(2)
    regions[1].to_s.should eq("chr1:3-4")
  end
end
