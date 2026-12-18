require "spec"
require "../highlight"

describe Highlight do
  it "parses coordinate and sequence flags" do
    spec = Highlight::Spec.parse("chr1:10-20,chr1:15-30", "acgtn")
    spec.should_not be_nil
    spec = spec.not_nil!
    spec.regions.size.should eq(2)
    spec.seq.should eq("ACGTN")
    Highlight::Spec.parse("", "").should be_nil
    expect_raises(Exception, /only A, C, G, T, or N/) { Highlight::Spec.parse("", "ACGU") }
  end

  it "builds clipped, merged coordinate intervals" do
    spec = Highlight::Spec.parse("chr1:10-20,chr1:15-30,chr2:1-10", "").not_nil!
    mask = Highlight.build_mask(Region.parse("chr1:15-40"), "A" * 100, spec)
    mask.intervals.should eq([Highlight::Interval.new(15, 30)])
    mask.covers?(14).should be_false
    mask.covers?(15).should be_true
    mask.covers?(30).should be_true
    mask.covers?(31).should be_false
    mask = Highlight.build_mask(Region.parse("chr1:25-50"), "A" * 100, spec)
    mask.intervals.should eq([Highlight::Interval.new(25, 30)])
  end

  it "finds overlapping reference-sequence matches only inside the region" do
    ref = "AAAAACCCCCAAAAA"
    spec = Highlight::Spec.parse("", "AAA").not_nil!
    mask = Highlight.build_mask(Region.parse("chr1:3-8"), ref, spec)
    mask.intervals.should eq([Highlight::Interval.new(3, 5)])
    mask = Highlight.build_mask(Region.parse("chr1:1-8"), ref, spec)
    mask.intervals.should eq([Highlight::Interval.new(1, 5)])
  end

  it "does not match across a region boundary and handles N literally" do
    ref = "AAAANNNNN"
    spec = Highlight::Spec.parse("", "AAA").not_nil!
    mask = Highlight.build_mask(Region.parse("chr1:2-5"), ref, spec)
    mask.intervals.should eq([Highlight::Interval.new(2, 4)])
    mask = Highlight.build_mask(Region.parse("chr1:1-2"), ref, spec)
    mask.empty?.should be_true

    n_spec = Highlight::Spec.parse("", "N").not_nil!
    n_mask = Highlight.build_mask(Region.parse("chr1:4-7"), ref, n_spec)
    n_mask.intervals.should eq([Highlight::Interval.new(5, 7)])
  end

  it "rejects out-of-range coordinate annotations on loaded references" do
    spec = Highlight::Spec.parse("chr1:1-101", "").not_nil!
    expect_raises(Exception, /exceeds chr1 length 100/) do
      Highlight.validate_regions(spec, {"chr1" => "A" * 100})
    end
    Highlight.validate_regions(spec, {"chr2" => "A" * 100})
  end
end
