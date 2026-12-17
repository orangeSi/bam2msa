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
    GeneticCode.translate(1, "ATGTT").should eq("M")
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
