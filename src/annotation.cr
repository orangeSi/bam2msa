require "./genetic_code"
require "./annotation/gff"
require "./annotation/genbank"

module GeneAnnotation
  record Segment, start : Int32, finish : Int32, phase : Int32

  record RegionFeature,
    contig : String, start : Int32, finish : Int32, strand : Char,
    gene_id : String, gene_name : String, transcript_id : String, feature_type : String

  class CdsModel
    getter contig : String
    getter strand : String
    getter gene_id : String
    getter gene_name : String
    getter transcript_id : String
    getter cds_id : String
    getter segments : Array(Segment)
    getter phase : Int32
    getter transl_table : Int32
    getter reference_cds : String
    getter reference_protein : String

    def initialize(@contig, @strand, @gene_id, @gene_name, @transcript_id, @cds_id,
                   @segments, @phase, @transl_table, reference : String)
      cds = String::Builder.new
      @segments.each do |segment|
        seq = slice_reference(reference, segment)
        if @strand == "-"
          cds << reverse_complement(seq)
        else
          cds << seq
        end
      end
      @reference_cds = cds.to_s
      @reference_protein = GeneticCode.translate(@transl_table, @reference_cds, @phase)
    end

    private def slice_reference(reference : String, segment : Segment) : String
      reference.byte_slice(segment.start - 1, segment.finish - segment.start + 1)
    end

    private def reverse_complement(sequence : String) : String
      out = String::Builder.new
      i = sequence.bytesize - 1
      while i >= 0
        byte = sequence.byte_at(i)
        out << complement(byte).chr
        i -= 1
      end
      out.to_s
    end

    private def complement(byte : UInt8) : UInt8
      case byte
      when 'A'.ord.to_u8 then 'T'.ord.to_u8
      when 'a'.ord.to_u8 then 't'.ord.to_u8
      when 'T'.ord.to_u8, 'U'.ord.to_u8 then 'A'.ord.to_u8
      when 't'.ord.to_u8, 'u'.ord.to_u8 then 'a'.ord.to_u8
      when 'C'.ord.to_u8 then 'G'.ord.to_u8
      when 'c'.ord.to_u8 then 'g'.ord.to_u8
      when 'G'.ord.to_u8 then 'C'.ord.to_u8
      when 'g'.ord.to_u8 then 'c'.ord.to_u8
      else byte
      end
    end
  end

  class Model
    getter cds_models : Array(CdsModel)
    getter regions : Array(RegionFeature)

    def initialize(@cds_models, @regions)
    end

    def cds_overlapping(contig : String, start : Int32, finish : Int32) : Array(CdsModel)
      @cds_models.select do |cds|
        next false unless cds.contig == contig
        cds_min = cds.segments.min_of(&.start)
        cds_max = cds.segments.max_of(&.finish)
        cds_min <= finish && cds_max >= start
      end
    end

    def regions_overlapping(contig : String, start : Int32, finish : Int32) : Array(RegionFeature)
      @regions.select do |feature|
        feature.contig == contig && feature.start <= finish && feature.finish >= start
      end
    end
  end

  def self.load(path : String, format : String, refs : Hash(String, String),
                genetic_code_override : Int32? = nil) : Model
    case format.downcase
    when "gff3" then Gff.parse(path, refs, genetic_code_override, gff3: true)
    when "gtf"  then Gff.parse(path, refs, genetic_code_override, gff3: false)
    when "genbank", "gb", "gbk", "gbff" then Genbank.parse(path, refs, genetic_code_override)
    when "auto"
      format = detect_format(path)
      load(path, format, refs, genetic_code_override)
    else
      raise "error: unsupported annotation format #{format}"
    end
  end

  def self.detect_format(path : String) : String
    saw_locus = false
    saw_features = false
    saw_gff3_header = false
    saw_gff3_attr = false
    saw_gtf = false
    lines = 0

    File.each_line(path) do |line|
      lines += 1
      stripped = line.strip
      saw_locus = true if stripped.starts_with?("LOCUS")
      saw_features = true if stripped.starts_with?("FEATURES")
      saw_gff3_header = true if stripped.starts_with?("##gff-version 3")
      saw_gff3_attr = true if line.includes?("ID=") || line.includes?("Parent=")
      if line.includes?("gene_id \"") || line.includes?("transcript_id \"")
        saw_gtf = true
      end
      break if saw_locus && saw_features
      break if lines >= 1000
    end

    if saw_locus && saw_features
      return "genbank"
    end

    gff3_markers = saw_gff3_header || saw_gff3_attr
    if gff3_markers && saw_gtf
      raise "error: cannot detect annotation format; pass --annotation-format"
    elsif gff3_markers
      return "gff3"
    elsif saw_gtf
      return "gtf"
    end

    case File.extname(path).downcase
    when ".gff3", ".gff"
      "gff3"
    when ".gtf"
      "gtf"
    when ".gb", ".gbk", ".gbff", ".genbank"
      "genbank"
    else
      raise "error: cannot detect annotation format; pass --annotation-format"
    end
  end
end
