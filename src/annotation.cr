require "./genetic_code"
require "./annotation/gff"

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
    when "auto" then raise "error: annotation format auto-detection requires Task 3"
    else             raise "error: unsupported annotation format #{format}"
    end
  end
end
