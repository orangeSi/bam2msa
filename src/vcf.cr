require "./cigar"
require "./region"

module Vcf
  record Variant, chrom : String, pos : Int32, ref : String, alt : String,
    event : String, read_id : String, strand : String, mapq : Int32, cigar : String,
    anchor_side : String

  def self.escape_info(value : String) : String
    value
      .gsub("%", "%25")
      .gsub(";", "%3B")
      .gsub("=", "%3D")
      .gsub(",", "%2C")
      .gsub(" ", "%20")
      .gsub("\t", "%09")
  end

  class Writer
    def initialize(path : String, refs : Hash(String, String), regions : Array(Region))
      @path = path
      @tmp_path = "#{path}.tmp.#{Process.pid}"
      @io = File.open(@tmp_path, "w")
      begin
        write_header(refs, regions)
      rescue ex
        abort
        raise ex
      end
    end

    def write(variant : Variant) : Nil
      info = "READ_ID=#{Vcf.escape_info(variant.read_id)}" \
             ";EVENT=#{variant.event}" \
             ";STRAND=#{variant.strand}" \
             ";MAPQ=#{variant.mapq}" \
             ";CIGAR=#{Vcf.escape_info(variant.cigar)}"
      @io.puts [
        variant.chrom,
        variant.pos.to_s,
        ".",
        variant.ref,
        variant.alt,
        ".",
        "PASS",
        info,
      ].join('\t')
    end

    def finish : Nil
      @io.close unless @io.closed?
      File.rename(@tmp_path, @path)
    end

    def abort : Nil
      @io.close unless @io.closed?
      File.delete(@tmp_path) if File.exists?(@tmp_path)
    end

    private def write_header(refs : Hash(String, String), regions : Array(Region)) : Nil
      @io.puts "##fileformat=VCFv4.2"
      @io.puts "##source=bam2msa"
      regions.map(&.ref).uniq.each do |ref_name|
        reference = refs[ref_name]?
        next if reference.nil?
        @io.puts "##contig=<ID=#{ref_name},length=#{reference.size}>"
      end
      @io.puts "##INFO=<ID=READ_ID,Number=1,Type=String,Description=\"Query read identifier\">"
      @io.puts "##INFO=<ID=EVENT,Number=1,Type=String,Description=\"Variant event type (SNP, INS, DEL)\">"
      @io.puts "##INFO=<ID=STRAND,Number=1,Type=String,Description=\"Read strand\">"
      @io.puts "##INFO=<ID=MAPQ,Number=1,Type=Integer,Description=\"Mapping quality\">"
      @io.puts "##INFO=<ID=CIGAR,Number=1,Type=String,Description=\"Read CIGAR\">"
      @io.puts "##FILTER=<ID=PASS,Description=\"All filters passed\">"
      @io.puts "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
    end
  end

  def self.extract(
    cigar : Cigar,
    query_seq : String,
    ref_seq : String,
    pos : Int32,
    region : Region,
    rflag : Int32,
    mapq : Int32,
    read_id : String,
    raw_cigar : String,
  ) : Array(Variant)
    variants = [] of Variant
    strand = (rflag & 16) != 0 ? "-" : "+"
    ref_pos = pos - 1
    query_pos = 0

    cigar.ops.each do |op|
      len = op.length
      case op.op
      when 'M', '=', 'X'
        len.times do |offset|
          ref_idx = ref_pos + offset
          query_idx = query_pos + offset
          ref_base = ref_seq.byte_at(ref_idx).unsafe_chr
          query_base = query_seq.byte_at(query_idx).unsafe_chr
          if ref_base != query_base && ref_idx >= region.start - 1 && ref_idx <= region.end - 1
            variants << Variant.new(
              region.ref, ref_idx + 1, ref_base.to_s, query_base.to_s,
              "SNP", read_id, strand, mapq, raw_cigar, "none"
            )
          end
        end
        ref_pos += len
        query_pos += len
      when 'I'
        inserted = query_seq.byte_slice(query_pos, len)
        if ref_pos > 0
          anchor_pos = ref_pos
          if anchor_pos >= region.start && anchor_pos <= region.end
            anchor = ref_seq.byte_at(ref_pos - 1).unsafe_chr.to_s
            variants << Variant.new(
              region.ref, anchor_pos, anchor, anchor + inserted,
              "INS", read_id, strand, mapq, raw_cigar, "left"
            )
          end
        elsif region.start == 1
          anchor = ref_seq.byte_at(0).unsafe_chr.to_s
          variants << Variant.new(
            region.ref, 1, anchor, inserted + anchor,
            "INS", read_id, strand, mapq, raw_cigar, "right"
          )
        end
        query_pos += len
      when 'D'
        del_start = ref_pos
        del_end = ref_pos + len - 1
        if del_start <= region.end - 1 && del_end >= region.start - 1
          deleted = ref_seq.byte_slice(ref_pos, len)
          if ref_pos > 0
            anchor = ref_seq.byte_at(ref_pos - 1).unsafe_chr.to_s
            variants << Variant.new(
              region.ref, ref_pos, anchor + deleted, anchor,
              "DEL", read_id, strand, mapq, raw_cigar, "left"
            )
          elsif ref_pos + len < ref_seq.size
            right = ref_seq.byte_at(ref_pos + len).unsafe_chr.to_s
            variants << Variant.new(
              region.ref, 1, deleted + right, right,
              "DEL", read_id, strand, mapq, raw_cigar, "right"
            )
          end
        end
        ref_pos += len
      when 'N'
        ref_pos += len
      when 'S'
        query_pos += len
      when 'H', 'P'
      end
    end

    variants
  end
end
