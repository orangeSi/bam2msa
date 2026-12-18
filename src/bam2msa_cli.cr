require "colorize"
require "admiral"
require "./readfasta"
require "./region"
require "./cigar"
require "./global_msa"
require "./vcf"
require "./annotation"
require "./variant_annotation"
require "./highlight"
require "./tui_parser"
require "./tui_view"

MISMATCH_COLOR  = :red
DELETION_COLOR  = :blue
INSERTION_COLOR = :magenta

class Bam2Msa < Admiral::Command
  define_argument ref,
    description: "ref fasta file",
    required: true
  define_argument bam,
    description: "bam alignemnt file or STDIN ",
    required: true
  define_argument regions : String,
    description: "display read and ref msa alignment in these regions, example: chr1:1000-1200,chr2:2000-2300",
    required: true
  define_flag primary_only : Int32,
    default: 1_i32,
    description: "only for primary alignment. 0 mean all alingment, 1 is only primary alignment"
  define_flag span_whole_region_read_only : Int32,
    default: 0_i32,
    description: "only for read which span the whole region. 0 mean all read which overlap with the region, 1 mean is read which span the whole region"
  define_flag gap_char : String,
    default: "-",
    description: "character for internal deletion and ref-side insertion gaps"
  define_flag boundary_char : String,
    default: "~",
    description: "single character for reference positions outside the read alignment"
  define_flag softclip_char : String,
    default: "s",
    description: "single character for terminal soft clips"
  define_flag measure_run_time : Int32,
    default: 0_i32,
    description: "measure the run time of code"
  define_flag colorize_snp_indel : Int32,
    default: 0_i32,
    description: "colorize SNP (red), deletion (blue), and insertion (magenta); 1 forces ANSI colors even through pipes/cut; 0 disables"
  define_flag output_format : Int32,
    default: 1_i32,
    description: "1 -> query_msa,ref_msa,consensus_msa,ref_cut_region,query_id,r1_or_r2,read_strand,FLAG_in_Bam,POS_in_Bam,MAPQ,CIGAR; 2 -> seq_type,id,alignment,consensus,r1_or_r2,read_strand,FLAG_in_Bam,POS_in_Bam,MAPQ,CIGAR"
  define_flag msa : Bool,
    default: false,
    description: "emit one aligned FASTA MSA per region instead of pairwise TSV"
  define_flag tui : Bool,
    default: false,
    description: "open interactive TUI instead of printing pairwise/MSA output"
  define_flag highlight_ref : String,
    default: "",
    description: "highlight reference coordinate intervals, e.g. chr1:100-200,chr1:150-160"
  define_flag highlight_ref_seq : String,
    default: "",
    description: "highlight exact reference-sequence occurrences (A/C/G/T/N) inside the region"
  define_flag vcf : String,
    default: "",
    description: "write per-read SNP/insertion/deletion records to this VCF file; stdout output is unchanged"
  define_flag annotation : String,
    default: "",
    description: "GFF3, GTF, or GenBank annotation input"
  define_flag annotation_out : String,
    default: "",
    description: "write per-read variant annotation TSV to this file"
  define_flag annotation_format : String,
    default: "auto",
    description: "annotation format: auto, gff3, gtf, or genbank"
  define_flag genetic_code : Int32,
    default: 0_i32,
    description: "override NCBI genetic code table; 0 uses annotation or table 1"
  define_help description: "convert bam to msa format for alignment file"
  define_version "0.10.0"

  def run
    STDOUT.flush_on_newline = false
    at_exit { STDOUT.flush }

    if ARGV.size == 0
      puts "Contact: ilikeorangeapple@gmail.com or go to https://github.com/orangeSi/bam2msa/issues"
      Bam2Msa.run "--help"
    end

    regions = Region.parse_regions(arguments.regions)
    bam_arg = arguments.bam
    if bam_arg.nil? || bam_arg == "-"
      raise "error: please use STDIN instead of -"
    end
    bam = bam_arg

    if bam == "STDIN" && regions.size > 1
      raise "error: STDIN supports only one region; use a BAM file for multiple regions"
    end

    tui_mode = flags.tui
    TuiView.ensure_interactive if tui_mode
    highlight_spec = Highlight::Spec.parse(flags.highlight_ref, flags.highlight_ref_seq)
    highlight_enabled = !highlight_spec.nil?

    if flags.output_format != 1 && flags.output_format != 2
      raise "error: --output-format only support 1 or 2 instead of #{flags.output_format}"
    end
    gap_char = validate_char("--gap-char", flags.gap_char)
    boundary_char = validate_char("--boundary-char", flags.boundary_char)
    softclip_char = validate_char("--softclip-char", flags.softclip_char)
    effective_colorize = tui_mode ? 0 : flags.colorize_snp_indel
    Colorize.enabled = !tui_mode && (effective_colorize > 0 || highlight_enabled)
    vcf_path = flags.vcf
    if vcf_path == "-"
      raise "error: --vcf requires a file path, not -"
    end
    unless vcf_path.empty?
      vcf_abs = File.expand_path(vcf_path)
      if bam != "STDIN" && vcf_abs == File.expand_path(bam)
        raise "error: --vcf path must not overwrite the BAM/CRAM input"
      end
      if vcf_abs == File.expand_path(arguments.ref)
        raise "error: --vcf path must not overwrite the reference FASTA"
      end
    end

    annotation_path = flags.annotation
    annotation_out = flags.annotation_out
    if !annotation_path.empty? && annotation_out.empty? && !tui_mode
      raise "error: --annotation and --annotation-out must be provided together"
    end
    if annotation_path.empty? && !annotation_out.empty?
      raise "error: --annotation and --annotation-out must be provided together"
    end
    annotation_enabled = !annotation_path.empty?
    annotation_format = flags.annotation_format.downcase
    unless ["auto", "gff3", "gtf", "genbank"].includes?(annotation_format)
      raise "error: --annotation-format must be auto, gff3, gtf, or genbank"
    end
    if annotation_path == "-"
      raise "error: --annotation requires a file path, not -"
    end
    if annotation_out == "-"
      raise "error: --annotation-out requires a file path, not -"
    end
    genetic_code = flags.genetic_code
    if genetic_code != 0
      GeneticCode.validate!(genetic_code)
    end
    genetic_code_override = genetic_code == 0 ? nil : genetic_code
    if annotation_enabled
      annotation_out_abs = annotation_out.empty? ? nil : File.expand_path(annotation_out)
      if out_abs = annotation_out_abs
        if bam != "STDIN" && out_abs == File.expand_path(bam)
          raise "error: --annotation-out path must not overwrite the BAM/CRAM input"
        end
        if out_abs == File.expand_path(arguments.ref)
          raise "error: --annotation-out path must not overwrite the reference FASTA"
        end
        if out_abs == File.expand_path(annotation_path)
          raise "error: --annotation-out path must not overwrite the annotation input"
        end
      end
      unless vcf_path.empty?
        vcf_abs = File.expand_path(vcf_path)
        if vcf_abs == File.expand_path(annotation_path)
          raise "error: --vcf path must not overwrite the annotation input"
        end
        if out_abs && out_abs == vcf_abs
          raise "error: --annotation-out path must not overwrite the --vcf output path"
        end
      end
    end

    ref_names = regions.map(&.ref).uniq
    t0 = Time.monotonic
    ref = read_fasta(arguments.ref, chrs: ref_names)
    validate_regions(regions, ref)
    if spec = highlight_spec
      Highlight.validate_regions(spec, ref)
    end
    validate_bam_reference(bam, ref, regions)
    if flags.measure_run_time >= 1
      STDERR.puts "## read_fasta cost #{Time.monotonic - t0}"
    end
    annotation_model = nil.as(GeneAnnotation::Model?)
    if annotation_enabled
      annotation_model = GeneAnnotation.load(annotation_path, annotation_format, ref, genetic_code_override)
    end
    annotator = nil.as(VariantAnnotation::Annotator?)
    if model = annotation_model
      annotator = VariantAnnotation::Annotator.new(model, genetic_code_override)
    end

    vcf_writer = nil.as(Vcf::Writer?)
    annotation_writer = nil.as(VariantAnnotation::Writer?)
    tui_rows = tui_mode ? [] of TuiData::Row : nil
    tui_annotations = tui_mode ? {} of String => TuiData::ReadAnnotation : nil
    tui_highlight_masks = tui_mode && highlight_enabled ? {} of String => Highlight::Mask : nil
    t1 = Time.monotonic
    begin
      unless vcf_path.empty?
        vcf_writer = Vcf::Writer.new(vcf_path, ref, regions)
      end
      if annotation_enabled && !annotation_out.empty?
        annotation_writer = VariantAnnotation::Writer.new(annotation_out)
      end
      regions.each do |region|
        region_mask = if spec = highlight_spec
                        reference = ref[region.ref]?
                        raise "error: ref id #{region.ref} is missing from reference" if reference.nil?
                        Highlight.build_mask(region, reference, spec)
                      else
                        nil
                      end
        if masks = tui_highlight_masks
          masks[region.to_s] = region_mask.not_nil!
        end
        convert_bam2msa(
          bam,
          ref,
          arguments.ref,
          flags.primary_only,
          region,
          flags.span_whole_region_read_only,
          gap_char,
          boundary_char,
          softclip_char,
          effective_colorize,
          flags.output_format,
          flags.msa,
          vcf_writer,
          annotator,
          annotation_writer,
          tui_rows,
          tui_annotations,
          region_mask,
          highlight_enabled
        )
      end
      if writer = vcf_writer
        writer.finish
      end
      if writer = annotation_writer
        writer.finish
      end
    rescue ex
      if writer = annotation_writer
        writer.abort
      end
      if writer = vcf_writer
        writer.abort
      end
      raise ex
    end
    if flags.measure_run_time >= 1
      STDERR.puts "## convert_bam2msa cost #{Time.monotonic - t1}"
    end
    if tui_mode
      rows = tui_rows || [] of TuiData::Row
      notes = tui_annotations || {} of String => TuiData::ReadAnnotation
      masks = tui_highlight_masks || {} of String => Highlight::Mask
      TuiView.run(TuiData::Data.new(rows, "inline"), notes, use_color: true, highlight_masks: masks)
    end
  end

  private def validate_regions(regions : Array(Region), ref : Hash(String, String))
    regions.each do |region|
      seq = ref[region.ref]?
      raise "error: ref id #{region.ref} in --regions is not exists in #{arguments.ref}" if seq.nil?
      if region.end > seq.size
        raise "error: ref #{region.ref} total size #{seq.size}bp, but region end is #{region.end} in --regions"
      end
    end
  end

  private def validate_bam_reference(bam : String, ref : Hash(String, String), regions : Array(Region))
    return if bam == "STDIN"
    raise "error: cann't find samtools in $PATH" unless Process.find_executable("samtools")

    sq = {} of String => Int32
    Process.run("samtools", ["view", "-H", bam], output: Process::Redirect::Pipe, error: Process::Redirect::Inherit) do |proc|
      while line = proc.output.gets
        next unless line.starts_with?("@SQ")
        sn = nil
        ln = nil
        line.split('\t').each do |field|
          if field.starts_with?("SN:")
            sn = field[3..]
          elsif field.starts_with?("LN:")
            ln = field[3..].to_i32
          end
        end
        if sn && ln
          sq[sn] = ln
        end
      end
    end
    unless $?.success?
      raise "error: samtools view -H failed for #{bam}"
    end

    regions.map(&.ref).uniq.each do |ref_name|
      bam_len = sq[ref_name]?
      raise "error: BAM header does not contain reference #{ref_name}" if bam_len.nil?
      fasta_len = ref[ref_name].size
      if bam_len != fasta_len
        raise "error: BAM reference #{ref_name} length #{bam_len} != FASTA length #{fasta_len}"
      end
    end
  end

  private def validate_char(name : String, value : String) : Char
    raise "error: #{name} must be a single ASCII character" if value.bytesize != 1
    char = value[0]
    raise "error: #{name} must not be whitespace or a control character" if char.whitespace? || char.ord < 32
    if {"A", "C", "G", "T", "N"}.includes?(char.to_s.upcase)
      raise "error: #{name} must not be a DNA base character"
    end
    char
  end

  private def convert_bam2msa(
    bam : String,
    ref : Hash(String, String),
    ref_path : String,
    primary_only : Int32,
    region : Region,
    span_whole_region_read_only : Int32,
    gap_char : Char,
    boundary_char : Char,
    softclip_char : Char,
    colorize_snp_indel : Int32,
    output_format : Int32,
    msa_mode : Bool,
    vcf_writer : Vcf::Writer?,
    annotator : VariantAnnotation::Annotator?,
    annotation_writer : VariantAnnotation::Writer?,
    tui_rows : Array(TuiData::Row)?,
    tui_annotations : Hash(String, TuiData::ReadAnnotation)?,
    region_mask : Highlight::Mask?,
    highlight_enabled : Bool,
  )
    first_row = true
    msa_builder = if msa_mode
                    reference = ref[region.ref]?
                    raise "error: ref id #{region.ref} is missing from reference" if reference.nil?
                    GlobalMsa::Builder.new(reference.byte_slice(region.start - 1, region.length), gap_char)
                  else
                    nil
                  end

    if bam != "STDIN"
      raise "error: cann't find samtools in $PATH" unless Process.find_executable("samtools")

      index = find_index(bam)
      if index.nil?
        raise "error: no BAM/CRAM index found for #{bam}; expected #{bam}.bai, #{bam}.csi, or #{bam}.crai"
      end

      args = ["view"]
      if bam.ends_with?(".cram")
        args << "-T" << ref_path
      end
      args << bam << region.to_s

      print_header(colorize_snp_indel, output_format, highlight_enabled) unless msa_mode || tui_rows
      Process.run("samtools", args, output: Process::Redirect::Pipe, error: Process::Redirect::Inherit) do |proc|
        while line = proc.output.gets
          first_row = process_sam_line(
            line,
            msa_builder,
            primary_only,
            ref,
            region,
            span_whole_region_read_only,
            gap_char,
            boundary_char,
            softclip_char,
            colorize_snp_indel,
            output_format,
            first_row,
            vcf_writer,
            annotator,
            annotation_writer,
            tui_rows,
            tui_annotations,
            region_mask
          )
        end
      end
      unless $?.success?
        raise "error: samtools view failed for #{bam} #{region}"
      end
    else
      print_header(colorize_snp_indel, output_format, highlight_enabled) unless msa_mode || tui_rows
      STDIN.each_line do |line|
        next if line.starts_with?("@")
        first_row = process_sam_line(
          line,
          msa_builder,
          primary_only,
          ref,
          region,
          span_whole_region_read_only,
          gap_char,
          boundary_char,
          softclip_char,
          colorize_snp_indel,
          output_format,
          first_row,
          vcf_writer,
          annotator,
          annotation_writer,
          tui_rows,
          tui_annotations,
          region_mask
        )
      end
    end

    if builder = msa_builder
      builder.to_fasta(region.to_s, STDOUT) if tui_rows.nil?
    end
  end

  private def process_sam_line(
    line : String,
    msa_builder : GlobalMsa::Builder?,
    primary_only : Int32,
    ref : Hash(String, String),
    region : Region,
    span_whole_region_read_only : Int32,
    gap_char : Char,
    boundary_char : Char,
    softclip_char : Char,
    colorize_snp_indel : Int32,
    output_format : Int32,
    first_row : Bool,
    vcf_writer : Vcf::Writer?,
    annotator : VariantAnnotation::Annotator?,
    annotation_writer : VariantAnnotation::Writer?,
    tui_rows : Array(TuiData::Row)?,
    tui_annotations : Hash(String, TuiData::ReadAnnotation)?,
    region_mask : Highlight::Mask?,
  ) : Bool
    if builder = msa_builder
      collect_msa_line(
        builder,
        line,
        primary_only,
        ref,
        region,
        span_whole_region_read_only,
        gap_char,
        boundary_char,
        softclip_char,
        vcf_writer,
        annotator,
        annotation_writer,
        tui_rows,
        tui_annotations,
        region_mask
      )
      return first_row
    end

    process_oneline_of_bam(
      line,
      primary_only,
      ref,
      region,
      span_whole_region_read_only,
      gap_char,
      boundary_char,
      softclip_char,
      colorize_snp_indel,
      output_format,
      first_row,
      vcf_writer,
      annotator,
      annotation_writer,
      tui_rows,
      tui_annotations,
      region_mask
    )
  end

  private def collect_msa_line(
    builder : GlobalMsa::Builder,
    line : String,
    primary_only : Int32,
    ref : Hash(String, String),
    region : Region,
    span_whole_region_read_only : Int32,
    gap_char : Char,
    boundary_char : Char,
    softclip_char : Char,
    vcf_writer : Vcf::Writer?,
    annotator : VariantAnnotation::Annotator?,
    annotation_writer : VariantAnnotation::Writer?,
    tui_rows : Array(TuiData::Row)?,
    tui_annotations : Hash(String, TuiData::ReadAnnotation)?,
    region_mask : Highlight::Mask?,
  ) : Nil
    msa = bam2msa_oneline(
      line,
      primary_only,
      ref,
      region,
      span_whole_region_read_only,
      gap_char,
      boundary_char,
      softclip_char,
      0,
      true,
      vcf_writer,
      annotator,
      annotation_writer,
      tui_annotations,
      nil
    )
    return if msa.nil?
    if rows = tui_rows
      append_tui_row(rows, msa)
    end
    builder.add(msa.query, msa.ref_msa, msa.query_msa, boundary_char, softclip_char)
  end

  private def find_index(bam : String) : String?
    candidates = ["#{bam}.bai", "#{bam}.csi", "#{bam}.crai"]
    if bam.ends_with?(".bam")
      base = bam[0...-4]
      candidates << "#{base}.bai" << "#{base}.csi"
    elsif bam.ends_with?(".cram")
      base = bam[0...-5]
      candidates << "#{base}.crai"
    end
    candidates.find { |path| File.exists?(path) }
  end

  private def print_header(colorize_snp_indel : Int32, output_format : Int32, highlight_enabled : Bool = false)
    if output_format == 1
      puts "#query_msa\tref_msa\tconsensus_msa\tref_cut_region\tquery_id\tr1_or_r2\tread_strand\tFLAG_in_Bam\tPOS_in_Bam\tMAPQ\tCIGAR\tref_align_start\tref_align_end\tsoftclip_left\tsoftclip_right\tread_align_start\tread_align_end\tread_length"
    else
      alignment_title = if colorize_snp_indel == 0
                          "alignment"
                        else
                          "alignment(" + "Red".colorize.back(MISMATCH_COLOR).to_s + "->mismatch; " + "Blue".colorize.back(DELETION_COLOR).to_s + "->deletion; " + "Green".colorize.back(INSERTION_COLOR).to_s + "->insertion)"
                        end
      alignment_title += " Yellow->ref-highlight" if highlight_enabled
      puts "#seq_type\tid\t#{alignment_title}\tconsensus\tr1_or_r2\tread_strand\tFLAG_in_Bam\tPOS_in_Bam\tMAPQ\tCIGAR\tref_align_start\tref_align_end\tsoftclip_left\tsoftclip_right\tread_align_start\tread_align_end\tread_length"
    end
  end

  private def process_oneline_of_bam(line : String, primary_only : Int32, ref : Hash(String, String), region : Region, span_whole_region_read_only : Int32, gap_char : Char, boundary_char : Char, softclip_char : Char, colorize_snp_indel : Int32, output_format : Int32, first_row : Bool, vcf_writer : Vcf::Writer? = nil, annotator : VariantAnnotation::Annotator? = nil, annotation_writer : VariantAnnotation::Writer? = nil, tui_rows : Array(TuiData::Row)? = nil, tui_annotations : Hash(String, TuiData::ReadAnnotation)? = nil, region_mask : Highlight::Mask? = nil) : Bool
    return first_row if line.empty?
    msa = bam2msa_oneline(
      line,
      primary_only,
      ref,
      region,
      span_whole_region_read_only,
      gap_char,
      boundary_char,
      softclip_char,
      colorize_snp_indel,
      false,
      vcf_writer,
      annotator,
      annotation_writer,
      tui_annotations,
      region_mask
    )
    return first_row if msa.nil?

    if rows = tui_rows
      append_tui_row(rows, msa)
      return first_row
    end

    if output_format == 1
      puts "#{msa.query_msa_color}\t#{msa.ref_msa_color}\t#{msa.consensus}\t#{msa.ref}:#{msa.ref_region}\t#{msa.query}\t#{msa.r1_or_r2}\t#{msa.strand}\t#{msa.flag}\t#{msa.pos}\t#{msa.mapq}\t#{msa.cigar}\t#{msa.ref_align_start}\t#{msa.ref_align_end}\t#{msa.softclip_left}\t#{msa.softclip_right}\t#{msa.read_align_start}\t#{msa.read_align_end}\t#{msa.read_length}"
    else
      if first_row
        ref_sequence = msa.ref_msa.gsub(msa.gap_char.to_s, "")
        ref_sequence = colorize_format2_ref(ref_sequence, region.start, region_mask, colorize_snp_indel)
        ref_fields = ["ref", "#{msa.ref}:#{msa.ref_region}", ref_sequence] + [""] * 14
        if colorize_snp_indel == 0
          puts ref_fields.join("\t")
        else
          colored = ref_fields.map_with_index do |field, index|
            if index < 2 && !field.empty?
              field.colorize(:green).to_s
            else
              field
            end
          end
          puts colored.join("\t")
        end
      end
      puts "query\t#{msa.query}\t#{msa.query_msa_color}\t#{msa.consensus}\t#{msa.r1_or_r2}\t#{msa.strand}\t#{msa.flag}\t#{msa.pos}\t#{msa.mapq}\t#{msa.cigar}\t#{msa.ref_align_start}\t#{msa.ref_align_end}\t#{msa.softclip_left}\t#{msa.softclip_right}\t#{msa.read_align_start}\t#{msa.read_align_end}\t#{msa.read_length}"
    end

    false
  end

  private def bam2msa_oneline(line : String, primary_only : Int32, ref : Hash(String, String), region : Region, span_whole_region_read_only : Int32, gap_char : Char, boundary_char : Char, softclip_char : Char, colorize_snp_indel : Int32, include_terminal_insertion : Bool = false, vcf_writer : Vcf::Writer? = nil, annotator : VariantAnnotation::Annotator? = nil, annotation_writer : VariantAnnotation::Writer? = nil, tui_annotations : Hash(String, TuiData::ReadAnnotation)? = nil, region_mask : Highlight::Mask? = nil) : MSA?
    arr = line.split('\t')
    return nil if arr.size < 11

    rflag = arr[1].to_i32
    ref_id = arr[2]
    return nil unless ref_id == region.ref
    return nil if primary_only >= 1 && (rflag & 2304) > 0
    return nil if (rflag & 4) > 0

    query_id = arr[0]
    pos = arr[3].to_i32
    mapq = arr[4].to_i32
    raw_cigar = arr[5]
    query_seq = arr[9].upcase
    return nil if query_seq == "*"
    return nil if pos < 1

    cigar = Cigar.new(raw_cigar)
    ref_align_end = cigar.ref_end(pos)
    return nil if ref_align_end < region.start || pos > region.end
    return nil if span_whole_region_read_only >= 1 && (pos > region.start || ref_align_end < region.end)
    return nil if cigar.ref_span == 0

    ref_seq = ref[region.ref]?
    raise "error: ref id #{ref_id} in the bam is not exists in the ref file" if ref_seq.nil?
    if ref_align_end > ref_seq.size
      raise "error: read #{query_id} alignment ends at #{ref_align_end}, beyond reference #{ref_id} length #{ref_seq.size}"
    end
    if cigar.query_span != query_seq.size
      raise "error: CIGAR query length #{cigar.query_span} != SEQ length #{query_seq.size} for read #{query_id}"
    end

    ref_pos = pos - 1
    query_pos = 0
    ref_builder = String::Builder.new
    query_builder = String::Builder.new

    ops = cigar.ops
    first_non_h = 0
    while first_non_h < ops.size && ops[first_non_h].op == 'H'
      first_non_h += 1
    end
    leading_soft = (first_non_h < ops.size && ops[first_non_h].op == 'S') ? first_non_h : -1

    last_non_h = ops.size - 1
    while last_non_h >= 0 && ops[last_non_h].op == 'H'
      last_non_h -= 1
    end
    trailing_soft = (last_non_h >= 0 && ops[last_non_h].op == 'S') ? last_non_h : -1

    ops.each_with_index do |op, op_index|
      len = op.length
      if op_index == leading_soft
        query_pos += len
        next
      end
      next if op_index == trailing_soft

      case op.op
      when 'M', '=', 'X'
        if ref_pos + len > ref_seq.size || query_pos + len > query_seq.size
          raise "error: read #{query_id} alignment exceeds reference/query bounds"
        end
        ref_builder << ref_seq.byte_slice(ref_pos, len)
        query_builder << query_seq.byte_slice(query_pos, len)
        ref_pos += len
        query_pos += len
      when 'I', 'S'
        if query_pos + len > query_seq.size
          raise "error: read #{query_id} CIGAR exceeds SEQ length"
        end
        ref_builder << gap_char.to_s * len
        query_builder << query_seq.byte_slice(query_pos, len)
        query_pos += len
      when 'D', 'N'
        if ref_pos + len > ref_seq.size
          raise "error: read #{query_id} CIGAR exceeds reference length"
        end
        ref_builder << ref_seq.byte_slice(ref_pos, len)
        query_builder << gap_char.to_s * len
        ref_pos += len
      when 'H', 'P'
        # consumes neither query nor reference
      end
      break if ref_pos > region.end
    end

    ref_full = ref_builder.to_s
    query_full = query_builder.to_s
    ref_bytes = ref_full.to_slice
    query_bytes = query_full.to_slice

    ref_cut = String::Builder.new
    query_cut = String::Builder.new
    ref_no_gap_count = 0

    if pos > region.start
      prefix_len = pos - region.start
      ref_cut << ref_seq.byte_slice(region.start - 1, prefix_len)
      ref_no_gap_count += prefix_len
      head = cigar.head_soft_clip
      if head > 0
        soft = head < prefix_len ? head : prefix_len
        gap = prefix_len - soft
        query_cut << boundary_char.to_s * gap << softclip_char.to_s * soft
      else
        query_cut << boundary_char.to_s * prefix_len
      end
    end

    ref_index = pos - 1
    i = 0
    while i < ref_bytes.size
      byte = ref_bytes[i]
      gap_byte = byte == gap_char.ord.to_u8
      in_region = ref_index >= region.start - 1 && ref_index <= region.end - 1
      terminal_insertion = include_terminal_insertion && gap_byte && ref_index == region.end
      if in_region || terminal_insertion
        ref_cut << byte.unsafe_chr
        query_cut << query_bytes[i].unsafe_chr
        ref_no_gap_count += 1 unless gap_byte
      end
      ref_index += 1 unless gap_byte
      i += 1
    end

    if ref_pos < region.end
      suffix_len = region.end - ref_pos
      ref_cut << ref_seq.byte_slice(ref_pos, suffix_len)
      ref_no_gap_count += suffix_len
      tail = cigar.tail_soft_clip
      if tail > 0
        soft = tail < suffix_len ? tail : suffix_len
        gap = suffix_len - soft
        query_cut << softclip_char.to_s * soft << boundary_char.to_s * gap
      else
        query_cut << boundary_char.to_s * suffix_len
      end
    end

    ref_msa = ref_cut.to_s
    query_msa = query_cut.to_s

    if ref_no_gap_count != region.length
      raise "error: reference window length #{ref_no_gap_count} != region length #{region.length} for read #{query_id}"
    end
    if query_msa.size != ref_msa.size
      raise "error: ref_msa and query_msa size not equal for #{query_id} and #{raw_cigar}: #{query_msa.size} != #{ref_msa.size}"
    end

    consensus_builder = String::Builder.new
    qbytes = query_msa.to_slice
    rbytes = ref_msa.to_slice
    j = 0
    while j < qbytes.size
      qe = qbytes[j].unsafe_chr
      re = rbytes[j].unsafe_chr
      if qe == re
        if qe != gap_char
          consensus_builder << '='
        else
          raise "error: both query and ref have gap for read #{query_id} and ref #{ref_id}"
        end
      elsif qe == gap_char || re == gap_char
        consensus_builder << (qe == gap_char ? 'D' : 'I')
      elsif qe == boundary_char
        consensus_builder << boundary_char
      elsif qe == softclip_char
        consensus_builder << softclip_char
      elsif qe != gap_char && re != gap_char
        consensus_builder << 'X'
      else
        raise "error: cannot make consensus for qe=#{qe} re=#{re} in read #{query_id}"
      end
      j += 1
    end
    consensus = consensus_builder.to_s

    strand = (rflag & 16) != 0 ? "-" : "+"
    r1_or_r2 = "se"
    if (rflag & 64) != 0
      r1_or_r2 = "read1"
    elsif (rflag & 128) != 0
      r1_or_r2 = "read2"
    end

    read_length = query_seq.size + cigar.head_hard_clip + cigar.tail_hard_clip
    if (rflag & 16) != 0
      read_align_start = cigar.tail_hard_clip + cigar.tail_soft_clip + 1
      read_align_end = read_length - cigar.head_hard_clip - cigar.head_soft_clip
    else
      read_align_start = cigar.head_hard_clip + cigar.head_soft_clip + 1
      read_align_end = read_length - cigar.tail_hard_clip - cigar.tail_soft_clip
    end
    if vcf_writer || annotation_writer || tui_annotations
      variants = Vcf.extract(cigar, query_seq, ref_seq, pos, region, rflag, mapq, query_id, raw_cigar)
      if writer = vcf_writer
        variants.each do |variant|
          writer.write(variant)
        end
      end
      if ann = annotator
        meta = VariantAnnotation::ReadMeta.new(
          query_id, region.to_s, region.ref, strand, mapq, raw_cigar
        )
        rows = ann.annotate(meta, variants)
        if ann_writer = annotation_writer
          rows.each { |row| ann_writer.write(row) }
        end
        if note_sink = tui_annotations
          rows.each { |row| collect_tui_annotation(note_sink, row) }
        end
      end
    end
    MSA.new(ref_id, "#{region.start}-#{region.end}", ref_msa, query_id, query_msa, consensus, raw_cigar, rflag, pos, mapq, r1_or_r2, strand, pos, ref_align_end, cigar.head_soft_clip, cigar.tail_soft_clip, read_align_start, read_align_end, read_length, gap_char, boundary_char, softclip_char, colorize_snp_indel, region_mask, region.start)
  end


  private def append_tui_row(rows : Array(TuiData::Row), msa : MSA) : Nil
    rows << TuiData::Row.new(
      msa.query, msa.query_msa, msa.ref_msa, msa.consensus,
      "#{msa.ref}:#{msa.ref_region}",
      msa.r1_or_r2, msa.strand, msa.flag.to_s, msa.pos.to_s, msa.mapq.to_s,
      msa.cigar, msa.ref_align_start.to_s, msa.ref_align_end.to_s,
      msa.softclip_left.to_s, msa.softclip_right.to_s,
      msa.read_align_start.to_s, msa.read_align_end.to_s, msa.read_length.to_s,
      "inline"
    )
  end

  private def collect_tui_annotation(sink : Hash(String, TuiData::ReadAnnotation),
                                     row : VariantAnnotation::Row) : Nil
    item = sink[row.read_id] ||= TuiData::ReadAnnotation.new
    case row.record_type
    when "read_cds"
      label = row.gene_name
      label = row.gene_id if label.empty?
      label = row.transcript_id if label.empty?
      label = row.cds_id if label.empty?
      label = "CDS" if label.empty?
      item.summaries << "#{label}: #{row.aa_change} (#{row.consequence})"
    when "variant"
      label = row.gene_name
      label = row.gene_id if label.empty?
      item.variants << "#{row.event} #{row.pos} #{label} #{row.aa_change} (#{row.consequence})".strip
    end
  end


  private def colorize_format2_ref(sequence : String, region_start : Int32,
                                   region_mask : Highlight::Mask?,
                                   colorize_snp_indel : Int32) : String
    return sequence if colorize_snp_indel == 0 && region_mask.nil?
    String.build do |io|
      sequence.each_char_with_index do |char, index|
        if mask = region_mask
          if mask.covers?(region_start + index)
            io << char.colorize.back(:yellow)
            next
          end
        end
        if colorize_snp_indel > 0
          io << char.colorize(:green)
        else
          io << char
        end
      end
    end
  end

  struct MSA
    property ref, ref_region, ref_msa, query, query_msa, consensus, cigar, flag, pos, mapq, r1_or_r2, strand, ref_align_start, ref_align_end, softclip_left, softclip_right, read_align_start, read_align_end, read_length, gap_char, ref_msa_color, query_msa_color

    def initialize(@ref : String, @ref_region : String, @ref_msa : String, @query : String, @query_msa : String, @consensus : String, @cigar : String, @flag : Int32, @pos : Int32, @mapq : Int32, @r1_or_r2 : String, @strand : String, @ref_align_start : Int32, @ref_align_end : Int32, @softclip_left : Int32, @softclip_right : Int32, @read_align_start : Int32, @read_align_end : Int32, @read_length : Int32, @gap_char : Char, boundary_char : Char, softclip_char : Char, colorize_snp_indel : Int32, ref_highlight : Highlight::Mask? = nil, region_start : Int32 = 1)
      if colorize_snp_indel == 0 && ref_highlight.nil?
        @query_msa_color = @query_msa
        @ref_msa_color = @ref_msa
        return
      end
      query_builder = String::Builder.new
      ref_builder = String::Builder.new
      qbytes = @query_msa.to_slice
      rbytes = @ref_msa.to_slice
      i = 0
      ref_pos = region_start
      while i < qbytes.size
        qe = qbytes[i].unsafe_chr
        re = rbytes[i].unsafe_chr
        ref_gap = re == @gap_char
        highlighted = !ref_gap && ref_highlight.try(&.covers?(ref_pos))
        if colorize_snp_indel > 0
          if qe == boundary_char || qe == softclip_char || re == boundary_char || re == softclip_char
            query_builder << qe
          elsif qe == @gap_char
            query_builder << qe.colorize.back(DELETION_COLOR).to_s
          elsif ref_gap
            query_builder << qe.colorize.back(INSERTION_COLOR).to_s
          elsif qe != re
            query_builder << qe.colorize.back(MISMATCH_COLOR).to_s
          else
            query_builder << qe
          end
        else
          query_builder << qe
        end
        if highlighted
          ref_builder << re.colorize.back(:yellow).to_s
        elsif colorize_snp_indel > 0
          if qe == boundary_char || qe == softclip_char || re == boundary_char || re == softclip_char
            ref_builder << re
          elsif qe == @gap_char
            ref_builder << re.colorize.back(DELETION_COLOR).to_s
          elsif ref_gap
            ref_builder << re
          elsif qe != re
            ref_builder << re.colorize.back(MISMATCH_COLOR).to_s
          else
            ref_builder << re
          end
        else
          ref_builder << re
        end
        ref_pos += 1 unless ref_gap
        i += 1
      end
      @query_msa_color = query_builder.to_s
      @ref_msa_color = ref_builder.to_s
    end
  end
end
