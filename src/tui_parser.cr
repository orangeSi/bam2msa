module TuiData
  ANSI_RE = /\e\[[0-9;?]*[ -\/]*[@-~]/

  class Row
    getter query_id : String
    getter query_msa : String
    getter ref_msa : String
    getter consensus : String
    getter region : String
    getter r1_or_r2 : String
    getter strand : String
    getter flag : String
    getter pos : String
    getter mapq : String
    getter cigar : String
    getter ref_align_start : String
    getter ref_align_end : String
    getter softclip_left : String
    getter softclip_right : String
    getter read_align_start : String
    getter read_align_end : String
    getter read_length : String
    getter source_format : String

    def initialize(@query_id, @query_msa, @ref_msa, @consensus, @region,
                   @r1_or_r2 = "", @strand = "", @flag = "", @pos = "", @mapq = "",
                   @cigar = "", @ref_align_start = "", @ref_align_end = "",
                   @softclip_left = "", @softclip_right = "", @read_align_start = "",
                   @read_align_end = "", @read_length = "", @source_format = "format1")
    end

    def is_variant? : Bool
      @consensus.each_char.any? { |c| c == 'X' || c == 'I' || c == 'D' }
    end

    def mapq_value : Int32
      @mapq.to_i? || -1
    end
  end

  class Data
    getter rows : Array(Row)
    getter format : String

    def initialize(@rows, @format)
    end
  end

  class ReadAnnotation
    getter summaries : Array(String) = [] of String
    getter variants : Array(String) = [] of String
  end

  def self.strip_ansi(value : String) : String
    value.gsub(ANSI_RE, "")
  end

  def self.clean_field(value : String) : String
    strip_ansi(value).strip
  end

  def self.clean_line(line : String) : String
    line.ends_with?('\r') ? line[0...-1] : line
  end

  def self.parse_region_start(region : String) : Int32
    match = region.match(/:(\d+)-(\d+)$/)
    match ? match[1].to_i : 1
  end

  def self.consensus_from_pair(query : String, reference : String) : String
    raise "error: query and reference alignment lengths differ" if query.size != reference.size
    String.build do |io|
      query.size.times do |index|
        q = query[index]
        r = reference[index]
        io << if q == r
                '='
              elsif q == '-'
                'D'
              elsif r == '-'
                'I'
              else
                'X'
              end
      end
    end
  end

  def self.reconstruct_ref_for_format2(reference : String, query : String, consensus : String) : String
    String.build do |io|
      ref_index = 0
      query.size.times do |index|
        marker = index < consensus.size ? consensus[index] : '\0'
        if marker == 'I'
          io << '-'
        elsif ref_index < reference.size
          io << reference[ref_index]
          ref_index += 1
        else
          io << '-'
        end
      end
    end
  end

  private def self.split_fields(line : String) : Array(String)
    line.split('\t', remove_empty: false).map { |field| clean_field(field) }
  end

  def self.parse_format1(lines : Array(String)) : Data
    rows = [] of Row
    lines[1..].each_with_index do |line, index|
      next if line.strip.empty? || line.starts_with?("#")
      fields = split_fields(line)
      if fields.size < 11
        raise "error: malformed format-1 TSV row at line #{index + 2}"
      end
      while fields.size < 18
        fields << ""
      end
      rows << Row.new(fields[4], fields[0], fields[1], fields[2], fields[3],
        fields[5], fields[6], fields[7], fields[8], fields[9], fields[10],
        fields[11], fields[12], fields[13], fields[14], fields[15], fields[16],
        fields[17], "format1")
    end
    Data.new(rows, "format1")
  end

  def self.parse_format2(lines : Array(String)) : Data
    rows = [] of Row
    current_region = ""
    current_reference = ""
    lines[1..].each_with_index do |line, index|
      next if line.strip.empty? || line.starts_with?("#")
      fields = split_fields(line)
      if fields.size < 4
        raise "error: malformed format-2 TSV row at line #{index + 2}"
      end
      while fields.size < 17
        fields << ""
      end
      case fields[0]
      when "ref"
        current_region = fields[1]
        current_reference = fields[2]
      when "query"
        next if fields[1] == "id" && fields[2] == "alignment"
        ref_msa = reconstruct_ref_for_format2(current_reference, fields[2], fields[3])
        rows << Row.new(fields[1], fields[2], ref_msa, fields[3], current_region,
          fields[4], fields[5], fields[6], fields[7], fields[8], fields[9],
          fields[10], fields[11], fields[12], fields[13], fields[14], fields[15],
          fields[16], "format2")
      end
    end
    Data.new(rows, "format2")
  end

  def self.parse_fasta_msa(lines : Array(String)) : Data
    headers = [] of String
    sequences = [] of String
    current_seq = String::Builder.new
    lines.each do |line|
      if line.starts_with?(">")
        unless headers.empty?
          sequences << current_seq.to_s
        end
        headers << line[1..].strip
        current_seq = String::Builder.new
      elsif !line.strip.empty? && !headers.empty?
        current_seq << line.strip
      end
    end
    sequences << current_seq.to_s unless headers.empty?
    raise "error: empty FASTA MSA input" if headers.empty?
    ref_header = headers[0]
    ref_seq = sequences[0]
    region = ref_header.starts_with?("ref_") ? ref_header[4..] : ref_header
    rows = [] of Row
    headers[1..].each_with_index do |header, index|
      query_seq = sequences[index + 1]
      if query_seq.size != ref_seq.size
        raise "error: MSA sequence #{header} length differs from reference"
      end
      rows << Row.new(header.split[0], query_seq, ref_seq,
        consensus_from_pair(query_seq, ref_seq), region, source_format: "msa")
    end
    Data.new(rows, "msa")
  end

  def self.parse_input(text : String) : Data
    lines = text.split('\n').map { |line| strip_ansi(clean_line(line)) }.reject { |line| line.strip.empty? }
    raise "error: empty alignment input" if lines.empty?
    first = lines[0].lstrip
    return parse_fasta_msa(lines) if first.starts_with?(">")
    header = first.lstrip("#").split('\t')
    if header.size >= 1 && header[0].strip == "seq_type"
      return parse_format2(lines)
    end
    if header.size >= 1 && header[0].strip == "query_msa"
      return parse_format1(lines)
    end
    raise "error: unrecognized input format: expected bam2msa format 1/2 TSV or MSA FASTA"
  end

  def self.parse_annotation(text : String) : Hash(String, ReadAnnotation)
    grouped = {} of String => ReadAnnotation
    lines = text.split('\n').map { |line| clean_line(line) }.reject { |line| line.strip.empty? }
    return grouped if lines.empty?
    header = lines[0].split('\t', remove_empty: false).map { |field| clean_field(field) }
    read_id_index = header.index("read_id")
    raise "error: annotation TSV must contain a read_id column" if read_id_index.nil?
    index = {} of String => Int32
    header.each_with_index { |name, i| index[name] = i }
    record_type_index = index["record_type"]?
    lines[1..].each do |line|
      fields = line.split('\t', remove_empty: false)
      get = ->(name : String) do
        i = index[name]?
        i && i < fields.size ? fields[i] : ""
      end
      read_id = get.call("read_id")
      next if read_id.empty?
      item = (grouped[read_id] ||= ReadAnnotation.new)
      case get.call("record_type")
      when "read_cds"
        label = get.call("gene_name")
        label = get.call("gene_id") if label.empty?
        label = get.call("transcript_id") if label.empty?
        label = get.call("cds_id") if label.empty?
        label = "CDS" if label.empty?
        item.summaries << "#{label}: #{get.call("aa_change")} (#{get.call("consequence")})"
      when "variant"
        label = get.call("gene_name")
        label = get.call("gene_id") if label.empty?
        item.variants << "#{get.call("event")} #{get.call("pos")} #{label} #{get.call("aa_change")} (#{get.call("consequence")})".strip
      end
    end
    grouped
  end

  def self.reference_coordinates(row : Row) : Array(Int32?)
    position = parse_region_start(row.region)
    coordinates = [] of Int32?
    row.ref_msa.each_char_with_index do |ref_char, index|
      marker = index < row.consensus.size ? row.consensus[index] : '\0'
      insertion = marker == 'I' || (row.source_format == "msa" && ref_char == '-')
      if insertion
        coordinates << nil
      else
        coordinates << position
        position += 1
      end
    end
    coordinates
  end

  def self.filter_rows(rows : Array(Row), query_text : String = "",
                       strand : String? = nil, only_variant : Bool = false,
                       min_mapq : Int32? = nil) : Array(Row)
    query_lower = query_text.downcase
    rows.select do |row|
      next false if !query_lower.empty? && !row.query_id.downcase.includes?(query_lower)
      next false if strand && row.strand != strand
      next false if only_variant && !row.is_variant?
      next false if min_mapq && row.mapq_value < min_mapq
      true
    end
  end

  def self.build_ruler(row : Row, hscroll : Int32, width : Int32) : String
    return "" if width <= 0
    coordinates = reference_coordinates(row)
    chars = Array(Char).new(width, ' ')
    start_coord = hscroll < coordinates.size ? coordinates[hscroll] : nil
    start_coord ||= parse_region_start(row.region)
    end_col = Math.min(coordinates.size, hscroll + width)
    last_end = -2
    index = hscroll
    while index < end_col
      coord = coordinates[index]
      if coord && (coord - start_coord) % 10 == 0
        label = coord.to_s
        rel = index - hscroll
        pos = rel - label.size + 1
        pos = rel if pos < 0
        if pos > last_end + 1 && pos + label.size <= width
          label.size.times do |offset|
            chars[pos + offset] = label[offset]
          end
          last_end = pos + label.size - 1
          chars[rel] = '|' if rel < width && chars[rel] == ' '
        end
      end
      index += 1
    end
    String.build { |io| chars.each { |c| io << c } }
  end
end
