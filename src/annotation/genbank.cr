module GeneAnnotation
  module Genbank
    private class RawFeature
      getter contig : String
      getter feature_type : String
      getter line : Int32
      getter location_parts : Array(String)
      getter qualifiers : Hash(String, String)
      getter qualifier_lines : Hash(String, Int32)
      property open_qualifier : String?
      property open_quoted : Bool

      def initialize(@contig, @feature_type, @line, location : String)
        @location_parts = [location]
        @qualifiers = {} of String => String
        @qualifier_lines = {} of String => Int32
        @open_qualifier = nil
        @open_quoted = false
      end
    end

    private record ParsedLocation,
      segments : Array(Tuple(Int32, Int32)),
      strand : Char

    private class MalformedLocation < Exception
    end

    private class LocationParser
      @text : String
      @bytes : Bytes
      @index : Int32

      def initialize(text : String)
        @text = text
        @bytes = text.to_slice
        @index = 0
      end

      def parse : Array(Tuple(Int32, Int32, Char))
        skip_ws
        result = parse_expr(false)
        skip_ws
        if @index < @bytes.size
          raise MalformedLocation.new("unexpected character #{@bytes[@index].chr.inspect} at position #{@index}")
        end
        result
      end

      private def parse_expr(complemented : Bool) : Array(Tuple(Int32, Int32, Char))
        skip_ws
        if keyword_at?("complement")
          @index += "complement".bytesize
          skip_ws
          expect('(')
          inner = parse_expr(!complemented)
          expect(')')
          inner
        elsif keyword_at?("join")
          @index += "join".bytesize
          skip_ws
          expect('(')
          result = parse_list(complemented)
          expect(')')
          result
        elsif keyword_at?("order")
          @index += "order".bytesize
          skip_ws
          expect('(')
          result = parse_list(complemented)
          expect(')')
          result
        else
          seg_start, seg_finish = parse_interval
          [{seg_start, seg_finish, complemented ? '-' : '+'}]
        end
      end

      private def parse_list(complemented : Bool) : Array(Tuple(Int32, Int32, Char))
        result = [] of Tuple(Int32, Int32, Char)
        loop do
          skip_ws
          result.concat(parse_expr(complemented))
          skip_ws
          if @index < @bytes.size && @bytes[@index] == ','.ord.to_u8
            @index += 1
            next
          end
          break
        end
        result
      end

      private def parse_interval : Tuple(Int32, Int32)
        skip_ws
        consume_partial_marker
        seg_start = parse_number
        skip_ws
        if double_dot?
          @index += 2
          skip_ws
          consume_partial_marker
          seg_finish = parse_number
          if seg_finish < seg_start
            raise MalformedLocation.new("range end #{seg_finish} is before start #{seg_start}")
          end
          {seg_start, seg_finish}
        else
          {seg_start, seg_start}
        end
      end

      private def parse_number : Int32
        skip_ws
        start = @index
        while @index < @bytes.size
          b = @bytes[@index]
          break unless b >= '0'.ord.to_u8 && b <= '9'.ord.to_u8
          @index += 1
        end
        if start == @index
          raise MalformedLocation.new("expected coordinate at position #{@index}")
        end
        text = @text.byte_slice(start, @index - start)
        value = text.to_i32?
        if value.nil? || value < 1
          raise MalformedLocation.new("invalid coordinate #{text.inspect}")
        end
        value
      end

      private def consume_partial_marker : Nil
        if @index < @bytes.size
          b = @bytes[@index]
          if b == '<'.ord.to_u8 || b == '>'.ord.to_u8
            @index += 1
          end
        end
      end

      private def double_dot? : Bool
        @index + 1 < @bytes.size &&
          @bytes[@index] == '.'.ord.to_u8 &&
          @bytes[@index + 1] == '.'.ord.to_u8
      end

      private def keyword_at?(keyword : String) : Bool
        return false if @index + keyword.bytesize > @bytes.size
        keyword.bytesize.times do |i|
          return false unless @bytes[@index + i] == keyword.byte_at(i)
        end
        after = @index + keyword.bytesize
        if after < @bytes.size
          b = @bytes[after]
          if (b >= 'a'.ord.to_u8 && b <= 'z'.ord.to_u8) ||
             (b >= 'A'.ord.to_u8 && b <= 'Z'.ord.to_u8) ||
             (b >= '0'.ord.to_u8 && b <= '9'.ord.to_u8) ||
             b == '_'.ord.to_u8
            return false
          end
        end
        true
      end

      private def expect(char : Char) : Nil
        skip_ws
        if @index >= @bytes.size || @bytes[@index] != char.ord.to_u8
          raise MalformedLocation.new("expected '#{char}' at position #{@index}")
        end
        @index += 1
      end

      private def skip_ws : Nil
        while @index < @bytes.size
          b = @bytes[@index]
          break unless b == ' '.ord.to_u8 || b == '\t'.ord.to_u8 || b == '\n'.ord.to_u8 || b == '\r'.ord.to_u8
          @index += 1
        end
      end
    end

    REGION_TYPES = ["gene", "transcript", "mRNA", "lnc_RNA", "tRNA", "rRNA", "ncRNA", "misc_RNA"]

    def self.parse(path : String, refs : Hash(String, String),
                   genetic_code_override : Int32? = nil) : Model
      raw = read_features(path)
      if raw.empty?
        raise "error: #{path}: empty GenBank annotation file"
      end
      cds_models = [] of CdsModel
      regions = [] of RegionFeature

      raw.each do |feature|
        is_cds = feature.feature_type == "CDS"
        is_region = REGION_TYPES.includes?(feature.feature_type)
        next unless is_cds || is_region

        reference = refs[feature.contig]?
        next if reference.nil?

        parsed = parse_location(path, feature.line, feature.location_parts.join(""), feature.feature_type)
        parsed.segments.each do |seg_start, seg_finish|
          if seg_finish > reference.bytesize
            raise "error: #{path}:#{feature.line}: feature #{seg_start}..#{seg_finish} exceeds reference length for contig #{feature.contig}"
          end
        end

        if is_cds
          cds_models << build_cds_model(path, feature, parsed, reference, genetic_code_override)
        else
          regions << build_region(feature, parsed)
        end
      end

      Model.new(cds_models, regions)
    end

    private def self.read_features(path : String) : Array(RawFeature)
      features = [] of RawFeature
      contig = ""
      in_features = false
      current : RawFeature? = nil
      lineno = 0

      File.each_line(path) do |raw_line|
        lineno += 1
        line = raw_line.chomp

        if line.starts_with?("LOCUS")
          tokens = line.split
          if tokens.size < 2 || tokens[1].empty?
            raise "error: #{path}:#{lineno}: malformed LOCUS line #{line.inspect}"
          end
          contig = tokens[1]
          in_features = false
          current = nil
          next
        end

        if line.starts_with?("FEATURES")
          if contig.empty?
            raise "error: #{path}:#{lineno}: FEATURES section without preceding LOCUS"
          end
          in_features = true
          current = nil
          next
        end

        if line.starts_with?("ORIGIN") || line.starts_with?("//")
          in_features = false
          current = nil
          next
        end

        next unless in_features
        next if line.empty?

        if line.byte_at(0) != ' '.ord.to_u8
          in_features = false
          current = nil
          next
        end

        if line.bytesize > 5 && line.byte_at(5) != ' '.ord.to_u8
          key = feature_key(line)
          location = line.bytesize > 21 ? line.byte_slice(21, line.bytesize - 21).strip : ""
          feature = RawFeature.new(contig, key, lineno, location)
          features << feature
          current = feature
        else
          feature = current
          next if feature.nil?
          stripped = line.strip
          next if stripped.empty?
          if stripped.starts_with?("/")
            add_qualifier(path, feature, lineno, stripped)
          else
            add_continuation(feature, stripped)
          end
        end
      end

      features
    end

    private def self.feature_key(line : String) : String
      length = Math.min(16, line.bytesize - 5)
      line.byte_slice(5, length).strip
    end

    private def self.add_qualifier(path : String, feature : RawFeature, lineno : Int32, text : String) : Nil
      body = text[1..]
      eq = body.index('=')
      if eq.nil?
        key = body.strip
        if key.empty?
          raise "error: #{path}:#{lineno}: malformed qualifier #{text.inspect}"
        end
        feature.qualifiers[key] = ""
        feature.qualifier_lines[key] = lineno
        feature.open_qualifier = key
        feature.open_quoted = false
        return
      end

      key = body[0, eq].strip
      if key.empty?
        raise "error: #{path}:#{lineno}: malformed qualifier #{text.inspect}"
      end
      value_text = body[(eq + 1)..].strip
      quoted_open = false
      value =
        if value_text.starts_with?('"')
          if value_text.size >= 2 && value_text.ends_with?('"')
            value_text[1, value_text.size - 2].gsub("\"\"", "\"")
          else
            quoted_open = true
            value_text[1..]
          end
        else
          value_text
        end
      feature.qualifiers[key] = value
      feature.qualifier_lines[key] = lineno
      feature.open_qualifier = key
      feature.open_quoted = quoted_open
    end

    private def self.add_continuation(feature : RawFeature, text : String) : Nil
      key = feature.open_qualifier
      if key.nil?
        feature.location_parts << text
        return
      end

      if feature.open_quoted
        part = text
        closed = false
        if part.ends_with?('"')
          part = part[0, part.size - 1]
          closed = true
        end
        joined = join_qualifier_text(feature.qualifiers[key], part)
        if closed
          feature.qualifiers[key] = joined.gsub("\"\"", "\"")
          feature.open_quoted = false
        else
          feature.qualifiers[key] = joined
        end
      else
        feature.qualifiers[key] = join_qualifier_text(feature.qualifiers[key], text)
      end
    end

    private def self.join_qualifier_text(previous : String, part : String) : String
      return part if previous.empty?
      return previous if part.empty?
      if previous.ends_with?(' ') || part.starts_with?(' ')
        previous + part
      else
        previous + " " + part
      end
    end

    private def self.parse_location(path : String, lineno : Int32, text : String, feature_type : String) : ParsedLocation
      parser = LocationParser.new(text)
      raw_segments =
        begin
          parser.parse
        rescue ex : MalformedLocation
          raise "error: #{path}:#{lineno}: malformed location for #{feature_type}: #{ex.message}"
        end
      if raw_segments.empty?
        raise "error: #{path}:#{lineno}: malformed location for #{feature_type}: empty location"
      end
      strand = raw_segments[0][2]
      segments = [] of Tuple(Int32, Int32)
      raw_segments.each do |seg_start, seg_finish, seg_strand|
        if seg_strand != strand
          raise "error: #{path}:#{lineno}: malformed location for #{feature_type}: mixed strand locations are not supported"
        end
        if seg_start < 1 || seg_finish < seg_start
          raise "error: #{path}:#{lineno}: malformed location for #{feature_type}: invalid range #{seg_start}..#{seg_finish}"
        end
        segments << {seg_start, seg_finish}
      end
      ParsedLocation.new(segments, strand)
    end

    private def self.build_cds_model(path : String, feature : RawFeature, parsed : ParsedLocation,
                                     reference : String, genetic_code_override : Int32?) : CdsModel
      strand = parsed.strand.to_s
      ascending = parsed.segments.sort_by { |seg| seg[0] }
      ascending.each_with_index do |seg, idx|
        next if idx == 0
        previous = ascending[idx - 1]
        if seg[0] <= previous[1]
          raise "error: #{path}:#{feature.line}: overlapping CDS segments in CDS feature"
        end
      end

      ordered_pairs = strand == "-" ? ascending.reverse : ascending
      phase = parse_codon_start(path, feature)
      ordered_segments = ordered_pairs.map { |seg_start, seg_finish| Segment.new(seg_start, seg_finish, 0) }
      if phase != 0
        first = ordered_segments[0]
        ordered_segments[0] = Segment.new(first.start, first.finish, phase)
      end

      min_start = ascending.first[0]
      max_finish = ascending.max_of { |seg| seg[1] }
      transcript_id = non_empty(feature.qualifiers["transcript_id"]?) ||
                      "transcript_#{feature.contig}_#{strand}_#{min_start}_#{max_finish}"
      gene_id = non_empty(feature.qualifiers["gene_id"]?) ||
                non_empty(feature.qualifiers["locus_tag"]?) ||
                non_empty(feature.qualifiers["gene"]?) ||
                transcript_id
      gene_name = feature.qualifiers["gene"]? || ""
      cds_id = non_empty(feature.qualifiers["protein_id"]?) ||
               non_empty(feature.qualifiers["cds_id"]?) ||
               "cds_#{transcript_id}"
      transl_table = resolve_transl_table(path, feature, genetic_code_override)

      CdsModel.new(feature.contig, strand, gene_id, gene_name, transcript_id, cds_id,
        ordered_segments, phase, transl_table, reference)
    end

    private def self.build_region(feature : RawFeature, parsed : ParsedLocation) : RegionFeature
      region_start = parsed.segments.min_of { |seg| seg[0] }
      region_finish = parsed.segments.max_of { |seg| seg[1] }
      gene_id = non_empty(feature.qualifiers["gene_id"]?) ||
                non_empty(feature.qualifiers["locus_tag"]?) ||
                non_empty(feature.qualifiers["gene"]?) ||
                non_empty(feature.qualifiers["transcript_id"]?) ||
                ""
      gene_name = feature.qualifiers["gene"]? || ""
      transcript_id = feature.qualifiers["transcript_id"]? || ""
      RegionFeature.new(feature.contig, region_start, region_finish, parsed.strand,
        gene_id, gene_name, transcript_id, feature.feature_type)
    end

    private def self.parse_codon_start(path : String, feature : RawFeature) : Int32
      value = feature.qualifiers["codon_start"]?
      return 0 if value.nil? || value.strip.empty?
      parsed = value.strip.to_i32?
      line = feature.qualifier_lines["codon_start"]? || feature.line
      if parsed.nil? || parsed < 1 || parsed > 3
        raise "error: #{path}:#{line}: invalid codon_start #{value.inspect}"
      end
      parsed - 1
    end

    private def self.resolve_transl_table(path : String, feature : RawFeature, override : Int32?) : Int32
      table =
        if override_value = override
          override_value
        elsif raw = feature.qualifiers["transl_table"]?
          text = raw.strip
          parsed = text.to_i32?
          if parsed.nil?
            line = feature.qualifier_lines["transl_table"]? || feature.line
            raise "error: #{path}:#{line}: invalid transl_table #{raw.inspect}"
          end
          parsed
        else
          1
        end
      GeneticCode.validate!(table)
      table
    end

    private def self.non_empty(value : String?) : String?
      return nil if value.nil?
      stripped = value.strip
      stripped.empty? ? nil : stripped
    end
  end
end
