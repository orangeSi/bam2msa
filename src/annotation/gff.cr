module GeneAnnotation
  module Gff
    private record RawFeature,
      line : Int32,
      contig : String,
      feature_type : String,
      start : Int32,
      finish : Int32,
      strand : Char,
      phase : Int32,
      attrs : Hash(String, String)

    private class CdsGroup
      getter contig : String
      getter strand : String
      getter transcript_id : String
      property gene_id : String = ""
      property gene_name : String = ""
      property cds_id : String = ""
      property transl_table : Int32 = 1
      property segments : Array(Segment)
      property segment_lines : Array(Int32)

      def initialize(@contig, @strand, @transcript_id)
        @segments = [] of Segment
        @segment_lines = [] of Int32
      end
    end

    REGION_TYPES = ["gene", "transcript", "mRNA", "lnc_RNA", "tRNA", "rRNA", "ncRNA"]

    def self.parse(path : String, refs : Hash(String, String),
                   genetic_code_override : Int32?, gff3 : Bool) : Model
      raw = [] of RawFeature
      lineno = 0
      File.each_line(path) do |line|
        lineno += 1
        stripped = line.strip
        next if stripped.empty?
        break if stripped.starts_with?("##FASTA")
        next if stripped.starts_with?("#")
        feature = parse_line(path, lineno, line, gff3)
        next unless refs.has_key?(feature.contig)
        if feature.finish > refs[feature.contig].bytesize
          raise "error: #{path}:#{lineno}: feature #{feature.start}..#{feature.finish} exceeds reference length for contig #{feature.contig}"
        end
        raw << feature
      end
      build_model(path, raw, refs, genetic_code_override, gff3)
    end

    private def self.parse_line(path : String, lineno : Int32, line : String, gff3 : Bool) : RawFeature
      cols = line.chomp.split('\t')
      if cols.size < 9
        raise "error: #{path}:#{lineno}: expected 9 tab-separated columns"
      end
      contig = cols[0]
      feature_type = cols[2]
      start = parse_coordinate(path, lineno, cols[3], "start")
      finish = parse_coordinate(path, lineno, cols[4], "end")
      if start < 1 || finish < start
        raise "error: #{path}:#{lineno}: invalid coordinates #{start}..#{finish}"
      end
      if contig.empty?
        raise "error: #{path}:#{lineno}: empty sequence ID"
      end
      strand_str = cols[6]
      if strand_str.size != 1 || !['+', '-', '.', '?'].includes?(strand_str[0])
        raise "error: #{path}:#{lineno}: invalid strand #{strand_str.inspect}"
      end
      if (feature_type == "CDS") && (strand_str == "." || strand_str == "?")
        raise "error: #{path}:#{lineno}: CDS requires a + or - strand"
      end
      phase = parse_phase(path, lineno, cols[7], feature_type == "CDS")
      attrs = gff3 ? parse_gff3_attributes(cols[8]) : parse_gtf_attributes(cols[8])
      RawFeature.new(lineno, contig, feature_type, start, finish, strand_str[0], phase, attrs)
    end

    private def self.parse_coordinate(path : String, lineno : Int32, value : String, label : String) : Int32
      parsed = value.to_i32?
      if parsed.nil?
        raise "error: #{path}:#{lineno}: invalid #{label} coordinate #{value.inspect}"
      end
      parsed
    end

    private def self.parse_phase(path : String, lineno : Int32, value : String, cds : Bool) : Int32
      v = value.strip
      return 0 if v.empty? || v == "."
      if cds
        parsed = v.to_i32?
        if parsed.nil? || parsed < 0 || parsed > 2
          raise "error: #{path}:#{lineno}: invalid CDS phase #{value.inspect}"
        end
        parsed
      else
        0
      end
    end

    private def self.parse_gff3_attributes(text : String) : Hash(String, String)
      attrs = {} of String => String
      text.split(';').each do |part|
        field = part.strip
        next if field.empty?
        idx = field.index('=')
        if idx.nil?
          attrs[percent_decode(field)] = ""
        else
          key = percent_decode(field[0, idx].strip)
          raw_value = field[(idx + 1)..].strip
          value = key == "Parent" ? raw_value : percent_decode(raw_value)
          attrs[key] = value unless key.empty?
        end
      end
      attrs
    end

    private def self.parse_gtf_attributes(text : String) : Hash(String, String)
      attrs = {} of String => String
      text.split(';').each do |part|
        field = part.strip
        next if field.empty?
        idx = field.index(' ')
        if idx.nil?
          attrs[field] = ""
          next
        end
        key = field[0, idx].strip
        rest = field[(idx + 1)..].strip
        if rest.starts_with?('"') && rest.ends_with?('"') && rest.size >= 2
          rest = rest[1, rest.size - 2]
        end
        attrs[key] = rest unless key.empty?
      end
      attrs
    end

    private def self.percent_decode(text : String) : String
      return text unless text.includes?('%')
      out = String::Builder.new
      i = 0
      bytes = text.to_slice
      while i < bytes.size
        if bytes[i] == '%'.ord.to_u8 && i + 2 < bytes.size
          hi = hex_value(bytes[i + 1])
          lo = hex_value(bytes[i + 2])
          if hi >= 0 && lo >= 0
            out << ((hi * 16 + lo).to_u8).chr
            i += 3
            next
          end
        end
        out << bytes[i].chr
        i += 1
      end
      out.to_s
    end

    private def self.hex_value(byte : UInt8) : Int32
      if byte >= '0'.ord.to_u8 && byte <= '9'.ord.to_u8
        (byte - '0'.ord.to_u8).to_i32
      elsif byte >= 'a'.ord.to_u8 && byte <= 'f'.ord.to_u8
        (byte - 'a'.ord.to_u8 + 10).to_i32
      elsif byte >= 'A'.ord.to_u8 && byte <= 'F'.ord.to_u8
        (byte - 'A'.ord.to_u8 + 10).to_i32
      else
        -1
      end
    end

    private def self.parents(attrs : Hash(String, String)) : Array(String)
      parent = attrs["Parent"]?
      result = [] of String
      return result if parent.nil? || parent.empty?
      parent.split(',').each do |part|
        decoded = percent_decode(part.strip)
        result << decoded unless decoded.empty?
      end
      result
    end

    private def self.first_parent(attrs : Hash(String, String)) : String?
      parents(attrs).first?
    end

    private def self.build_model(path : String, raw : Array(RawFeature),
                                 refs : Hash(String, String),
                                 genetic_code_override : Int32?, gff3 : Bool) : Model
      features_by_id = {} of String => RawFeature
      genes_by_id = {} of String => RawFeature
      raw.each do |f|
        if id = f.attrs["ID"]?
          features_by_id[id] = f unless id.empty?
        end
        if f.feature_type == "gene"
          gid = f.attrs["gene_id"]? || f.attrs["ID"]?
          genes_by_id[gid] = f if gid && !gid.empty?
        end
      end

      gene_names = {} of String => String
      genes_by_id.each do |gid, f|
        name = f.attrs["gene_name"]? || f.attrs["Name"]?
        gene_names[gid] = name if name && !name.empty?
      end

      resolve_gene_id = ->(transcript_id : String, f : RawFeature) do
        gid = f.attrs["gene_id"]?
        if gid.nil? || gid.empty?
          tx_feature = features_by_id[transcript_id]?
          if tx_feature
            gid = tx_feature.attrs["gene_id"]?
            if gid.nil? || gid.empty?
              gid = first_parent(tx_feature.attrs)
            end
          end
        end
        if (gid.nil? || gid.empty?) && (parent = first_parent(f.attrs))
          if parent_feature = features_by_id[parent]?
            gid = parent_feature.attrs["gene_id"]?
            if gid.nil? || gid.empty?
              gid = parent_feature.attrs["ID"]?
            end
          end
        end
        if gid.nil? || gid.empty?
          transcript_id
        else
          gid
        end
      end

      resolve_gene_name = ->(gene_id : String, transcript_id : String, f : RawFeature) do
        name = f.attrs["gene_name"]?
        if name.nil? || name.empty?
          name = f.attrs["Name"]?
        end
        if name.nil? || name.empty?
          tx_feature = features_by_id[transcript_id]?
          if tx_feature
            name = tx_feature.attrs["gene_name"]?
            if name.nil? || name.empty?
              name = tx_feature.attrs["Name"]?
            end
          end
        end
        if name.nil? || name.empty?
          name = gene_names[gene_id]?
        end
        if name.nil? || name.empty?
          ""
        else
          name
        end
      end

      groups = {} of Tuple(String, String, String) => CdsGroup
      group_order = [] of Tuple(String, String, String)

      raw.each do |f|
        next unless f.feature_type == "CDS"
        transcript_ids = [] of String
        if gff3
          if tid = f.attrs["transcript_id"]?
            transcript_ids << tid unless tid.empty?
          end
          if transcript_ids.empty?
            transcript_ids = parents(f.attrs)
          end
          if transcript_ids.empty?
            if id = f.attrs["ID"]?
              transcript_ids << id unless id.empty?
            end
          end
        else
          if tid = f.attrs["transcript_id"]?
            transcript_ids << tid unless tid.empty?
          end
        end
        if transcript_ids.empty?
          transcript_ids << "transcript_#{f.contig}_#{f.strand}_#{f.start}_#{f.finish}"
        end

        transcript_ids.each do |transcript_id|
          key = {f.contig, f.strand.to_s, transcript_id}
          group = groups[key]?
          unless group
            group = CdsGroup.new(f.contig, f.strand.to_s, transcript_id)
            groups[key] = group
            group_order << key
          end
          if group.segments.empty?
            gene_id = resolve_gene_id.call(transcript_id, f)
            group.gene_id = gene_id
            group.gene_name = resolve_gene_name.call(gene_id, transcript_id, f)
            group.cds_id = f.attrs["cds_id"]? || f.attrs["ID"]? || "cds_#{transcript_id}"
            table =
              if override = genetic_code_override
                override
              elsif t = f.attrs["transl_table"]?
                parsed_table = t.to_i32?
                if parsed_table.nil?
                  raise "error: #{path}:#{f.line}: invalid transl_table #{t.inspect}"
                end
                parsed_table
              else
                1
              end
            GeneticCode.validate!(table)
            group.transl_table = table
          end
          group.segments << Segment.new(f.start, f.finish, f.phase)
          group.segment_lines << f.line
        end
      end

      cds_models = [] of CdsModel
      group_order.each do |key|
        group = groups[key]
        reference = refs[group.contig]?
        next if reference.nil?

        paired = group.segments.zip(group.segment_lines)
        ascending = paired.sort_by { |seg, _| seg.start }
        ascending.each_with_index do |entry, idx|
          next if idx == 0
          prev = ascending[idx - 1][0]
          cur = entry[0]
          if cur.start <= prev.finish
            raise "error: #{path}:#{entry[1]}: overlapping CDS segments for transcript #{group.transcript_id}"
          end
        end
        transcription_order =
          if group.strand == "-"
            ascending.reverse
          else
            ascending
          end
        sorted_segments = transcription_order.map { |seg, _| seg }
        first_phase = sorted_segments.first.phase
        cds_models << CdsModel.new(
          group.contig, group.strand, group.gene_id, group.gene_name,
          group.transcript_id, group.cds_id, sorted_segments, first_phase,
          group.transl_table, reference
        )
      end

      regions = [] of RegionFeature
      raw.each do |f|
        next unless refs.has_key?(f.contig)
        next unless REGION_TYPES.includes?(f.feature_type)
        if gff3
          id = f.attrs["ID"]?
          if f.feature_type == "gene"
            gene_id = f.attrs["gene_id"]? || id || ""
            transcript_id = f.attrs["transcript_id"]? || ""
          else
            gene_id = f.attrs["gene_id"]? || first_parent(f.attrs) || id || ""
            transcript_id = f.attrs["transcript_id"]? || id || first_parent(f.attrs) || ""
          end
        else
          gene_id = f.attrs["gene_id"]? || ""
          transcript_id = f.attrs["transcript_id"]? || ""
        end
        gene_name = f.attrs["gene_name"]? || f.attrs["Name"]? || gene_names[gene_id]? || ""
        regions << RegionFeature.new(
          f.contig, f.start, f.finish, f.strand,
          gene_id, gene_name, transcript_id, f.feature_type
        )
      end

      Model.new(cds_models, regions)
    end
  end
end
