require "./annotation"
require "./vcf"

module VariantAnnotation
  record Edit,
    kind : String, start : Int32, finish : Int32,
    ref : String, alt : String,
    inserted : String, deleted : String,
    anchor_side : String

  record ReadMeta,
    read_id : String, region : String, chrom : String,
    read_strand : String, mapq : Int32, cigar : String

  record Row,
    record_type : String,
    read_id : String,
    region : String,
    chrom : String,
    pos : String,
    ref : String,
    alt : String,
    event : String,
    read_strand : String,
    mapq : String,
    cigar : String,
    gene_id : String,
    gene_name : String,
    transcript_id : String,
    cds_id : String,
    strand : String,
    cds_position : String,
    codon_position : String,
    codon_ref : String,
    codon_alt : String,
    aa_ref : String,
    aa_alt : String,
    aa_change : String,
    consequence : String

  ROW_HEADERS = [
    "record_type", "read_id", "region", "chrom", "pos", "ref", "alt", "event",
    "read_strand", "mapq", "cigar", "gene_id", "gene_name", "transcript_id",
    "cds_id", "strand", "cds_position", "codon_position", "codon_ref",
    "codon_alt", "aa_ref", "aa_alt", "aa_change", "consequence",
  ]

  def self.edits(variants : Array(Vcf::Variant)) : Array(Edit)
    variants.map { |variant| edit_from_variant(variant) }
  end

  def self.edit_from_variant(variant : Vcf::Variant) : Edit
    event = variant.event.upcase
    anchor_side = variant.anchor_side
    case event
    when "SNP"
      Edit.new(event, variant.pos, variant.pos, variant.ref, variant.alt, "", "", anchor_side)
    when "INS"
      inserted =
        if anchor_side == "right"
          variant.alt[0, variant.alt.size - variant.ref.size]
        else
          variant.alt[variant.ref.size, variant.alt.size - variant.ref.size]
        end
      Edit.new(event, variant.pos, variant.pos, variant.ref, variant.alt, inserted, "", anchor_side)
    when "DEL"
      deleted =
        if anchor_side == "right"
          variant.ref[0, variant.ref.size - variant.alt.size]
        else
          variant.ref[1, variant.ref.size - 1]
        end
      start = anchor_side == "right" ? variant.pos : variant.pos + 1
      finish = start + deleted.size - 1
      Edit.new(event, start, finish, variant.ref, variant.alt, "", deleted, anchor_side)
    else
      Edit.new(event, variant.pos, variant.pos, variant.ref, variant.alt, "", "", anchor_side)
    end
  end

  def self.complement_base(base : Char) : Char
    case base.upcase
    when 'A' then 'T'
    when 'T' then 'A'
    when 'C' then 'G'
    when 'G' then 'C'
    else          base
    end
  end

  def self.complement_string(sequence : String) : String
    out = String::Builder.new
    sequence.each_char { |base| out << complement_base(base) }
    out.to_s
  end

  def self.reverse_complement(sequence : String) : String
    out = String::Builder.new
    i = sequence.size - 1
    while i >= 0
      out << complement_base(sequence[i])
      i -= 1
    end
    out.to_s
  end

  private record MappedEdit,
    index : Int32,
    kind : String,
    reference_offset : Int32,
    deleted_offsets : Array(Int32),
    insertion_offset : Int32?,
    inserted_seq : String,
    deleted_seq : String,
    alt_seq : String,
    delta : Int32,
    cds_position : Int32,
    codon_position : Int32?

  private record Detail,
    cds_position : Int32,
    codon_position : Int32?,
    codon_ref : String,
    codon_alt : String,
    aa_ref : String,
    aa_alt : String,
    aa_change : String,
    consequence : String

  private class CdsAnalysis
    getter consequence : String
    getter aa_change : String
    getter details : Hash(Int32, Detail)

    def initialize(@consequence, @aa_change, @details)
    end
  end

  class CdsProjection
    @cds : GeneAnnotation::CdsModel
    @table : Int32
    @phase : Int32
    @ref_cds : String
    @positions : Array(Int32)
    @pos_to_offset : Hash(Int32, Int32)

    def initialize(@cds : GeneAnnotation::CdsModel, genetic_code_override : Int32?)
      @table = genetic_code_override || @cds.transl_table
      GeneticCode.validate!(@table)
      @phase = @cds.phase
      @ref_cds = @cds.reference_cds.upcase
      @positions = [] of Int32
      @pos_to_offset = {} of Int32 => Int32
      build_positions
    end

    private def build_positions : Nil
      @cds.segments.each do |segment|
        if @cds.strand == "-"
          pos = segment.finish
          while pos >= segment.start
            @positions << pos
            pos -= 1
          end
        else
          pos = segment.start
          while pos <= segment.finish
            @positions << pos
            pos += 1
          end
        end
      end
      @positions.each_with_index do |pos, offset|
        @pos_to_offset[pos] = offset
      end
    end

    def overlaps?(edit : Edit) : Bool
      case edit.kind
      when "SNP", "INS"
        @pos_to_offset.has_key?(edit.start)
      when "DEL"
        (edit.start..edit.finish).any? { |pos| @pos_to_offset.has_key?(pos) }
      else
        false
      end
    end

    def analyze(edits : Array({Int32, Edit})) : CdsAnalysis
      mapped = [] of MappedEdit
      edits.each do |index, edit|
        if mapped_edit = map_edit(index, edit)
          mapped << mapped_edit
        end
      end
      if mapped.empty?
        return CdsAnalysis.new("unknown", "", {} of Int32 => Detail)
      end

      conflict = conflicting?(mapped)
      mut_cds, ref_to_mut = build_mutated(mapped)

      frameshift_edits = mapped.select { |m| m.delta != 0 && m.delta % 3 != 0 }
      net_delta = mut_cds.size - @ref_cds.size
      is_frameshift = !frameshift_edits.empty? || (net_delta % 3 != 0)

      if conflict
        details = {} of Int32 => Detail
        mapped.each do |m|
          details[m.index] = Detail.new(
            m.cds_position, m.codon_position, "", "", "", "", "complex", "complex"
          )
        end
        return CdsAnalysis.new("complex", "complex", details)
      end

      if is_frameshift
        first_fs = frameshift_edits.min_by { |m| m.reference_offset } || mapped.min_by { |m| m.reference_offset }
        fs_codon = codon_position_for(first_fs.reference_offset) || 1
        fs_change = "#{fs_codon}fs"
        details = {} of Int32 => Detail
        mapped.each do |m|
          details[m.index] = Detail.new(
            m.cds_position, m.codon_position, "", "", "", "", fs_change, "frameshift"
          )
        end
        return CdsAnalysis.new("frameshift", fs_change, details)
      end

      ref_protein = GeneticCode.translate(@table, @ref_cds, @phase)
      mut_protein = GeneticCode.translate(@table, mut_cds, @phase)
      start_lost, stop_lost, nonsense = start_stop_flags(mapped, mut_cds, ref_protein, mut_protein)

      has_inframe_ins = mapped.any? { |m| m.kind == "INS" && m.delta != 0 && m.delta % 3 == 0 }
      has_inframe_del = mapped.any? { |m| m.kind == "DEL" && m.delta != 0 && m.delta % 3 == 0 }

      details = {} of Int32 => Detail
      ambiguous = false
      mapped.each do |m|
        case m.kind
        when "SNP"
          detail = build_snp_detail(m, mut_cds, ref_to_mut)
          details[m.index] = detail
          if detail.aa_ref == "X" || detail.aa_alt == "X"
            ambiguous = true
          end
        when "DEL", "INS"
          detail = build_indel_detail(m)
          if override = indel_start_stop_consequence(m, ref_protein)
            detail = Detail.new(
              detail.cds_position, detail.codon_position,
              detail.codon_ref, detail.codon_alt,
              detail.aa_ref, detail.aa_alt,
              detail.aa_change, override
            )
          end
          details[m.index] = detail
          if m.inserted_seq.includes?('N') || m.deleted_seq.includes?('N')
            ambiguous = true
          end
        end
      end

      consequence =
        if nonsense
          "nonsense"
        elsif start_lost
          "start_lost"
        elsif stop_lost
          "stop_lost"
        elsif has_inframe_ins || has_inframe_del
          if has_inframe_ins && has_inframe_del
            first_indel = mapped.find { |m| m.kind == "INS" || m.kind == "DEL" }
            first_indel && first_indel.kind == "INS" ? "inframe_insertion" : "inframe_deletion"
          elsif has_inframe_ins
            "inframe_insertion"
          else
            "inframe_deletion"
          end
        elsif ambiguous
          "unknown"
        elsif ref_protein != mut_protein
          "missense"
        else
          "synonymous"
        end

      changes = [] of {Int32, String}
      seen_codon = {} of String => Bool
      details.each_value do |detail|
        next if detail.aa_change.empty?
        if detail.codon_ref.empty?
          sort_key = detail.codon_position || 0
          changes << {sort_key, detail.aa_change}
        else
          codon_key = detail.codon_position.nil? ? "" : detail.codon_position.not_nil!.to_s
          next if codon_key.empty? || seen_codon[codon_key]?
          seen_codon[codon_key] = true
          changes << {detail.codon_position || 0, detail.aa_change}
        end
      end
      changes = changes.sort_by { |entry| entry[0] }
      aa_change = changes.map { |entry| entry[1] }.join(";")
      aa_change = "complex" if consequence == "complex"
      aa_change = "unknown" if consequence == "unknown" && aa_change.empty?

      CdsAnalysis.new(consequence, aa_change, details)
    end

    private def start_stop_flags(mapped : Array(MappedEdit), mut_cds : String,
                                 ref_protein : String, mut_protein : String) : Tuple(Bool, Bool, Bool)
      start_lost = !ref_protein.empty? && ref_protein[0] == 'M' &&
                   (mut_protein.empty? || mut_protein[0] != 'M')

      ref_stop_index = ref_protein.index('*')
      mut_stop_index = mut_protein.index('*')
      expected_stop_index = ref_stop_index || 0
      stop_lost = false
      if ref_stop_index
        stop_start = @phase + ref_stop_index * 3
        expected_stop_offset = mutated_reference_boundary(stop_start, mapped)
        expected_stop_index = expected_stop_offset >= @phase ? (expected_stop_offset - @phase) // 3 : 0
        mutated_stop_codon =
          if expected_stop_offset >= 0 && expected_stop_offset + 3 <= mut_cds.size
            mut_cds[expected_stop_offset, 3]
          else
            ""
          end
        mutated_stop_aa =
          if mutated_stop_codon.size == 3
            translate_codon_string(mutated_stop_codon)
          else
            nil
          end
        stop_lost = mutated_stop_aa.nil? || (mutated_stop_aa != '*' && mutated_stop_aa != 'X')
      end

      nonsense = false
      if mut_stop_index
        if ref_stop_index
          nonsense = mut_stop_index < expected_stop_index
        else
          nonsense = true
        end
      end
      {start_lost, stop_lost, nonsense}
    end

    private def indel_start_stop_consequence(m : MappedEdit, ref_protein : String) : String?
      return nil unless (m.kind == "DEL" || m.kind == "INS") && m.delta != 0 && m.delta % 3 == 0
      single = [m]
      single_mut_cds, _ = build_mutated(single)
      single_protein = GeneticCode.translate(@table, single_mut_cds, @phase)
      single_start_lost, single_stop_lost, single_nonsense =
        start_stop_flags(single, single_mut_cds, ref_protein, single_protein)
      if single_nonsense
        "nonsense"
      elsif single_start_lost
        "start_lost"
      elsif single_stop_lost
        "stop_lost"
      else
        nil
      end
    end

    private def mutated_reference_boundary(ref_boundary : Int32, mapped : Array(MappedEdit)) : Int32
      deleted = [] of Int32
      insertions = [] of MappedEdit
      mapped.each do |m|
        case m.kind
        when "DEL"
          m.deleted_offsets.each { |offset| deleted << offset }
        when "INS"
          insertions << m
        end
      end
      count = 0
      offset = 0
      while offset < ref_boundary
        count += 1 unless deleted.includes?(offset)
        offset += 1
      end
      insertions.each do |m|
        insertion_offset = m.insertion_offset.not_nil!
        count += m.inserted_seq.size if insertion_offset <= ref_boundary
      end
      count
    end

    private def map_edit(index : Int32, edit : Edit) : MappedEdit?
      case edit.kind
      when "SNP"
        offset = @pos_to_offset[edit.start]?
        return nil if offset.nil?
        alt_seq = @cds.strand == "-" ? VariantAnnotation.complement_string(edit.alt.upcase) : edit.alt.upcase
        codon_pos = codon_position_for(offset)
        MappedEdit.new(
          index, "SNP", offset, [] of Int32, nil, "", "", alt_seq, 0,
          offset + 1, codon_pos
        )
      when "DEL"
        offsets = [] of Int32
        (edit.start..edit.finish).each do |pos|
          if offset = @pos_to_offset[pos]?
            offsets << offset
          end
        end
        return nil if offsets.empty?
        offsets = offsets.sort
        min_offset = offsets.first
        deleted_seq = offsets.map { |offset| @ref_cds[offset].to_s }.join
        MappedEdit.new(
          index, "DEL", min_offset, offsets, nil, "", deleted_seq, "",
          -offsets.size, min_offset + 1, codon_position_for(min_offset)
        )
      when "INS"
        anchor_offset = @pos_to_offset[edit.start]?
        return nil if anchor_offset.nil?
        insertion_offset =
          if @cds.strand == "-"
            edit.anchor_side == "right" ? anchor_offset + 1 : anchor_offset
          else
            edit.anchor_side == "right" ? anchor_offset : anchor_offset + 1
          end
        inserted_seq =
          if @cds.strand == "-"
            VariantAnnotation.reverse_complement(edit.inserted.upcase)
          else
            edit.inserted.upcase
          end
        MappedEdit.new(
          index, "INS", insertion_offset, [] of Int32, insertion_offset,
          inserted_seq, "", "", inserted_seq.size, anchor_offset + 1,
          codon_position_for(insertion_offset)
        )
      else
        nil
      end
    end

    private def conflicting?(mapped : Array(MappedEdit)) : Bool
      mapped.each_with_index do |a, i|
        j = i + 1
        while j < mapped.size
          return true if pair_conflicts?(a, mapped[j])
          j += 1
        end
      end
      false
    end

    private def pair_conflicts?(a : MappedEdit, b : MappedEdit) : Bool
      if a.kind == "INS" && b.kind == "INS"
        return a.insertion_offset == b.insertion_offset
      end
      if a.kind == "INS"
        return insertion_conflicts_with?(a.insertion_offset.not_nil!, b)
      end
      if b.kind == "INS"
        return insertion_conflicts_with?(b.insertion_offset.not_nil!, a)
      end
      if a.kind == "SNP" && b.kind == "SNP"
        return a.reference_offset == b.reference_offset
      end
      if a.kind == "SNP" && b.kind == "DEL"
        return b.deleted_offsets.includes?(a.reference_offset)
      end
      if a.kind == "DEL" && b.kind == "SNP"
        return a.deleted_offsets.includes?(b.reference_offset)
      end
      if a.kind == "DEL" && b.kind == "DEL"
        return a.deleted_offsets.any? { |offset| b.deleted_offsets.includes?(offset) }
      end
      false
    end

    private def insertion_conflicts_with?(insertion_offset : Int32, other : MappedEdit) : Bool
      return false unless other.kind == "DEL"
      min_offset = other.deleted_offsets.min
      max_offset = other.deleted_offsets.max
      insertion_offset > min_offset && insertion_offset <= max_offset
    end

    private def build_mutated(mapped : Array(MappedEdit)) : {String, Hash(Int32, Int32)}
      replacements = {} of Int32 => String
      deleted = [] of Int32
      insertions = {} of Int32 => Array(String)

      mapped.each do |m|
        case m.kind
        when "SNP"
          replacements[m.reference_offset] = m.alt_seq
        when "DEL"
          m.deleted_offsets.each { |offset| deleted << offset }
        when "INS"
          offset = m.insertion_offset.not_nil!
          list = insertions[offset]? || [] of String
          list << m.inserted_seq
          insertions[offset] = list
        end
      end

      mut = String::Builder.new
      ref_to_mut = {} of Int32 => Int32
      boundary = 0
      while boundary <= @ref_cds.size
        if list = insertions[boundary]?
          list.each { |seq| mut << seq }
        end
        break if boundary == @ref_cds.size
        unless deleted.includes?(boundary)
          ref_to_mut[boundary] = mut.bytesize
          if replacement = replacements[boundary]?
            mut << replacement
          else
            mut << @ref_cds[boundary].to_s
          end
        end
        boundary += 1
      end
      {mut.to_s, ref_to_mut}
    end

    private def edit_affects_range?(m : MappedEdit, start_offset : Int32, end_offset : Int32) : Bool
      case m.kind
      when "SNP"
        m.reference_offset >= start_offset && m.reference_offset <= end_offset
      when "DEL"
        m.deleted_offsets.any? { |offset| offset >= start_offset && offset <= end_offset }
      when "INS"
        insertion_offset = m.insertion_offset.not_nil!
        insertion_offset > start_offset && insertion_offset <= end_offset
      else
        false
      end
    end

    private def codon_position_for(offset : Int32) : Int32?
      return nil if offset < @phase
      (offset - @phase) // 3 + 1
    end

    private def codon_slice(sequence : String, codon_position : Int32) : String
      start = @phase + (codon_position - 1) * 3
      return "" if start < 0 || start >= sequence.size
      length = Math.min(3, sequence.size - start)
      sequence[start, length]
    end

    private def translate_codon_string(codon : String) : Char
      return 'X' unless codon.size == 3
      GeneticCode.translate_codon(@table, codon)
    end

    private def format_aa_change(aa_ref : Char, aa_alt : Char, codon_position : Int32) : String
      if aa_ref == aa_alt
        "#{aa_ref}#{codon_position}="
      elsif aa_alt == '*'
        "#{aa_ref}#{codon_position}*"
      elsif aa_ref == '*'
        "*#{codon_position}#{aa_alt}"
      else
        "#{aa_ref}#{codon_position}#{aa_alt}"
      end
    end

    private def build_snp_detail(m : MappedEdit, mut_cds : String, ref_to_mut : Hash(Int32, Int32)) : Detail
      codon_pos = m.codon_position
      if codon_pos.nil?
        return Detail.new(m.cds_position, m.codon_position, "", "", "", "", "", "unknown")
      end
      ref_codon = codon_slice(@ref_cds, codon_pos)
      mut_offset = ref_to_mut[m.reference_offset]? || m.reference_offset
      mut_codon_pos = codon_position_for(mut_offset)
      alt_codon = mut_codon_pos.nil? ? "" : codon_slice(mut_cds, mut_codon_pos.not_nil!)
      aa_ref = translate_codon_string(ref_codon)
      aa_alt = translate_codon_string(alt_codon)
      change = format_aa_change(aa_ref, aa_alt, codon_pos)
      local_consequence =
        if aa_ref == 'X' || aa_alt == 'X'
          "unknown"
        elsif aa_ref == aa_alt
          "synonymous"
        elsif aa_alt == '*'
          "nonsense"
        elsif aa_ref == '*'
          "stop_lost"
        elsif codon_pos == 1 && aa_ref == 'M' && aa_alt != 'M'
          "start_lost"
        else
          "missense"
        end
      Detail.new(
        m.cds_position, codon_pos, ref_codon, alt_codon,
        aa_ref.to_s, aa_alt.to_s, change, local_consequence
      )
    end

    private def build_indel_detail(m : MappedEdit) : Detail
      if m.kind == "DEL"
        if m.delta % 3 == 0
          offsets = m.deleted_offsets
          first_pos = codon_position_for(offsets.min) || 1
          last_pos = codon_position_for(offsets.max) || first_pos
          change = first_pos == last_pos ? "#{first_pos}del" : "#{first_pos}_#{last_pos}del"
          Detail.new(m.cds_position, m.codon_position, "", "", "", "", change, "inframe_deletion")
        else
          pos = codon_position_for(m.reference_offset) || 1
          Detail.new(m.cds_position, m.codon_position, "", "", "", "", "#{pos}fs", "frameshift")
        end
      else
        if m.delta % 3 == 0
          inserted_aa = GeneticCode.translate(@table, m.inserted_seq)
          insertion_offset = m.insertion_offset.not_nil!
          before = insertion_offset <= @phase ? 0 : (insertion_offset - @phase) // 3
          change = "#{before}_#{before + 1}ins#{inserted_aa}"
          Detail.new(m.cds_position, m.codon_position, "", "", "", "", change, "inframe_insertion")
        else
          pos = codon_position_for(m.reference_offset) || 1
          Detail.new(m.cds_position, m.codon_position, "", "", "", "", "#{pos}fs", "frameshift")
        end
      end
    end
  end

  class Annotator
    @model : GeneAnnotation::Model
    @genetic_code_override : Int32?

    def initialize(@model : GeneAnnotation::Model, @genetic_code_override : Int32? = nil)
      if override = @genetic_code_override
        GeneticCode.validate!(override)
      end
    end

    def annotate(meta : ReadMeta, variants : Array(Vcf::Variant)) : Array(Row)
      return [] of Row if variants.empty?
      edits = VariantAnnotation.edits(variants)
      detail_rows = [] of Row
      summary_cds = {} of UInt64 => GeneAnnotation::CdsModel
      projections = {} of UInt64 => CdsProjection
      analyses = {} of UInt64 => CdsAnalysis

      edits.each_with_index do |edit, index|
        variant = variants[index]
        overlapping_cds = @model.cds_overlapping(meta.chrom, edit.start, edit.finish)
        overlapping_cds = overlapping_cds.select do |cds|
          projection = get_projection(cds, projections)
          projection.overlaps?(edit)
        end
        overlapping_cds = sort_cds(overlapping_cds)

        if !overlapping_cds.empty?
          overlapping_cds.each do |cds|
            key = cds.object_id
            projection = get_projection(cds, projections)
            analysis = analyses[key]?
            unless analysis
              cds_edits = [] of {Int32, Edit}
              edits.each_with_index do |candidate, candidate_index|
                if projection.overlaps?(candidate)
                  cds_edits << {candidate_index, candidate}
                end
              end
              analysis = projection.analyze(cds_edits)
              analyses[key] = analysis
            end
            detail = analysis.details[index]?
            next if detail.nil?
            summary_cds[key] = cds
            detail_rows << build_variant_row(
              meta, variant, edit,
              cds.gene_id, cds.gene_name, cds.transcript_id, cds.cds_id, cds.strand,
              detail
            )
          end
        else
          overlapping_regions = @model.regions_overlapping(meta.chrom, edit.start, edit.finish)
          overlapping_regions = overlapping_regions.sort_by do |region|
            {region.start, region.transcript_id, region.gene_id, region.feature_type}
          end
          if overlapping_regions.empty?
            detail = Detail.new(0, nil, "", "", "", "", "", "intergenic")
            detail_rows << build_variant_row(
              meta, variant, edit,
              "", "", "", "", "", detail
            )
          else
            overlapping_regions.each do |region|
              detail = Detail.new(0, nil, "", "", "", "", "", "noncoding")
              detail_rows << build_variant_row(
                meta, variant, edit,
                region.gene_id, region.gene_name, region.transcript_id, "", region.strand.to_s,
                detail
              )
            end
          end
        end
      end

      summary_rows = [] of Row
      sorted_cds = sort_cds(summary_cds.values)
      sorted_cds.each do |cds|
        key = cds.object_id
        analysis = analyses[key]?
        next if analysis.nil?
        summary_rows << build_summary_row(meta, cds, analysis)
      end

      detail_rows + summary_rows
    end

    private def get_projection(cds : GeneAnnotation::CdsModel,
                               projections : Hash(UInt64, CdsProjection)) : CdsProjection
      key = cds.object_id
      projection = projections[key]?
      unless projection
        projection = CdsProjection.new(cds, @genetic_code_override)
        projections[key] = projection
      end
      projection
    end

    private def sort_cds(cds_models : Array(GeneAnnotation::CdsModel)) : Array(GeneAnnotation::CdsModel)
      cds_models.sort_by do |cds|
        start_pos = cds.segments.empty? ? 0 : cds.segments.min_of(&.start)
        {start_pos, cds.transcript_id, cds.cds_id}
      end
    end

    private def build_variant_row(
      meta : ReadMeta,
      variant : Vcf::Variant,
      edit : Edit,
      gene_id : String,
      gene_name : String,
      transcript_id : String,
      cds_id : String,
      strand : String,
      detail : Detail,
    ) : Row
      cds_position = detail.consequence == "noncoding" || detail.consequence == "intergenic" ? "" : detail.cds_position.to_s
      codon_position = detail.codon_position.nil? ? "" : detail.codon_position.not_nil!.to_s
      Row.new(
        "variant", meta.read_id, meta.region, meta.chrom,
        variant.pos.to_s, variant.ref, variant.alt, variant.event,
        meta.read_strand, meta.mapq.to_s, meta.cigar,
        gene_id, gene_name, transcript_id, cds_id, strand,
        cds_position, codon_position, detail.codon_ref, detail.codon_alt,
        detail.aa_ref, detail.aa_alt, detail.aa_change, detail.consequence
      )
    end

    private def build_summary_row(
      meta : ReadMeta,
      cds : GeneAnnotation::CdsModel,
      analysis : CdsAnalysis,
    ) : Row
      Row.new(
        "read_cds", meta.read_id, meta.region, meta.chrom,
        "", "", "", "",
        meta.read_strand, meta.mapq.to_s, meta.cigar,
        cds.gene_id, cds.gene_name, cds.transcript_id, cds.cds_id, cds.strand,
        "", "", "", "",
        "", "", analysis.aa_change, analysis.consequence
      )
    end
  end

  class Writer
    @path : String
    @tmp_path : String
    @io : File

    def initialize(@path : String)
      @tmp_path = "#{@path}.tmp.#{Process.pid}"
      @io = File.open(@tmp_path, "w")
      begin
        @io.puts ROW_HEADERS.join('\t')
      rescue ex
        abort
        raise ex
      end
    end

    def write(row : Row) : Nil
      fields = [
        row.record_type, row.read_id, row.region, row.chrom,
        row.pos, row.ref, row.alt, row.event,
        row.read_strand, row.mapq, row.cigar,
        row.gene_id, row.gene_name, row.transcript_id, row.cds_id,
        row.strand, row.cds_position, row.codon_position,
        row.codon_ref, row.codon_alt,
        row.aa_ref, row.aa_alt, row.aa_change, row.consequence,
      ]
      @io.puts fields.map { |field| sanitize(field) }.join('\t')
    end

    def finish : Nil
      begin
        @io.close unless @io.closed?
        File.rename(@tmp_path, @path)
      rescue ex
        begin
          @io.close unless @io.closed?
        rescue
        end
        File.delete(@tmp_path) if File.exists?(@tmp_path)
        raise ex
      end
    end

    def abort : Nil
      begin
        @io.close unless @io.closed?
      rescue
      ensure
        File.delete(@tmp_path) if File.exists?(@tmp_path)
      end
    end

    private def sanitize(value : String) : String
      out = String::Builder.new
      value.each_char do |char|
        code = char.ord
        if code < 32 || (code >= 127 && code <= 159)
          out << ' '
        else
          out << char
        end
      end
      out.to_s
    end
  end
end
