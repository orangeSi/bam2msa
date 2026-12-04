module GlobalMsa
  record Row, query_id : String, bases : String, insertions : Array(String)

  class Builder
    getter reference : String
    getter gap_char : Char
    getter slot_widths : Array(Int32)
    getter rows : Array(Row)

    def initialize(@reference : String, @gap_char : Char)
      raise "error: empty reference in MSA" if @reference.empty?
      @slot_widths = Array(Int32).new(@reference.size + 1, 0)
      @rows = [] of Row
    end

    def empty? : Bool
      @rows.empty?
    end

    def add(query_id : String, ref_msa : String, query_msa : String, boundary_char : Char, softclip_char : Char) : Nil
      if ref_msa.size != query_msa.size
        raise "error: ref_msa and query_msa length mismatch for #{query_id}: #{ref_msa.size} != #{query_msa.size}"
      end

      bases = String::Builder.new(@reference.size)
      insertions = Array(String).new(@reference.size + 1, "")
      insertion = String::Builder.new
      ref_index = 0
      index = 0

      while index < ref_msa.size
        ref_char = ref_msa.byte_at(index).unsafe_chr
        query_char = query_msa.byte_at(index).unsafe_chr

        if ref_char == @gap_char
          unless query_char == @gap_char || query_char == boundary_char || query_char == softclip_char
            insertion << query_char
          end
        else
          if ref_index >= @reference.size || ref_char != @reference.byte_at(ref_index).unsafe_chr
            raise "error: reference mismatch in MSA row #{query_id} at reference index #{ref_index}"
          end

          insertions[ref_index] = insertions[ref_index] + insertion.to_s
          insertion = String::Builder.new

          if query_char == boundary_char || query_char == softclip_char
            bases << @gap_char
          else
            bases << query_char
          end
          ref_index += 1
        end
        index += 1
      end

      if ref_index != @reference.size
        raise "error: MSA row #{query_id} covers #{ref_index} reference bases, expected #{@reference.size}"
      end

      insertions[@reference.size] = insertions[@reference.size] + insertion.to_s
      insertions.each_with_index do |value, slot|
        @slot_widths[slot] = value.size if value.size > @slot_widths[slot]
      end
      @rows << Row.new(query_id, bases.to_s, insertions)
    end

    def to_fasta(region_label : String, io : IO = STDOUT, width : Int32 = 80) : Nil
      raise "error: MSA FASTA wrap width must be positive, got #{width}" if width <= 0

      io << ">ref_" << region_label << '\n'
      write_wrapped(io, reference_row, width)

      @rows.each do |row|
        io << '>' << row.query_id << '\n'
        write_wrapped(io, row_sequence(row), width)
      end
    end

    private def reference_row : String
      builder = String::Builder.new
      @slot_widths.each_with_index do |slot_width, index|
        builder << @gap_char.to_s * slot_width
        builder << @reference.byte_at(index).unsafe_chr if index < @reference.size
      end
      builder.to_s
    end

    private def row_sequence(row : Row) : String
      builder = String::Builder.new
      @slot_widths.each_with_index do |slot_width, index|
        insertion = row.insertions[index]
        builder << insertion
        builder << @gap_char.to_s * (slot_width - insertion.size)
        builder << row.bases.byte_at(index).unsafe_chr if index < @reference.size
      end
      builder.to_s
    end

    private def write_wrapped(io : IO, sequence : String, width : Int32) : Nil
      offset = 0
      while offset < sequence.size
        length = Math.min(width, sequence.size - offset)
        io << sequence.byte_slice(offset, length) << '\n'
        offset += length
      end
    end
  end
end
