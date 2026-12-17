record CigarOp, length : Int32, op : Char

class Cigar
  getter source : String
  getter ops : Array(CigarOp)
  getter ref_span : Int32
  getter query_span : Int32
  getter head_soft_clip : Int32
  getter tail_soft_clip : Int32
  getter head_hard_clip : Int32
  getter tail_hard_clip : Int32

  VALID_OPS = "MIDNSHP=X"

  def initialize(@source : String)
    @ops = [] of CigarOp
    @ref_span = 0
    @query_span = 0
    @head_soft_clip = 0
    @tail_soft_clip = 0
    @head_hard_clip = 0
    @tail_hard_clip = 0
    parse!
    detect_soft_clips
  end

  private def parse!
    raise "error: empty CIGAR" if @source.empty?
    i = 0
    n = @source.bytesize

    while i < n
      digit_start = i
      while i < n && @source.byte_at(i) >= 48_u8 && @source.byte_at(i) <= 57_u8
        i += 1
      end
      raise "error: invalid CIGAR #{@source}: expected length at byte #{digit_start + 1}" if i == digit_start
      raise "error: invalid CIGAR #{@source}: missing operation after length" if i >= n

      length = @source.byte_slice(digit_start, i - digit_start).to_i32
      raise "error: invalid CIGAR #{@source}: zero length operation" if length < 1

      op = @source.byte_at(i).unsafe_chr
      i += 1
      raise "error: invalid CIGAR #{@source}: unsupported operation '#{op}'" unless VALID_OPS.includes?(op)

      @ops << CigarOp.new(length, op)
      case op
      when 'M', '=', 'X'
        @ref_span += length
        @query_span += length
      when 'I', 'S'
        @query_span += length
      when 'D', 'N'
        @ref_span += length
      when 'H', 'P'
        # consumes neither query nor reference
      end
    end

    raise "error: invalid CIGAR #{@source}: no operations" if @ops.empty?
  end

  private def detect_soft_clips
    i = 0
    while i < @ops.size && @ops[i].op == 'H'
      @head_hard_clip += @ops[i].length
      i += 1
    end
    @head_soft_clip = @ops[i].length if i < @ops.size && @ops[i].op == 'S'

    j = @ops.size - 1
    while j >= 0 && @ops[j].op == 'H'
      @tail_hard_clip += @ops[j].length
      j -= 1
    end
    @tail_soft_clip = @ops[j].length if j >= 0 && @ops[j].op == 'S'
  end

  def ref_end(pos : Int32) : Int32
    pos + @ref_span - 1
  end
end
