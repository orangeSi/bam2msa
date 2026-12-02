struct Region
  getter ref : String
  getter start : Int32
  getter end : Int32

  def initialize(ref : String, start : Int32, finish : Int32)
    ref = ref.strip
    raise "error: empty reference name in region" if ref.empty?
    raise "error: region start must be >= 1 (got #{start})" if start < 1
    raise "error: region end must be >= 1 (got #{finish})" if finish < 1

    if start <= finish
      @ref = ref
      @start = start
      @end = finish
    else
      @ref = ref
      @start = finish
      @end = start
    end
  end

  def self.parse(spec : String) : Region
    text = spec.strip
    raise "error: empty region" if text.empty?

    if match = text.match(/^([^:]+):(\d+)-(\d+)$/)
      ref = match[1].strip
      start = match[2].to_i
      finish = match[3].to_i
      Region.new(ref, start, finish)
    else
      raise "error: not support region #{spec}, example: chr1:100-300"
    end
  end

  def self.parse_regions(specs : String) : Array(Region)
    regions = [] of Region
    specs.split(',').each do |part|
      text = part.strip
      next if text.empty?
      regions << Region.parse(text)
    end
    raise "error: no valid region given, example: chr1:100-300" if regions.empty?
    regions
  end

  def length : Int32
    @end - @start + 1
  end

  def to_s(io : IO)
    io << @ref << ':' << @start << '-' << @end
  end
end
