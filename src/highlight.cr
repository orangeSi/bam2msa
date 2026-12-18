require "./region"

module Highlight
  record Interval, start : Int32, finish : Int32

  class Spec
    getter regions : Array(Region)
    getter seq : String?

    def initialize(@regions : Array(Region), @seq : String?)
    end

    def self.parse(region_flag : String, seq_flag : String) : Spec?
      regions = region_flag.strip.empty? ? [] of Region : Region.parse_regions(region_flag)
      seq = nil
      unless seq_flag.strip.empty?
        seq = seq_flag.strip.upcase
        unless seq.each_char.all? { |char| "ACGTN".includes?(char) }
          raise "error: --highlight-ref-seq must contain only A, C, G, T, or N"
        end
      end
      return nil if regions.empty? && seq.nil?
      Spec.new(regions, seq)
    end
  end

  class Mask
    getter intervals : Array(Interval)

    def initialize(@intervals : Array(Interval))
    end

    def empty? : Bool
      @intervals.empty?
    end

    def covers?(position : Int32) : Bool
      low = 0
      high = @intervals.size - 1
      while low <= high
        middle = (low + high) // 2
        interval = @intervals[middle]
        if position < interval.start
          high = middle - 1
        elsif position > interval.finish
          low = middle + 1
        else
          return true
        end
      end
      false
    end
  end

  def self.validate_regions(spec : Spec, refs : Hash(String, String)) : Nil
    spec.regions.each do |highlight_region|
      reference = refs[highlight_region.ref]?
      next if reference.nil?
      if highlight_region.end > reference.size
        raise "error: --highlight-ref region #{highlight_region} exceeds #{highlight_region.ref} length #{reference.size}"
      end
    end
  end

  def self.merge(intervals : Array(Interval)) : Array(Interval)
    return [] of Interval if intervals.empty?
    sorted = intervals.sort_by { |interval| {interval.start, interval.finish} }
    merged = [] of Interval
    sorted.each do |interval|
      if merged.empty? || interval.start > merged.last.finish + 1
        merged << interval
      elsif interval.finish > merged.last.finish
        previous = merged.pop
        merged << Interval.new(previous.start, interval.finish)
      end
    end
    merged
  end

  def self.build_mask(region : Region, reference : String, spec : Spec) : Mask
    if region.end > reference.size
      raise "error: region #{region} exceeds reference length #{reference.size}"
    end
    intervals = [] of Interval

    spec.regions.each do |highlight_region|
      next unless highlight_region.ref == region.ref
      start_pos = Math.max(highlight_region.start, region.start)
      finish_pos = Math.min(highlight_region.end, region.end)
      intervals << Interval.new(start_pos, finish_pos) if start_pos <= finish_pos
    end

    if seq = spec.seq
      seq_size = seq.size
      if seq_size > 0 && seq_size <= region.length
        offset = 0
        max_offset = region.length - seq_size
        while offset <= max_offset
          candidate_start = region.start + offset
          candidate = reference.byte_slice(candidate_start - 1, seq_size).upcase
          if candidate == seq
            intervals << Interval.new(candidate_start, candidate_start + seq_size - 1)
          end
          offset += 1
        end
      end
    end

    Mask.new(merge(intervals))
  end
end
