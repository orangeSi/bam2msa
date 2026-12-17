module GeneticCode
  SUPPORTED_TABLES = [1, 2, 3, 4, 5, 11, 12, 13, 21, 23]

  TABLE_AAS = {
    1  => "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    2  => "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG",
    3  => "FFLLSSSSYY**CCWWTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    4  => "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    5  => "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG",
    11 => "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    12 => "FFLLSSSSYY**CC*WLLLSPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    13 => "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSGGVVVVAAAADDEEGGGG",
    21 => "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
    23 => "FF*LSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
  }

  def self.supported?(table : Int32) : Bool
    SUPPORTED_TABLES.includes?(table) && TABLE_AAS.has_key?(table)
  end

  def self.validate!(table : Int32) : Nil
    raise "error: unsupported genetic code table #{table}" unless supported?(table)
  end

  def self.base_index(base : Char) : Int32
    case base
    when 'T' then 0
    when 'C' then 1
    when 'A' then 2
    when 'G' then 3
    else           -1
    end
  end

  def self.translate_codon(table : Int32, codon : String) : Char
    validate!(table)
    upper = codon.upcase
    return 'X' unless upper.size == 3

    b1 = base_index(upper[0])
    b2 = base_index(upper[1])
    b3 = base_index(upper[2])
    return 'X' if b1 < 0 || b2 < 0 || b3 < 0

    idx = (b1 * 16) + (b2 * 4) + b3
    TABLE_AAS[table].byte_at(idx).chr
  end

  def self.translate(table : Int32, sequence : String, frame_offset : Int32 = 0) : String
    validate!(table)
    raise "error: genetic-code frame offset must be 0, 1, or 2" unless frame_offset >= 0 && frame_offset <= 2
    upper = sequence.upcase
    out = String::Builder.new
    i = frame_offset
    while i + 3 <= upper.size
      out << translate_codon(table, upper.byte_slice(i, 3))
      i += 3
    end
    out.to_s
  end
end
