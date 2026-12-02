def read_line_from_path_or_io(file_path : String | IO::FileDescriptor) # path or STDIN
  if file_path.is_a?(String)
    File.each_line(file_path) do |line|
      yield line
    end
  else
    file_path.each_line do |line|
      yield line
    end
  end
end

def read_fasta(fasta : String | IO::FileDescriptor, chrs : Array(String) = [] of String)
  ref = {} of String => String
  id = ""
  seq = String::Builder.new
  chrs_size = chrs.size
  skip_chr = false
  got_chrs_size = 0

  read_line_from_path_or_io(fasta) do |line|
    if line.starts_with?(">")
      unless id == ""
        raise "error: id #{id} occur more than one times in #{fasta}" if ref.has_key?(id)
        ref[id] = seq.to_s.upcase
      end

      header = line[1..].strip
      raise "error: empty FASTA header in #{fasta}" if header.empty?
      id = header.split[0]
      seq = String::Builder.new

      if chrs_size >= 1
        skip_chr = !chrs.includes?(id)
      end

      if skip_chr
        id = ""
        break if got_chrs_size == chrs_size
      else
        got_chrs_size += 1
      end
    elsif !skip_chr
      seq_line = line.strip
      next if seq_line.empty?
      if seq_line.each_char.any? { |c| c.whitespace? }
        raise "error: whitespace inside FASTA sequence in #{fasta}, line: #{line}"
      end
      seq << seq_line
    end
  end

  unless id == ""
    raise "error: id #{id} occur more than one times in #{fasta}" if ref.has_key?(id)
    ref[id] = seq.to_s.upcase
  end
  if chrs_size >= 1 && ref.keys.size != chrs_size
    raise "error: not all requested references were found in #{fasta}: requested #{chrs}, found #{ref.keys}"
  end

  ref
end
