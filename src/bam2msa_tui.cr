require "./tui_parser"
require "./tui_view"


def usage : String
  <<-USAGE
  Usage: bam2msa-tui [options] [alignment.tsv|alignment.fa|-]

  Interactive terminal viewer for bam2msa format-1/format-2 TSV or MSA FASTA.

  Options:
    --annotation PATH   optional bam2msa annotation TSV
    --no-color          disable colors
    --version           show version
    -h, --help          show this help

  The input can be a file or '-' (stdin). Piped stdin is supported by reopening
  /dev/tty for keyboard input.
  USAGE
end

def main(args : Array(String)) : Int32
  input = "-"
  annotation_path : String? = nil
  use_color = true
  positional_seen = false
  i = 0
  while i < args.size
    arg = args[i]
    case arg
    when "-h", "--help"
      puts usage
      return 0
    when "--version"
      puts "bam2msa-tui 0.10.0"
      return 0
    when "--no-color"
      use_color = false
    when "--annotation"
      i += 1
      if i >= args.size
        raise "error: --annotation requires a path"
      end
      annotation_path = args[i]
    when .starts_with?("--annotation=")
      annotation_path = arg["--annotation=".size..]
    else
      if arg.starts_with?("--")
        raise "error: unknown option #{arg}"
      end
      if positional_seen && arg != "-"
        raise "error: multiple input files are not supported"
      end
      input = arg
      positional_seen = true
    end
    i += 1
  end

  input_from_stdin = input == "-" || input == "STDIN"
  if input_from_stdin && LibC.isatty(0) != 0
    raise "error: provide an alignment file or pipe bam2msa output on stdin"
  end
  text = input_from_stdin ? STDIN.gets_to_end : File.read(input)
  data = TuiData.parse_input(text)
  annotations = {} of String => TuiData::ReadAnnotation
  if path = annotation_path
    annotations = TuiData.parse_annotation(File.read(path))
  end
  TuiView.run(data, annotations, use_color)
  0
end

begin
  exit main(ARGV)
rescue ex : Exception
  message = ex.message || "unknown error"
  STDERR.puts(message.starts_with?("error:") ? message : "error: #{message}")
  exit 1
end
