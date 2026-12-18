require "./bam2msa_cli"

VALUE_FLAGS = [
  "--primary-only",
  "--span-whole-region-read-only",
  "--measure-run-time",
  "--colorize-snp-indel",
  "--vcf",
  "--highlight-ref",
  "--highlight-ref-seq",
  "--output-format",
  "--gap-char",
  "--boundary-char",
  "--softclip-char",
  "--annotation",
  "--annotation-out",
  "--annotation-format",
  "--genetic-code",
]

# Reject a positional "-" before Admiral can turn it into a nil argument.
# A "-" immediately after a value-taking flag is a flag value, not a BAM path.
ARGV.each_with_index do |arg, index|
  next unless arg == "-"
  previous = index > 0 ? ARGV[index - 1] : nil
  next if previous && VALUE_FLAGS.includes?(previous)
  STDERR.puts "error: please use STDIN instead of -"
  exit 1
end

begin
  Bam2Msa.run
rescue ex : IO::Error
  # Piping to head/less closes stdout early; do not print a scary error.
  exit 0 if ex.message.try(&.includes?("Broken pipe"))
  message = ex.message || "IO error"
  STDERR.puts(message.starts_with?("error:") ? message : "error: #{message}")
  exit 1
rescue ex : Exception
  message = ex.message || "unknown error"
  STDERR.puts(message.starts_with?("error:") ? message : "error: #{message}")
  exit 1
end
