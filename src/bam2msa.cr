require "./bam2msa_cli"

if ARGV.any? { |arg| arg == "-" }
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
