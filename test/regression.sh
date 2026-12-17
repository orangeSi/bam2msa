set -eu
cd "$(dirname "$0")"

BIN=${BAM2MSA:-../bin/bam2msa}
[ -x "$BIN" ] || { echo "error: BAM2MSA=$BIN is not executable" >&2; exit 1; }

TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

REGION=NC_045512.2_1bp_to_1680bp:15-43
SEQ=CCTTCCCAGGTAACAAACCAACCAACTTT
HEADER='#query_msa'

fail() { echo "FAIL: $*" >&2; exit 1; }
lines() { wc -l < "$1" | tr -d ' '; }

# 1. H and P clipping
printf 'r1\t0\tNC_045512.2_1bp_to_1680bp\t15\t60\t10H29M10H\t*\t0\t0\t%s\t*\n' "$SEQ" > "$TMP/h.sam"
"$BIN" ref.fa STDIN "$REGION" < "$TMP/h.sam" > "$TMP/h.out" 2> "$TMP/h.err"
[ "$(lines "$TMP/h.out")" -eq 2 ] || fail "H-clip output rows"
grep -q "$SEQ" "$TMP/h.out" || fail "H-clip sequence"

printf 'r1\t0\tNC_045512.2_1bp_to_1680bp\t15\t60\t14M1P15M\t*\t0\t0\t%s\t*\n' "$SEQ" > "$TMP/p.sam"
"$BIN" ref.fa STDIN "$REGION" < "$TMP/p.sam" > "$TMP/p.out" 2> "$TMP/p.err"
[ "$(lines "$TMP/p.out")" -eq 2 ] || fail "P-padding output rows"

# 2. SEQ=* is skipped, not crashed
printf 'r1\t0\tNC_045512.2_1bp_to_1680bp\t15\t60\t29M\t*\t0\t0\t*\t*\n' > "$TMP/star.sam"
"$BIN" ref.fa STDIN "$REGION" < "$TMP/star.sam" > "$TMP/star.out" 2> "$TMP/star.err"
[ "$(lines "$TMP/star.out")" -eq 1 ] || fail "SEQ=* should produce header only"

# 2b. "-" is rejected with a clear message
if "$BIN" ref.fa - "$REGION" < "$TMP/h.sam" > "$TMP/o" 2> "$TMP/e"; then
  fail "- accepted as BAM"
fi
grep -q 'use STDIN instead of -' "$TMP/e" || fail "- error message"

# 3. Invalid regions fail cleanly
if "$BIN" ref.fa STDIN NC_045512.2_1bp_to_1680bp:0-10 </dev/null > "$TMP/o" 2> "$TMP/e"; then fail "region 0 accepted"; fi
grep -q 'region start must be >= 1' "$TMP/e" || fail "region 0 message"

if "$BIN" ref.fa out.bwa.bam NC_045512.2_1bp_to_1680bp:2000-2100 > "$TMP/o" 2> "$TMP/e"; then fail "region beyond reference accepted"; fi
grep -q 'total size' "$TMP/e" || fail "region beyond message"

if "$BIN" ref.fa out.bwa.bam '' > "$TMP/o" 2> "$TMP/e"; then fail "empty region accepted"; fi
grep -q 'no valid region' "$TMP/e" || fail "empty region message"

# 4. Reversed region is normalized
"$BIN" ref.fa out.bwa.bam NC_045512.2_1bp_to_1680bp:43-15 > "$TMP/rev.out" 2> "$TMP/rev.err"
grep -q ':15-43' "$TMP/rev.out" || fail "reversed region not normalized"
grep -q 'clone1' "$TMP/rev.out" || fail "reversed region output"

# 5. STDIN read outside region is ignored
printf 'r1\t0\tNC_045512.2_1bp_to_1680bp\t500\t60\t29M\t*\t0\t0\tAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\t*\n' > "$TMP/outside.sam"
"$BIN" ref.fa STDIN "$REGION" < "$TMP/outside.sam" > "$TMP/outside.out" 2> "$TMP/outside.err"
[ "$(lines "$TMP/outside.out")" -eq 1 ] || fail "outside read produced a row"

# 6. Multiple regions with STDIN are rejected
printf 'r1\t0\tNC_045512.2_1bp_to_1680bp\t1\t60\t29M\t*\t0\t0\tATTAAAGGTTTATACCTTCCCAGGTAACA\t*\n' > "$TMP/one.sam"
if "$BIN" ref.fa STDIN "NC_045512.2_1bp_to_1680bp:1-29,NC_045512.2_1bp_to_1680bp:30-58" < "$TMP/one.sam" > "$TMP/o" 2> "$TMP/e"; then
  fail "multi-region STDIN accepted"
fi
grep -q 'only one region' "$TMP/e" || fail "multi-region STDIN message"

# 7. Timing goes to stderr only
"$BIN" ref.fa out.bwa.bam "$REGION" --measure-run-time 1 > "$TMP/t.out" 2> "$TMP/t.err"
if grep -q '^##' "$TMP/t.out"; then fail "timing leaked to stdout"; fi
grep -q '## read_fasta cost' "$TMP/t.err" || fail "timing missing from stderr"

# 8. Alternate index naming: x.bam + x.bai
cp out.bwa.bam "$TMP/x.bam"
cp out.bwa.bam.bai "$TMP/x.bai"
"$BIN" ref.fa "$TMP/x.bam" NC_045512.2_1bp_to_1680bp:1-10 > "$TMP/x.out" 2> "$TMP/x.err"
[ "$(lines "$TMP/x.out")" -ge 2 ] || fail "alternate .bai not accepted"

# 9. BAM path with spaces
cp out.bwa.bam "$TMP/a b.bam"
cp out.bwa.bam.bai "$TMP/a b.bam.bai"
"$BIN" ref.fa "$TMP/a b.bam" NC_045512.2_1bp_to_1680bp:1-10 > "$TMP/space.out" 2> "$TMP/space.err"
[ "$(lines "$TMP/space.out")" -ge 2 ] || fail "path with spaces failed"

# 10. Missing index fails cleanly
cp out.bwa.bam "$TMP/noidx.bam"
if "$BIN" ref.fa "$TMP/noidx.bam" NC_045512.2_1bp_to_1680bp:1-10 > "$TMP/o" 2> "$TMP/e"; then
  fail "missing index accepted"
fi
grep -q 'index' "$TMP/e" || fail "missing index message"

# 10b. BAM/FASTA length mismatch fails before writing a header
awk 'BEGIN{print ">NC_045512.2_1bp_to_1680bp"} /^>/{next} {print substr($0,1,100); exit}' ref.fa > "$TMP/short.fa"
if "$BIN" "$TMP/short.fa" out.bwa.bam "$REGION" > "$TMP/o" 2> "$TMP/e"; then
  fail "BAM/FASTA length mismatch accepted"
fi
[ ! -s "$TMP/o" ] || fail "header written before BAM/FASTA mismatch error"
grep -q 'length' "$TMP/e" || fail "BAM/FASTA mismatch message"

# 10c. Default boundary/softclip characters and metadata columns
CHAR_BAM=positive/synthetic/cases/chars_combo_full/sample.bam
CHAR_REF=positive/synthetic/ref.fa
"$BIN" "$CHAR_REF" "$CHAR_BAM" chr1:1-200 > "$TMP/chars.out" 2> "$TMP/chars.err"
grep -q 'ref_align_start' "$TMP/chars.out" || fail "metadata header missing"
grep -q 'read_align_start' "$TMP/chars.out" || fail "read coordinate header missing"
! grep -q 'read_start' "$TMP/chars.out" || fail "old read_start metadata header still present"
awk -F '\t' '!/^#/ && NF >= 18 {
  if (index($2, "~") || index($2, "s")) exit 1
  if (!index($1, "~") || !index($1, "s") || !index($1, "-")) exit 1
  if ($12 != 20 || $13 != 51 || $14 != 3 || $15 != 3) exit 1
  if ($16 != 4 || $17 != 35 || $18 != 38) exit 1
}' "$TMP/chars.out" || fail "default boundary/softclip/ref/metadata mismatch"

# 11. CRAM input with a CRAM index
if command -v samtools >/dev/null 2>&1; then
  cp ref.fa "$TMP/cram_ref.fa"
  if samtools view -C -T "$TMP/cram_ref.fa" out.bwa.bam > "$TMP/test.cram" 2> "$TMP/cram.err" && samtools index "$TMP/test.cram" 2>> "$TMP/cram.err"; then
    "$BIN" "$TMP/cram_ref.fa" "$TMP/test.cram" "$REGION" --gap-char - --boundary-char - --softclip-char - > "$TMP/cram.out" 2> "$TMP/cram.err2"
    [ "$(lines "$TMP/cram.out")" -ge 2 ] || fail "CRAM input produced no rows"
  fi
fi

# 12. Format 2 still emits a ref row before query rows
"$BIN" ref.fa out.bwa.bam NC_045512.2_1bp_to_1680bp:15-43 --output-format 2 > "$TMP/f2.out" 2> "$TMP/f2.err"
grep -q '^ref	' "$TMP/f2.out" || fail "format 2 reference row"
grep -q '^query	' "$TMP/f2.out" || fail "format 2 query rows"

echo "ok, regression tests passed!"
