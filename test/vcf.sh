#!/bin/sh
set -eu

ROOT=$(cd "$(dirname "$0")/.." && pwd)
cd "$ROOT"

BIN=${BAM2MSA:-$ROOT/bin/bam2msa}
[ -x "$BIN" ] || { echo "error: BAM2MSA=$BIN is not executable" >&2; exit 1; }

MANIFEST=test/positive/synthetic/manifest.tsv
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
COUNT=0
FAILS=0
tail -n +2 "$MANIFEST" > "$TMP/manifest.tsv"

while IFS="$(printf '\t')" read -r id source mode bam ref region primary_only span_whole gap_char boundary_char softclip_char expected_tsv expected_fa small note; do
  [ -n "$id" ] || continue
  expected="test/positive/synthetic/cases/$id/expected.vcf"
  if [ ! -s "$expected" ]; then
    echo "FAIL $id: missing $expected" >&2
    exit 1
  fi
  "$BIN" "$ref" "$bam" "$region" \
    --primary-only "$primary_only" \
    --span-whole-region-read-only "$span_whole" \
    --gap-char "$gap_char" \
    --boundary-char "$boundary_char" \
    --softclip-char "$softclip_char" \
    --vcf "$TMP/out.vcf" \
    > "$TMP/stdout" 2> "$TMP/stderr" || {
      echo "FAIL $id: bam2msa exited non-zero" >&2
      cat "$TMP/stderr" >&2
      exit 1
    }
  if ! cmp "$expected" "$TMP/out.vcf"; then
    echo "FAIL $id: expected VCF differs" >&2
    diff -u "$expected" "$TMP/out.vcf" | head -40 >&2
    FAILS=$((FAILS + 1))
  fi
  COUNT=$((COUNT + 1))
done < "$TMP/manifest.tsv"

# stdout must be unchanged by --vcf.
"$BIN" test/positive/synthetic/ref.fa test/positive/synthetic/cases/insertion_inside/sample.bam chr1:1-200 \
  > "$TMP/plain.out"
"$BIN" test/positive/synthetic/ref.fa test/positive/synthetic/cases/insertion_inside/sample.bam chr1:1-200 \
  --vcf "$TMP/insertion.vcf" > "$TMP/vcf.out"
cmp "$TMP/plain.out" "$TMP/vcf.out"
cmp test/positive/synthetic/cases/insertion_inside/expected.vcf "$TMP/insertion.vcf"

# --msa and --vcf can be combined.
"$BIN" test/positive/synthetic/ref.fa test/positive/synthetic/cases/insertion_inside/sample.bam chr1:1-200 \
  --msa > "$TMP/insertion.plain.fa"
"$BIN" test/positive/synthetic/ref.fa test/positive/synthetic/cases/insertion_inside/sample.bam chr1:1-200 \
  --msa --vcf "$TMP/insertion-msa.vcf" > "$TMP/insertion.msa.fa"
cmp "$TMP/insertion.plain.fa" "$TMP/insertion.msa.fa"
cmp test/positive/synthetic/cases/insertion_inside/expected.vcf "$TMP/insertion-msa.vcf"

# VCF stays plain even when stdout colorization is enabled.
"$BIN" test/positive/synthetic/ref.fa test/positive/synthetic/cases/chars_combo_full/sample.bam chr1:1-200 \
  --colorize-snp-indel 1 --vcf "$TMP/color.vcf" > "$TMP/color.out"
if grep -q "$(printf '\033')" "$TMP/color.vcf"; then
  echo "FAIL: ANSI escapes leaked into VCF" >&2
  exit 1
fi

# --vcf - must be rejected before producing output.
if "$BIN" test/positive/synthetic/ref.fa test/positive/synthetic/cases/insertion_inside/sample.bam chr1:1-200 \
    --vcf - > "$TMP/bad.out" 2> "$TMP/bad.err"; then
  echo "FAIL: --vcf - accepted" >&2
  exit 1
fi
[ ! -s "$TMP/bad.out" ] || { echo "FAIL: output written before --vcf - error" >&2; exit 1; }

if [ "$FAILS" -ne 0 ]; then
  exit 1
fi
echo "ok, VCF positive tests passed: $COUNT cases"
