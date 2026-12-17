#!/bin/sh
set -eu

ROOT=$(cd "$(dirname "$0")/.." && pwd)
cd "$ROOT"

BIN=${BAM2MSA:-$ROOT/bin/bam2msa}
[ -x "$BIN" ] || { echo "error: BAM2MSA=$BIN is not executable" >&2; exit 1; }

REF=test/positive/synthetic/ref.fa
BAM=test/positive/synthetic/cases/grid_full_mismatch_X/sample.bam
EXPECTED_VCF=test/positive/synthetic/cases/grid_full_mismatch_X/expected.vcf
REGION=chr1:1-200
FIXTURES=test/annotation/fixtures

TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

"$BIN" "$REF" "$BAM" "$REGION" > "$TMP/plain.out"
"$BIN" "$REF" "$BAM" "$REGION" --msa > "$TMP/plain.fa"
"$BIN" "$REF" "$BAM" "$REGION" --vcf "$TMP/plain.vcf" > "$TMP/plain-vcf.out"
cmp "$EXPECTED_VCF" "$TMP/plain.vcf"
cmp "$TMP/plain.out" "$TMP/plain-vcf.out"

# GFF3, GTF, and GenBank annotations produce the expected TSV and leave stdout unchanged.
for format in gff3 gtf gb; do
  "$BIN" "$REF" "$BAM" "$REGION" \
    --annotation "$FIXTURES/test.$format" \
    --annotation-out "$TMP/out.$format.tsv" \
    > "$TMP/stdout.$format"
  cmp "$FIXTURES/expected.$format.tsv" "$TMP/out.$format.tsv"
  cmp "$TMP/plain.out" "$TMP/stdout.$format"
done

# Multiple requested regions emit annotation rows in requested region order.
MULTI_BAM="$FIXTURES/multi_region.bam"
"$BIN" "$REF" "$MULTI_BAM" "chr2:1-30,chr1:1-30" \
  --annotation "$FIXTURES/multi_region.gff3" \
  --annotation-out "$TMP/multi-region.tsv" \
  > "$TMP/multi-region.out"
cmp "$FIXTURES/expected.multi_region.tsv" "$TMP/multi-region.tsv"

# Overlapping CDS/transcript annotations emit per-CDS detail and read_cds rows.
"$BIN" "$REF" "$BAM" "$REGION" \
  --annotation "$FIXTURES/overlapping.gff3" \
  --annotation-out "$TMP/overlapping.tsv" \
  > "$TMP/overlapping.out"
cmp "$FIXTURES/expected.overlapping.tsv" "$TMP/overlapping.tsv"

# Explicit format selection works even without a recognized extension.
cp "$FIXTURES/test.gff3" "$TMP/annotation.input"
"$BIN" "$REF" "$BAM" "$REGION" \
  --annotation "$TMP/annotation.input" \
  --annotation-format gff3 \
  --annotation-out "$TMP/explicit.tsv" \
  > "$TMP/explicit.out"
cmp "$FIXTURES/expected.gff3.tsv" "$TMP/explicit.tsv"
cmp "$TMP/plain.out" "$TMP/explicit.out"

# Annotation with --vcf shares the same extracted variants and preserves VCF output.
"$BIN" "$REF" "$BAM" "$REGION" \
  --annotation "$FIXTURES/test.gff3" \
  --annotation-out "$TMP/with-vcf.tsv" \
  --vcf "$TMP/with-vcf.vcf" \
  > "$TMP/with-vcf.out"
cmp "$FIXTURES/expected.gff3.tsv" "$TMP/with-vcf.tsv"
cmp "$EXPECTED_VCF" "$TMP/with-vcf.vcf"
cmp "$TMP/plain.out" "$TMP/with-vcf.out"

# Annotation works in --msa mode without changing FASTA output.
"$BIN" "$REF" "$BAM" "$REGION" \
  --annotation "$FIXTURES/test.gff3" \
  --annotation-out "$TMP/with-msa.tsv" \
  --msa \
  > "$TMP/with-msa.fa"
cmp "$FIXTURES/expected.gff3.tsv" "$TMP/with-msa.tsv"
cmp "$TMP/plain.fa" "$TMP/with-msa.fa"

# Explicit genetic-code override is accepted and produces the expected annotation.
"$BIN" "$REF" "$BAM" "$REGION" \
  --annotation "$FIXTURES/test.gff3" \
  --annotation-out "$TMP/gc11.tsv" \
  --genetic-code 11 \
  > "$TMP/gc11.out"
cmp "$FIXTURES/expected.gff3.tsv" "$TMP/gc11.tsv"
cmp "$TMP/plain.out" "$TMP/gc11.out"

# Colorized stdout never leaks ANSI escapes into annotation TSV.
"$BIN" "$REF" "$BAM" "$REGION" \
  --colorize-snp-indel 1 \
  --annotation "$FIXTURES/test.gff3" \
  --annotation-out "$TMP/color.tsv" \
  > "$TMP/color.out"
cmp "$FIXTURES/expected.gff3.tsv" "$TMP/color.tsv"
if grep -q "$(printf '\033')" "$TMP/color.tsv"; then
  echo "FAIL: ANSI escapes leaked into annotation TSV" >&2
  exit 1
fi

# --annotation requires --annotation-out and fails before writing stdout.
if "$BIN" "$REF" "$BAM" "$REGION" \
    --annotation "$FIXTURES/test.gff3" \
    > "$TMP/missing-out.out" 2> "$TMP/missing-out.err"; then
  echo "FAIL: --annotation without --annotation-out accepted" >&2
  exit 1
fi
[ ! -s "$TMP/missing-out.out" ] || { echo "FAIL: stdout written before missing --annotation-out error" >&2; exit 1; }
grep -q "error:" "$TMP/missing-out.err"

if "$BIN" "$REF" "$BAM" "$REGION" \
    --annotation-out "$TMP/orphan.tsv" \
    > "$TMP/orphan.out" 2> "$TMP/orphan.err"; then
  echo "FAIL: --annotation-out without --annotation accepted" >&2
  exit 1
fi
[ ! -e "$TMP/orphan.tsv" ] || { echo "FAIL: annotation output created without --annotation" >&2; exit 1; }
grep -q "error:" "$TMP/orphan.err"

# --annotation-out - is rejected.
if "$BIN" "$REF" "$BAM" "$REGION" \
    --annotation "$FIXTURES/test.gff3" \
    --annotation-out - \
    > "$TMP/dash.out" 2> "$TMP/dash.err"; then
  echo "FAIL: --annotation-out - accepted" >&2
  exit 1
fi
[ ! -s "$TMP/dash.out" ] || { echo "FAIL: stdout written before --annotation-out - error" >&2; exit 1; }
grep -q "error:" "$TMP/dash.err"

# Output paths must not overwrite BAM, reference, annotation, or VCF inputs.
cp "$REF" "$TMP/input.ref.fa"
cp "$BAM" "$TMP/input.bam"
cp "$BAM.bai" "$TMP/input.bam.bai"
cp "$FIXTURES/test.gff3" "$TMP/input.gff3"

if "$BIN" "$TMP/input.ref.fa" "$TMP/input.bam" "$REGION" \
    --annotation "$FIXTURES/test.gff3" \
    --annotation-out "$TMP/input.bam" \
    > "$TMP/overwrite-bam.out" 2> "$TMP/overwrite-bam.err"; then
  echo "FAIL: --annotation-out accepted BAM path" >&2
  exit 1
fi
cmp "$BAM" "$TMP/input.bam"
[ ! -s "$TMP/overwrite-bam.out" ] || { echo "FAIL: stdout written before BAM overwrite error" >&2; exit 1; }
grep -q "error:" "$TMP/overwrite-bam.err"

if "$BIN" "$TMP/input.ref.fa" "$TMP/input.bam" "$REGION" \
    --annotation "$FIXTURES/test.gff3" \
    --annotation-out "$TMP/input.ref.fa" \
    > "$TMP/overwrite-ref.out" 2> "$TMP/overwrite-ref.err"; then
  echo "FAIL: --annotation-out accepted reference path" >&2
  exit 1
fi
cmp "$REF" "$TMP/input.ref.fa"
[ ! -s "$TMP/overwrite-ref.out" ] || { echo "FAIL: stdout written before reference overwrite error" >&2; exit 1; }
grep -q "error:" "$TMP/overwrite-ref.err"

if "$BIN" "$REF" "$BAM" "$REGION" \
    --annotation "$TMP/input.gff3" \
    --annotation-out "$TMP/input.gff3" \
    > "$TMP/overwrite-annotation.out" 2> "$TMP/overwrite-annotation.err"; then
  echo "FAIL: --annotation-out accepted annotation path" >&2
  exit 1
fi
cmp "$FIXTURES/test.gff3" "$TMP/input.gff3"
[ ! -s "$TMP/overwrite-annotation.out" ] || { echo "FAIL: stdout written before annotation overwrite error" >&2; exit 1; }
grep -q "error:" "$TMP/overwrite-annotation.err"

if "$BIN" "$REF" "$BAM" "$REGION" \
    --annotation "$FIXTURES/test.gff3" \
    --annotation-out "$TMP/same.vcf" \
    --vcf "$TMP/same.vcf" \
    > "$TMP/overwrite-vcf.out" 2> "$TMP/overwrite-vcf.err"; then
  echo "FAIL: --annotation-out accepted --vcf path" >&2
  exit 1
fi
[ ! -e "$TMP/same.vcf" ] || { echo "FAIL: VCF/annotation path was created despite overwrite error" >&2; exit 1; }
[ ! -s "$TMP/overwrite-vcf.out" ] || { echo "FAIL: stdout written before VCF overwrite error" >&2; exit 1; }
grep -q "error:" "$TMP/overwrite-vcf.err"

# --vcf must not overwrite the annotation input.
if "$BIN" "$REF" "$BAM" "$REGION" \
    --annotation "$TMP/input.gff3" \
    --annotation-out "$TMP/safe.tsv" \
    --vcf "$TMP/input.gff3" \
    > "$TMP/vcf-overwrite-annotation.out" 2> "$TMP/vcf-overwrite-annotation.err"; then
  echo "FAIL: --vcf accepted annotation input path" >&2
  exit 1
fi
cmp "$FIXTURES/test.gff3" "$TMP/input.gff3"
[ ! -e "$TMP/safe.tsv" ] || { echo "FAIL: annotation output created despite VCF overwrite error" >&2; exit 1; }
[ ! -s "$TMP/vcf-overwrite-annotation.out" ] || { echo "FAIL: stdout written before VCF overwrite annotation error" >&2; exit 1; }
grep -q "error:" "$TMP/vcf-overwrite-annotation.err"

# Malformed annotation fails cleanly without stdout, output, or temp files.
printf '##gff-version 3\nchr1\ttest\tCDS\tnotanint\t50\t.\t+\t0\tID=cds1\n' > "$TMP/malformed.gff3"
if "$BIN" "$REF" "$BAM" "$REGION" \
    --annotation "$TMP/malformed.gff3" \
    --annotation-out "$TMP/malformed.tsv" \
    > "$TMP/malformed.out" 2> "$TMP/malformed.err"; then
  echo "FAIL: malformed annotation accepted" >&2
  exit 1
fi
[ ! -e "$TMP/malformed.tsv" ] || { echo "FAIL: annotation output created for malformed annotation" >&2; exit 1; }
if ls "$TMP"/malformed.tsv.tmp.* >/dev/null 2>&1; then
  echo "FAIL: annotation temp file leaked after malformed annotation" >&2
  exit 1
fi
[ ! -s "$TMP/malformed.out" ] || { echo "FAIL: stdout written before malformed annotation error" >&2; exit 1; }
grep -q "error:" "$TMP/malformed.err"

# Explicit --genetic-code overrides annotation transl_table metadata.
sed 's/ID=cds1;Parent=tx1/ID=cds1;Parent=tx1;transl_table=99/' "$FIXTURES/test.gff3" > "$TMP/override.gff3"
if "$BIN" "$REF" "$BAM" "$REGION" \
    --annotation "$TMP/override.gff3" \
    --annotation-out "$TMP/override-required.tsv" \
    > "$TMP/override-required.out" 2> "$TMP/override-required.err"; then
  echo "FAIL: unsupported annotation transl_table accepted without override" >&2
  exit 1
fi
[ ! -e "$TMP/override-required.tsv" ] || { echo "FAIL: annotation output created for unsupported transl_table" >&2; exit 1; }
grep -q "error:" "$TMP/override-required.err"
"$BIN" "$REF" "$BAM" "$REGION" \
  --annotation "$TMP/override.gff3" \
  --genetic-code 11 \
  --annotation-out "$TMP/override.tsv" \
  > "$TMP/override.out"
cmp "$FIXTURES/expected.gff3.tsv" "$TMP/override.tsv"
cmp "$TMP/plain.out" "$TMP/override.out"

# Invalid annotation format and genetic code fail with error: before output.
if "$BIN" "$REF" "$BAM" "$REGION" \
    --annotation "$FIXTURES/test.gff3" \
    --annotation-format bogus \
    --annotation-out "$TMP/bad-format.tsv" \
    > "$TMP/bad-format.out" 2> "$TMP/bad-format.err"; then
  echo "FAIL: invalid --annotation-format accepted" >&2
  exit 1
fi
[ ! -e "$TMP/bad-format.tsv" ] || { echo "FAIL: annotation output created for invalid format" >&2; exit 1; }
[ ! -s "$TMP/bad-format.out" ] || { echo "FAIL: stdout written before invalid format error" >&2; exit 1; }
grep -q "error:" "$TMP/bad-format.err"

if "$BIN" "$REF" "$BAM" "$REGION" \
    --annotation "$FIXTURES/test.gff3" \
    --genetic-code 99 \
    --annotation-out "$TMP/bad-code.tsv" \
    > "$TMP/bad-code.out" 2> "$TMP/bad-code.err"; then
  echo "FAIL: invalid --genetic-code accepted" >&2
  exit 1
fi
[ ! -e "$TMP/bad-code.tsv" ] || { echo "FAIL: annotation output created for invalid genetic code" >&2; exit 1; }
[ ! -s "$TMP/bad-code.out" ] || { echo "FAIL: stdout written before invalid genetic code error" >&2; exit 1; }
grep -q "error:" "$TMP/bad-code.err"

echo "ok, annotation CLI tests passed!"
