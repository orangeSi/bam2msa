#!/bin/sh
set -eu

ROOT=$(cd "$(dirname "$0")/.." && pwd)
cd "$ROOT"

BIN=${BAM2MSA:-$ROOT/bin/bam2msa}
[ -x "$BIN" ] || { echo "error: BAM2MSA=$BIN is not executable" >&2; exit 1; }

TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

cat > "$TMP/ref.fa" <<'EOF'
>chr1
ACGTACGT
EOF

cat > "$TMP/reads.sam" <<'EOF'
@HD	VN:1.6	SO:unsorted
@SQ	SN:chr1	LN:8
r1	0	chr1	1	60	2M2I2M	*	0	0	ACGGGT	*
r2	0	chr1	1	60	4M	*	0	0	ACGT	*
EOF

"$BIN" "$TMP/ref.fa" STDIN chr1:1-4 --msa < "$TMP/reads.sam" > "$TMP/out.fa"

cat > "$TMP/expected.fa" <<'EOF'
>ref_chr1:1-4
AC--GT
>r1
ACGGGT
>r2
AC--GT
EOF

cmp "$TMP/expected.fa" "$TMP/out.fa"
echo "ok, global MSA CLI test passed!"

cat > "$TMP/terminal.sam" <<'EOF'
@HD	VN:1.6	SO:unsorted
@SQ	SN:chr1	LN:8
r1	0	chr1	1	60	4M1I	*	0	0	ACGTA	*
EOF

"$BIN" "$TMP/ref.fa" STDIN chr1:1-4 --msa < "$TMP/terminal.sam" > "$TMP/terminal.fa"

cat > "$TMP/terminal.expected.fa" <<'EOF'
>ref_chr1:1-4
ACGT-
>r1
ACGTA
EOF

cmp "$TMP/terminal.expected.fa" "$TMP/terminal.fa"
echo "ok, terminal insertion MSA CLI test passed!"

samtools view -b -o "$TMP/reads.bam" "$TMP/reads.sam"
samtools index "$TMP/reads.bam"

"$BIN" "$TMP/ref.fa" "$TMP/reads.bam" "chr1:1-4,chr1:5-8" --msa > "$TMP/multi.fa"

cat > "$TMP/multi.expected.fa" <<'EOF'
>ref_chr1:1-4
AC--GT
>r1
ACGGGT
>r2
AC--GT
>ref_chr1:5-8
ACGT
EOF

cmp "$TMP/multi.expected.fa" "$TMP/multi.fa"

CRISPRESSO2_REF=test/positive/public/crispresso2/ref/smallGenome.fa
CRISPRESSO2_BAM=test/positive/public/crispresso2/bam/Both.Cas9.fastq.smallGenome.bam

"$BIN" "$CRISPRESSO2_REF" "$CRISPRESSO2_BAM" chr9:1000-1039 --msa > "$TMP/crispresso2.fa"

grep -q '^>ref_chr9:1000-1039$' "$TMP/crispresso2.fa"
[ "$(grep -c '^>' "$TMP/crispresso2.fa")" -eq 237 ]
if awk 'BEGIN{width=0;bad=0} !/^>/ { if (width == 0) width=length($0); if (length($0) != width) bad=1 } END{exit bad}' "$TMP/crispresso2.fa"; then
  :
else
  echo "FAIL: CRISPResso2 MSA rows have unequal lengths" >&2
  exit 1
fi
if awk '!/^>/ && /[~s]/ { bad = 1 } END { exit bad ? 0 : 1 }' "$TMP/crispresso2.fa"; then
  echo "FAIL: boundary/softclip characters leaked into MSA output" >&2
  exit 1
fi
echo "ok, multi-region and CRISPResso2 MSA tests passed!"
