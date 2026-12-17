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

check_coords() {
  label=$1
  bam=$2
  region=$3
  qid=$4
  rstart=$5
  rend=$6
  sleft=$7
  sright=$8
  ras=$9
  shift 9
  rae=$1
  rlen=$2
  "$BIN" test/positive/synthetic/ref.fa "$bam" "$region" --output-format 1 > "$TMP/$label.coords.tsv"
  awk -F '\t' -v id="$qid" -v rstart="$rstart" -v rend="$rend" -v sleft="$sleft" -v sright="$sright" -v ras="$ras" -v rae="$rae" -v rlen="$rlen" '
    !/^#/ && $5 == id {
      found = 1
      if ($12 != rstart || $13 != rend || $14 != sleft || $15 != sright || $16 != ras || $17 != rae || $18 != rlen) {
        print "coordinate mismatch for " id ": got " $12 "," $13 "," $14 "," $15 "," $16 "," $17 "," $18 > "/dev/stderr"
        exit 1
      }
    }
    END { if (!found) exit 1 }
  ' "$TMP/$label.coords.tsv"
}

check_coords chars_combo_full test/positive/synthetic/cases/chars_combo_full/sample.bam chr1:1-200 r1 20 51 3 3 4 35 38
check_coords hard_left test/positive/synthetic/cases/hard_left/sample.bam chr1:1-200 r1 1 50 0 0 6 55 55
check_coords hard_right test/positive/synthetic/cases/hard_right/sample.bam chr1:1-200 r1 1 50 0 0 1 50 55
check_coords hard_and_soft test/positive/synthetic/cases/hard_and_soft/sample.bam chr1:1-200 r1 1 100 2 2 6 105 110
check_coords insertion_inside test/positive/synthetic/cases/insertion_inside/sample.bam chr1:1-20 r1 1 50 0 0 1 52 52

"$BIN" test/positive/public/gofasta/ref/ref.fasta test/positive/public/gofasta/bam/aln_pairwise.bam ref:1-120 --output-format 1 > "$TMP/s4.coords.tsv"
awk -F '\t' -v id="s4" '
  !/^#/ && $5 == id {
    found = 1
    if ($12 != 5 || $13 != 114 || $14 != 0 || $15 != 0 || $16 != 1 || $17 != 110 || $18 != 115) exit 1
  }
  END { if (!found) exit 1 }
' "$TMP/s4.coords.tsv"

echo "ok, MSA coordinate metadata tests passed!"
