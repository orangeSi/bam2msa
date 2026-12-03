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
