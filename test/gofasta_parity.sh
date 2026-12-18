set -eu
SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
cd "$SCRIPT_DIR"

BIN=${BAM2MSA:-../bin/bam2msa}
GOFASTA=${GOFASTA:-}
command -v samtools >/dev/null 2>&1 || { echo "SKIP: samtools not found" >&2; exit 0; }

TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

REGION_START=15
REGION_END=43
REGION="NC_045512.2_1bp_to_1680bp:${REGION_START}-${REGION_END}"

# bam2msa is the implementation under test.
"$BIN" ref.fa out.bwa.bam "$REGION" --gap-char - --boundary-char - --softclip-char - --span-whole-region-read-only 0 \
  > "$TMP/bam2msa.out" 2> "$TMP/bam2msa.err"
awk -F '\t' 'NR>1{print $5"\t"$1}' "$TMP/bam2msa.out" | sort > "$TMP/bam2msa.tsv"
awk -F '\t' 'NR>1{print $5}' "$TMP/bam2msa.out" | sort -u > "$TMP/ids"

# gofasta is the positive control; reuse the cache when inputs are unchanged.
samtools view -h out.bwa.bam > "$TMP/sample.sam"
if ! python3 "$SCRIPT_DIR/gofasta_cache.py" run \
    --scope parity \
    --id lowbwa_15_43 \
    --input ref=ref.fa \
    --input bam=out.bwa.bam \
    --input sam="$TMP/sample.sam" \
    --key subcommand=sam_toPairAlign \
    --key start="$REGION_START" \
    --key end="$REGION_END" \
    --gofasta "$GOFASTA" \
    --stdout-file "$TMP/gofasta.fa" \
    --stderr-file "$TMP/gofasta.err" \
    -- sam toPairAlign -s "$TMP/sample.sam" -r ref.fa \
       --start "$REGION_START" --end "$REGION_END" -o stdout; then
  echo "error: gofasta sam toPairAlign failed" >&2
  cat "$TMP/gofasta.err" >&2
  exit 1
fi

# Keep only query IDs present in bam2msa, normalize gofasta's uncovered Ns to '-'.
awk '/^>/{if(id!="") print id"\t"seq; split(substr($0,2),a," "); id=a[1]; seq=""; next}{seq=seq$0} END{if(id!="") print id"\t"seq}' \
  "$TMP/gofasta.fa" | sed 's/N/-/g' > "$TMP/gofasta.all.tsv"
awk -F '\t' 'NR==FNR{keep[$1]=1; next} ($1 in keep){print}' "$TMP/ids" "$TMP/gofasta.all.tsv" \
  | sort > "$TMP/gofasta.tsv"

if diff -u "$TMP/gofasta.tsv" "$TMP/bam2msa.tsv"; then
  echo "ok, gofasta toPairAlign parity passed!"
else
  echo "gofasta parity differences above (normalized N->-)." >&2
  echo "gofasta stderr:" >&2
  cat "$TMP/gofasta.err" >&2
  exit 1
fi
