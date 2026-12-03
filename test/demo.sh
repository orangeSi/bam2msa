set -e
cd "$(dirname "$0")"

BIN=${BAM2MSA:-../bin/bam2msa}
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

"$BIN" ref.fa out.bwa.bam NC_045512.2_1bp_to_1680bp:1-1680 --span-whole-region-read-only 0 --gap-char - --boundary-char - --softclip-char - >"$TMP/out.bam2msa"
grep -v '^#' "$TMP/out.bam2msa" | awk -F '\t' '{print ">"$4"\n"$2"\n>"$5"\n"$1}' | sed 's/:.*//' >"$TMP/out.bam2msa.msa"
sed 's/^>_R_/>/' ../data/out.mafft.msa > "$TMP/control"

if diff "$TMP/control" "$TMP/out.bam2msa.msa";
then
	echo "ok, test passed!"
else
	echo "sorry, test failed! give a issue to me please~~~"
	exit 1
fi
