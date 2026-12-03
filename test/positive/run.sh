#!/bin/sh
set -eu

ROOT=$(cd "$(dirname "$0")/../.." && pwd)
cd "$ROOT"

BIN=${BAM2MSA:-$ROOT/bin/bam2msa}
[ -x "$BIN" ] || { echo "error: BAM2MSA=$BIN is not executable" >&2; exit 1; }

SMALL_ONLY=${POSITIVE_SMALL:-0}
MANIFEST="$ROOT/test/positive/manifest.tsv"
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
FAILS=0
TOTAL=0

# Skip the header row.
tail -n +2 "$MANIFEST" | while IFS="$(printf '\t')" read -r id source mode bam ref region primary_only span_whole gap_char boundary_char softclip_char expected_tsv expected_fa small note; do
  [ -n "$id" ] || continue
  if [ "$SMALL_ONLY" = "1" ] && [ "$small" != "1" ]; then
    continue
  fi
  for f in "$bam" "$ref" "$expected_tsv" "$expected_fa"; do
    if [ ! -s "$f" ]; then
      echo "FAIL $id: missing or empty $f" >&2
      exit 1
    fi
  done
  if ! grep -q '^>' "$expected_fa"; then
    echo "FAIL $id: expected_fa has no FASTA records" >&2
    exit 1
  fi

  if ! "$BIN" "$ref" "$bam" "$region" \
      --primary-only "$primary_only" \
      --span-whole-region-read-only "$span_whole" \
      --gap-char "$gap_char" \
      --boundary-char "$boundary_char" \
      --softclip-char "$softclip_char" \
      > "$TMP/out" 2> "$TMP/err"; then
    echo "FAIL $id: bam2msa exited non-zero" >&2
    cat "$TMP/err" >&2
    exit 1
  fi

  awk -F '\t' '!/^#/ && NF >= 5 {print $5"\t"$1"\t"$2}' "$TMP/out" | LC_ALL=C sort > "$TMP/got"
  tail -n +2 "$expected_tsv" | LC_ALL=C sort > "$TMP/exp"
  if ! diff -u "$TMP/exp" "$TMP/got" > "$TMP/diff"; then
    echo "FAIL $id ($source/$mode): expected MSA mismatch" >&2
    cat "$TMP/diff" >&2
    exit 1
  fi
  echo "ok $id ($source/$mode)"
done

# The loop runs in a subshell because it is in a pipeline; count independently.
TOTAL=$(tail -n +2 "$MANIFEST" | awk -F '\t' -v s="$SMALL_ONLY" 'NF>1 && (s!="1" || $14=="1") {n++} END{print n+0}')
echo "ok, positive tests passed: $TOTAL cases (small_only=$SMALL_ONLY)"
