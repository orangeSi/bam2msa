#!/bin/sh
set -eu

ROOT=$(cd "$(dirname "$0")/.." && pwd)
cd "$ROOT"

BIN=${BAM2MSA:-$ROOT/bin/bam2msa}
[ -x "$BIN" ] || { echo "error: BAM2MSA=$BIN is not executable" >&2; exit 1; }

REF=test/positive/synthetic/ref.fa
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

"$BIN" "$REF" test/positive/synthetic/cases/insertion_inside/sample.bam chr1:1-20 \
  --colorize-snp-indel 1 --output-format 1 | cut -f1-3 > "$TMP/ins.cut"
"$BIN" "$REF" test/positive/synthetic/cases/insertion_inside/sample.bam chr1:1-20 \
  --colorize-snp-indel 0 --output-format 1 | cut -f1-3 > "$TMP/ins.plain"
"$BIN" "$REF" test/positive/synthetic/cases/deletion_inside/sample.bam chr1:1-20 \
  --colorize-snp-indel 1 --output-format 1 | cut -f1-3 > "$TMP/del.cut"
"$BIN" "$REF" test/positive/synthetic/cases/deletion_inside/sample.bam chr1:1-20 \
  --colorize-snp-indel 0 --output-format 1 | cut -f1-3 > "$TMP/del.plain"
"$BIN" "$REF" test/positive/synthetic/cases/grid_full_mismatch_X/sample.bam chr1:1-200 \
  --colorize-snp-indel 1 --output-format 1 | cut -f1-3 > "$TMP/snp.cut"
"$BIN" "$REF" test/positive/synthetic/cases/grid_full_mismatch_X/sample.bam chr1:1-200 \
  --colorize-snp-indel 0 --output-format 1 | cut -f1-3 > "$TMP/snp.plain"
"$BIN" "$REF" test/positive/synthetic/cases/chars_combo_full/sample.bam chr1:1-200 \
  --colorize-snp-indel 1 --output-format 2 | cut -f3 > "$TMP/fmt2.cut"
"$BIN" "$REF" test/positive/synthetic/cases/chars_combo_full/sample.bam chr1:1-200 \
  --colorize-snp-indel 0 --output-format 2 | cut -f3 > "$TMP/fmt2.plain"
"$BIN" "$REF" test/positive/synthetic/cases/insertion_inside/sample.bam chr1:1-20 \
  --colorize-snp-indel 0 --output-format 1 > "$TMP/plain.out"
"$BIN" "$REF" test/positive/synthetic/cases/insertion_inside/sample.bam chr1:1-20 \
  --colorize-snp-indel 1 --output-format 1 --msa > "$TMP/msa.out"

python3 - "$TMP" <<'PY'
import re
import sys
from pathlib import Path

root = Path(sys.argv[1])
ansi = re.compile(rb"\x1b\[[0-9;]*m")

def strip(data: bytes) -> bytes:
    return ansi.sub(b"", data)

ins = (root / "ins.cut").read_bytes()
del_ = (root / "del.cut").read_bytes()
snp = (root / "snp.cut").read_bytes()
fmt2 = (root / "fmt2.cut").read_bytes()

assert b"\x1b[45m" in ins, "missing magenta insertion highlight after cut"
assert b"\x1b[44m" in del_, "missing blue deletion highlight after cut"
assert b"\x1b[41m" in snp, "missing red SNP highlight after cut"
assert strip(ins) == (root / "ins.plain").read_bytes(), "stripped insertion output differs"
assert strip(del_) == (root / "del.plain").read_bytes(), "stripped deletion output differs"
assert strip(snp) == (root / "snp.plain").read_bytes(), "stripped SNP output differs"

fmt2_lines = fmt2.splitlines()
assert b"\x1b[32m" in fmt2_lines[1], "format 2 ref row lost green after cut -f3"
assert b"\x1b[45m" in fmt2, "format 2 query row lost insertion highlight"
assert b"\x1b[44m" in fmt2, "format 2 query row lost deletion highlight"
plain_fmt2 = (root / "fmt2.plain").read_bytes().splitlines()
assert strip(b"\n".join(fmt2_lines[1:])) == b"\n".join(plain_fmt2[1:]), "format 2 data rows differ after ANSI stripping"

plain = (root / "plain.out").read_bytes()
assert b"\x1b[" not in plain, "colorize 0 emitted ANSI escapes"
assert (root / "msa.out").read_bytes().count(b"\x1b[") == 0, "MSA output emitted ANSI escapes"

print("ok, colorize pipe/cut tests passed!")
PY
