#!/bin/sh
set -eu
ROOT=$(cd "$(dirname "$0")/.." && pwd)
BIN=${BAM2MSA:-$ROOT/bin/bam2msa}
BAM2MSA="$BIN" python3 "$ROOT/test/test_highlight.py"
