#!/usr/bin/env bash
set -euo pipefail

TAG=${1:?usage: package-release.sh TAG RAW_DIR DIST_DIR}
RAW=${2:?usage: package-release.sh TAG RAW_DIR DIST_DIR}
DIST=${3:?usage: package-release.sh TAG RAW_DIR DIST_DIR}

mkdir -p "$DIST"
rm -rf "$DIST"/.stage-* "$DIST"/bam2msa-* "$DIST"/SHA256SUMS

for platform in linux-x86_64 linux-aarch64 macos-x86_64 macos-arm64; do
  src="$RAW/bam2msa-$platform/bam2msa"
  if [ ! -f "$src" ]; then
    echo "error: missing artifact $src" >&2
    exit 1
  fi

  stage="$DIST/.stage-$platform"
  mkdir -p "$stage"
  cp "$src" "$stage/bam2msa"
  cp README.md "$stage/README.md"
  cp scripts/bam2msa_tui.py "$stage/bam2msa_tui.py"
  chmod +x "$stage/bam2msa" "$stage/bam2msa_tui.py"
  tar -czf "$DIST/bam2msa-$TAG-$platform.tar.gz" -C "$stage" bam2msa bam2msa_tui.py README.md
  rm -rf "$stage"
done

(
  cd "$DIST"
  sha256sum bam2msa-*.tar.gz > SHA256SUMS
)
