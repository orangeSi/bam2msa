#!/usr/bin/env python3
"""Validate that the synthetic coverage grid covers full and local angles."""
import csv
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent
coverage = ROOT / "synthetic/coverage.tsv"
manifest = ROOT / "manifest.tsv"

rows = list(csv.DictReader(open(manifest), delimiter="\t"))
by_id = {r["id"]: r for r in rows}
angles = defaultdict(set)
missing = []
for line in coverage.read_text().splitlines()[1:]:
    if not line.strip():
        continue
    category, angle, case_id = line.split("\t")
    angles[category].add(angle)
    row = by_id.get(case_id)
    if row is None:
        missing.append(f"missing manifest row: {case_id}")
        continue
    for key in ("bam", "ref", "expected_tsv", "expected_fa"):
        if not Path(row[key]).exists():
            missing.append(f"missing file for {case_id}: {row[key]}")

required = {"full", "local_inside", "local_span"}
bad = []
for category, got in sorted(angles.items()):
    if not required.issubset(got):
        bad.append(f"{category}: missing {sorted(required - got)}")
if missing or bad:
    for x in missing + bad:
        print("FAIL:", x, file=sys.stderr)
    sys.exit(1)
print(f"ok, coverage grid: {len(angles)} categories x full/local_inside/local_span")
