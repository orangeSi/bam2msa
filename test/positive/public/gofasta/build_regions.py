#!/usr/bin/env python3
"""Regenerate gofasta positive expected MSAs for every region in regions.tsv."""
import os
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parents[2]))
from gofasta_cache import GofastaCacheError, run_gofasta_cached

GOFASTA = os.environ.get("GOFASTA") or None


def read_cigar_span(cigar):
    span = 0
    for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
        if op in ("M", "D", "N", "=", "X"):
            span += int(n)
    return span


def overlapping_ids(sam_path, start, end):
    ids = set()
    for line in open(sam_path):
        if line.startswith("@"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 11:
            continue
        flag = int(f[1])
        if flag & (4 | 256 | 2048):
            continue
        pos = int(f[3])
        span = read_cigar_span(f[5])
        if pos <= end and pos + span - 1 >= start:
            ids.add(f[0])
    return ids


def filter_expected(prefix, keep):
    tsv = Path(str(prefix) + ".tsv")
    fa = Path(str(prefix) + ".fa")
    rows = []
    for line in tsv.read_text().splitlines()[1:]:
        if not line:
            continue
        qid, q, r = line.split("\t")
        if qid in keep:
            rows.append((qid, q, r))
    with open(tsv, "w") as out:
        out.write("query_id\tAligned_Sequence\tReference_Sequence\n")
        for qid, q, r in rows:
            out.write(f"{qid}\t{q}\t{r}\n")
    with open(fa, "w") as out:
        for qid, q, r in rows:
            out.write(">ref\n" + r + "\n")
            out.write(">" + qid + "\n" + q + "\n")


def main():
    if not (ROOT / "regions.tsv").exists():
        raise SystemExit("regions.tsv not found")
    for line in (ROOT / "regions.tsv").read_text().splitlines()[1:]:
        if not line.strip():
            continue
        dataset, sam, start, end, small, note = line.split("\t")
        name = f"{dataset}_{start}_{end}"
        raw = ROOT / "expected" / f"{name}.fa"
        try:
            result = run_gofasta_cached(
                "positive/gofasta",
                name,
                ["sam", "toPairAlign", "-s", str(ROOT / sam), "-r", str(ROOT / "ref/ref.fasta"),
                 "--start", start, "--end", end, "-o", "stdout"],
                {"sam": ROOT / sam, "ref": ROOT / "ref/ref.fasta"},
                {"subcommand": "sam_toPairAlign", "start": start, "end": end},
                gofasta=GOFASTA,
            )
        except GofastaCacheError as exc:
            raise SystemExit(str(exc))
        raw.write_text(result.stdout)
        prefix = ROOT / "expected" / name
        subprocess.run([sys.executable, str(ROOT / "parse_gofasta.py"), str(raw), str(prefix)], check=True)
        keep = overlapping_ids(ROOT / sam, int(start), int(end))
        filter_expected(prefix, keep)
        print(f"built {name}")


if __name__ == "__main__":
    main()
