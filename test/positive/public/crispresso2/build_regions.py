#!/usr/bin/env python3
"""Generate expected pairalign MSAs for the CRISPResso2 smallGenome BAM."""
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parents[2]))
from gofasta_cache import GofastaCacheError, run_gofasta_cached

ROOT = Path(__file__).resolve().parent
GOFASTA = os.environ.get("GOFASTA") or None
BAM = ROOT / "bam/Both.Cas9.fastq.smallGenome.bam"
REF = ROOT / "ref/smallGenome.fa"


def fasta_records(path):
    name = None
    seq = []
    out = {}
    for line in open(path):
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                out[name] = "".join(seq)
            name = line[1:].split()[0]
            seq = []
        else:
            seq.append(line)
    if name is not None:
        out[name] = "".join(seq)
    return out


def cigar_span(cigar):
    return sum(int(n) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar) if op in "MDN=X")


def overlap_ids(sam_path, ref, start, end):
    ids = set()
    for line in open(sam_path):
        if line.startswith("@"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 11 or f[2] != ref:
            continue
        flag = int(f[1])
        pos = int(f[3])
        span = cigar_span(f[5])
        if not (flag & (4 | 256 | 2048)) and pos <= end and pos + span - 1 >= start:
            ids.add(f[0])
    return ids


def filter_expected(prefix, keep):
    tsv = Path(str(prefix) + ".tsv")
    fa = Path(str(prefix) + ".fa")
    rows = []
    for line in tsv.read_text().splitlines()[1:]:
        if not line:
            continue
        q, qs, rs = line.split("\t")
        if q in keep:
            rows.append((q, qs, rs))
    with open(tsv, "w") as out:
        out.write("query_id\tAligned_Sequence\tReference_Sequence\n")
        for q, qs, rs in rows:
            out.write(f"{q}\t{qs}\t{rs}\n")
    with open(fa, "w") as out:
        for q, qs, rs in rows:
            out.write(">ref\n" + rs + "\n>" + q + "\n" + qs + "\n")


def main():
    refs = fasta_records(REF)
    with tempfile.TemporaryDirectory(prefix="crispresso2-ref-") as td:
        td = Path(td)
        sam = td / "sample.sam"
        with open(sam, "w") as out:
            subprocess.run(["samtools", "view", "-h", str(BAM)], stdout=out, check=True)
        ref_files = {}
        for name, seq in refs.items():
            p = td / f"{name}.fa"
            p.write_text(f">{name}\n{seq}\n")
            ref_files[name] = p
        for line in (ROOT / "regions.tsv").read_text().splitlines()[1:]:
            if not line.strip():
                continue
            ref, start, end, small, note = line.split("\t")
            start_i, end_i = int(start), int(end)
            name = f"crispresso2_{ref}_{start}_{end}"
            raw = ROOT / "expected" / f"{name}.fa"
            try:
                result = run_gofasta_cached(
                    "positive/crispresso2",
                    name,
                    ["sam", "toPairAlign", "-s", str(sam), "-r", str(ref_files[ref]),
                     "--start", start, "--end", end, "-o", "stdout"],
                    {"bam": BAM, "ref": ref_files[ref], "sam": sam},
                    {"subcommand": "sam_toPairAlign", "ref": ref, "start": start, "end": end},
                    gofasta=GOFASTA,
                )
            except GofastaCacheError as exc:
                raise SystemExit(str(exc))
            raw.write_text(result.stdout)
            prefix = ROOT / "expected" / name
            subprocess.run([sys.executable, str(ROOT.parent / "gofasta/parse_gofasta.py"), str(raw), str(prefix)], check=True)
            filter_expected(prefix, overlap_ids(sam, ref, start_i, end_i))
            print("built", name)


if __name__ == "__main__":
    main()
