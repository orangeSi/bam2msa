#!/usr/bin/env python3
"""Convert gofasta toPairAlign FASTA (ref/query pairs) to expected TSV + MSA FASTA."""
import sys
from pathlib import Path

def read_fasta(path):
    records = []
    name = None
    seq = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(seq)))
                name = line[1:]
                seq = []
            else:
                seq.append(line.strip())
    if name is not None:
        records.append((name, "".join(seq)))
    return records

def norm(s):
    return s.replace("N", "-")

def main():
    if len(sys.argv) != 3:
        raise SystemExit("usage: parse_gofasta.py input.fa output_prefix")
    inp, prefix = sys.argv[1], sys.argv[2]
    records = read_fasta(inp)
    rows = []
    pairs = []
    i = 0
    while i + 1 < len(records):
        ref_name, ref_seq = records[i]
        query_name, query_seq = records[i + 1]
        if ref_name == "ref" or ref_name not in ("ref", "other"):
            pass
        rows.append((query_name, norm(query_seq), norm(ref_seq)))
        pairs.append(("ref", norm(ref_seq)))
        pairs.append((query_name, norm(query_seq)))
        i += 2
    if i != len(records):
        raise SystemExit(f"odd number of FASTA records in {inp}")
    with open(prefix + ".tsv", "w") as out:
        out.write("query_id\tAligned_Sequence\tReference_Sequence\n")
        for row in rows:
            out.write("\t".join(row) + "\n")
    with open(prefix + ".fa", "w") as out:
        for name, seq in pairs:
            out.write(">" + name + "\n" + seq + "\n")

if __name__ == "__main__":
    main()
