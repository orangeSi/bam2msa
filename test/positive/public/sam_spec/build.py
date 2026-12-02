#!/usr/bin/env python3
"""Build the canonical SAMv1 example fixture and its expected pairwise MSA.

The expected alignment is constructed here from the CIGAR/edit description,
independently of bam2msa.
"""
import re
import subprocess
from pathlib import Path

OUT = Path(__file__).resolve().parent
REF = "AGCATGTTAGATAAGATAGCTGTGCTAGTAGGCAGTCAGCGCCAT"
# Canonical SAMv1 section 1.1 example, unpadded reference coordinates.
RECORDS = [
    ("r001", 99, "ref", 7, 30, "8M2I4M1D3M", "=", 37, 39, "TTAGATAAAGGATACTG", "*"),
    ("r002", 0, "ref", 9, 30, "3S6M1P1I4M", "*", 0, 0, "AAAAGATAAGGATA", "*"),
    ("r003", 0, "ref", 9, 30, "5S6M", "*", 0, 0, "GCCTAAGCTAA", "*"),
    ("r004", 0, "ref", 16, 30, "6M14N5M", "*", 0, 0, "ATAGCTTCAGC", "*"),
    ("r003", 2064, "ref", 29, 17, "6H5M", "*", 0, 0, "TAGGC", "*"),
    ("r001", 147, "ref", 37, 30, "9M", "=", 7, -39, "CAGCGGCAT", "*"),
]
REGION_START = 1
REGION_END = 45


def parse_cigar(cigar):
    return [(int(n), op) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar)]


def project(pos, cigar, seq, region_start, region_end):
    ops = parse_cigar(cigar)
    # Skip terminal soft clips; hard clips and padding consume neither sequence.
    first = 0
    while first < len(ops) and ops[first][1] == "H":
        first += 1
    leading_soft = first if first < len(ops) and ops[first][1] == "S" else -1
    last = len(ops) - 1
    while last >= 0 and ops[last][1] == "H":
        last -= 1
    trailing_soft = last if last >= 0 and ops[last][1] == "S" else -1

    ref_pos = pos - 1
    query_pos = 0
    full_ref = []
    full_query = []
    for i, (length, op) in enumerate(ops):
        if i == leading_soft:
            query_pos += length
            continue
        if i == trailing_soft:
            continue
        if op in ("M", "=", "X"):
            full_ref.append(REF[ref_pos:ref_pos + length])
            full_query.append(seq[query_pos:query_pos + length])
            ref_pos += length
            query_pos += length
        elif op in ("I", "S"):
            full_ref.append("-" * length)
            full_query.append(seq[query_pos:query_pos + length])
            query_pos += length
        elif op in ("D", "N"):
            full_ref.append(REF[ref_pos:ref_pos + length])
            full_query.append("-" * length)
            ref_pos += length
        elif op in ("H", "P"):
            pass
        else:
            raise ValueError(op)
        if ref_pos > region_end:
            break

    full_ref = "".join(full_ref)
    full_query = "".join(full_query)
    ref_cut = []
    query_cut = []
    if pos > region_start:
        n = pos - region_start
        ref_cut.append(REF[region_start - 1:pos - 1])
        query_cut.append("-" * n)
    ref_index = pos - 1
    for i, ch in enumerate(full_ref):
        if region_start - 1 <= ref_index <= region_end - 1:
            ref_cut.append(ch)
            query_cut.append(full_query[i])
        if ch != "-":
            ref_index += 1
    if ref_pos < region_end:
        n = region_end - ref_pos
        ref_cut.append(REF[ref_pos:region_end])
        query_cut.append("-" * n)
    return "".join(ref_cut), "".join(query_cut)


def write_expected(rows, path_tsv, path_fa):
    with open(path_tsv, "w") as out:
        out.write("query_id\tAligned_Sequence\tReference_Sequence\n")
        for qid, q, r in rows:
            out.write(f"{qid}\t{q}\t{r}\n")
    with open(path_fa, "w") as out:
        for qid, q, r in rows:
            out.write(">ref\n" + r + "\n")
            out.write(">" + qid + "\n" + q + "\n")


def main():
    (OUT / "ref.fa").write_text(">ref\n" + REF + "\n")
    sam = ["@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:ref\tLN:45"]
    for name, flag, rname, pos, mapq, cigar, rnext, pnext, tlen, seq, qual in RECORDS:
        sam.append("\t".join(map(str, [name, flag, rname, pos, mapq, cigar, rnext, pnext, tlen, seq, qual])))
    (OUT / "reads.sam").write_text("\n".join(sam) + "\n")

    subprocess.run(["samtools", "sort", "-o", str(OUT / "reads.bam"), str(OUT / "reads.sam")], check=True)
    subprocess.run(["samtools", "index", str(OUT / "reads.bam")], check=True)

    primary = []
    allrows = []
    for name, flag, rname, pos, mapq, cigar, rnext, pnext, tlen, seq, qual in RECORDS:
        r, q = project(pos, cigar, seq, REGION_START, REGION_END)
        row = (name, q, r)
        allrows.append(row)
        if not (flag & 2048):
            primary.append(row)
    write_expected(primary, OUT / "expected_primary.tsv", OUT / "expected_primary.fa")
    write_expected(allrows, OUT / "expected_all.tsv", OUT / "expected_all.fa")


if __name__ == "__main__":
    main()
