#!/usr/bin/env python3
"""Assemble test/positive/manifest.tsv from public and synthetic fixtures."""
from pathlib import Path

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
A = ROOT / "public/gofasta"
B = ROOT / "public/sam_spec"


def rel(p):
    return str(p.relative_to(REPO))


def main():
    rows = []
    for line in (A / "regions.tsv").read_text().splitlines()[1:]:
        if not line.strip():
            continue
        dataset, sam, start, end, small, note = line.split("\t")
        name = f"{dataset}_{start}_{end}"
        rows.append([
            f"gofasta_{name}", "gofasta", "gofasta",
            rel(A / "bam" / f"{dataset}.bam"), rel(A / "ref/ref.fasta"),
            f"ref:{start}-{end}", "1", "0", "-", "-", "-",
            rel(A / "expected" / f"{name}.tsv"), rel(A / "expected" / f"{name}.fa"),
            small, note,
        ])
    for cid, po, tsv, fa in [
        ("sam_spec_primary", "1", "expected_primary.tsv", "expected_primary.fa"),
        ("sam_spec_all", "0", "expected_all.tsv", "expected_all.fa"),
    ]:
        rows.append([
            cid, "sam_spec", "sam_spec", rel(B / "reads.bam"), rel(B / "ref.fa"),
            "ref:1-45", po, "0", "-", "-", "-", rel(B / tsv), rel(B / fa), "1",
            "SAMv1 canonical example",
        ])
    real = ROOT / "public/real_bwa"
    for line in (real / "regions.tsv").read_text().splitlines()[1:]:
        if not line.strip():
            continue
        start, end, small, note = line.split("\t")
        name = f"real_bwa_{start}_{end}"
        rows.append([
            f"gofasta_{name}", "gofasta", "gofasta",
            rel(real / "bam/sample.bam"), rel(real / "ref/ref.fa"),
            f"NC_045512.2_1bp_to_1680bp:{start}-{end}", "1", "0", "-", "-", "-",
            rel(real / "expected" / f"{name}.tsv"),
            rel(real / "expected" / f"{name}.fa"), small, note,
        ])
    c2 = ROOT / "public/crispresso2"
    for line in (c2 / "regions.tsv").read_text().splitlines()[1:]:
        if not line.strip():
            continue
        ref, start, end, small, note = line.split("\t")
        name = f"crispresso2_{ref}_{start}_{end}"
        rows.append([
            name, "crispresso2", "gofasta",
            rel(c2 / "bam/Both.Cas9.fastq.smallGenome.bam"), rel(c2 / "ref/smallGenome.fa"),
            f"{ref}:{start}-{end}", "1", "0", "-", "-", "-",
            rel(c2 / "expected" / f"{name}.tsv"), rel(c2 / "expected" / f"{name}.fa"),
            small, note,
        ])
    for line in (ROOT / "synthetic/manifest.tsv").read_text().splitlines()[1:]:
        if line.strip():
            rows.append(line.split("\t"))
    with open(ROOT / "manifest.tsv", "w") as out:
        out.write("id\tsource\tmode\tbam\tref\tregion\tprimary_only\tspan_whole\tgap_char\tboundary_char\tsoftclip_char\texpected_tsv\texpected_fa\tsmall\tnote\n")
        for r in rows:
            out.write("\t".join(r).rstrip() + "\n")
    print(f"wrote {len(rows)} cases ({sum(1 for r in rows if r[13] == '1')} small)")


if __name__ == "__main__":
    main()
