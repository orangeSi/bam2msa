#!/usr/bin/env python3
import csv
import os
import re
import shutil
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path

from gofasta_cache import GofastaCacheError, run_gofasta_cached

ROOT = Path(__file__).resolve().parent.parent
BIN = Path(os.environ.get("BAM2MSA", ROOT / "bin/bam2msa"))
GOFASTA = os.environ.get("GOFASTA") or None

if shutil.which("samtools") is None:
    print("SKIP: samtools not found")
    raise SystemExit(0)

REF = "ATG" + "GCT" + "GAA" + "TTT" + "CAG" + "GAT" + "AAG" + "TGG" + "CGT" + "TAA" + "GCATGCATGCATGCATGCATGCATGCATGC"
REF_LEN = len(REF)
GENE = "GeneOne"

EXPECTED_SNP = {
    "snp_missense": ["A2V"],
    "snp_multi": ["A2V", "D6A"],
    "snp_same_codon": ["A2I"],
    "snp_nonsense": ["F4*"],
    "snp_start_lost": ["M1L"],
    "snp_stop_lost": ["*10Q"],
}
BOUNDARY_INDEL_EXCEPTIONS = {
    "boundary_del_start": ["1del"],
    "boundary_del_end": ["10del"],
    "boundary_ins_start": ["0_1insK"],
    "boundary_ins_end": ["10_11insK"],
}
NONCODING_READ = "noncoding"


def mutate(sequence, changes):
    bases = list(sequence)
    for position, base in changes.items():
        bases[position - 1] = base
    return "".join(bases)


def build_reads():
    reads = {
        "snp_missense": (mutate(REF, {5: "T"}), f"{REF_LEN}M"),
        "snp_multi": (mutate(REF, {5: "T", 17: "C"}), f"{REF_LEN}M"),
        "snp_same_codon": (mutate(REF, {4: "A", 5: "T"}), f"{REF_LEN}M"),
        "snp_nonsense": (mutate(REF, {11: "A", 12: "A"}), f"{REF_LEN}M"),
        "snp_start_lost": (mutate(REF, {1: "C"}), f"{REF_LEN}M"),
        "snp_stop_lost": (mutate(REF, {28: "C"}), f"{REF_LEN}M"),
        NONCODING_READ: (mutate(REF, {35: "A"}), f"{REF_LEN}M"),
        "boundary_del_start": (REF[3:], f"3D{REF_LEN - 3}M"),
        "boundary_del_end": (REF[:27] + REF[30:], f"27M3D{REF_LEN - 30}M"),
        "boundary_ins_start": ("AAA" + REF, f"3I{REF_LEN}M"),
        "boundary_ins_end": (REF[:30] + "AAA" + REF[30:], f"30M3I{REF_LEN - 30}M"),
    }
    return reads


def annotation_gff():
    return (
        "##gff-version 3\n"
        f"chr1\ttest\tgene\t1\t30\t.\t+\t.\tID=gene1;Name={GENE}\n"
        f"chr1\ttest\tmRNA\t1\t30\t.\t+\t.\tID=tx1;Parent=gene1\n"
        f"chr1\ttest\tCDS\t1\t30\t.\t+\t0\tID=cds1;Parent=tx1;Name={GENE}\n"
    )


def annotation_gb():
    return (
        f"LOCUS       chr1                      {REF_LEN} bp    DNA     linear   UNK\n"
        "FEATURES             Location/Qualifiers\n"
        "     gene            1..30\n"
        f"                     /gene=\"{GENE}\"\n"
        "                     /locus_tag=\"gene1\"\n"
        "     CDS             1..30\n"
        f"                     /gene=\"{GENE}\"\n"
        "                     /locus_tag=\"gene1\"\n"
        "                     /transcript_id=\"tx1\"\n"
        "                     /protein_id=\"cds1\"\n"
        "                     /codon_start=1\n"
        "                     /transl_table=1\n"
        "ORIGIN\n"
        f"        1 {REF.lower()}\n"
        "//\n"
    )


def write_sam(path, reads):
    lines = [
        "@HD\tVN:1.6\tSO:coordinate",
        f"@SQ\tSN:chr1\tLN:{REF_LEN}",
    ]
    for name, (sequence, cigar) in reads.items():
        lines.append(
            f"{name}\t0\tchr1\t1\t60\t{cigar}\t*\t0\t0\t{sequence}\t{'I' * len(sequence)}"
        )
    path.write_text("\n".join(lines) + "\n")


def parse_gofasta_aa(output):
    aa = defaultdict(list)
    raw = {}
    lines = output.splitlines()
    if not lines or not lines[0].startswith("query,"):
        raise RuntimeError(f"unexpected gofasta output: {output[:200]!r}")
    for line in lines[1:]:
        if not line.strip():
            continue
        query, mutations = line.split(",", 1)
        raw[query] = mutations
        for mutation in mutations.split("|"):
            if not mutation.startswith("aa:"):
                continue
            match = re.fullmatch(r"aa:([^:]+):(.+)", mutation)
            if not match:
                raise RuntimeError(f"unrecognized gofasta aa entry: {mutation}")
            aa[(query, match.group(1))].append(match.group(2))
    return aa, raw


def parse_annotation_tsv(path):
    rows = list(csv.DictReader(path.open(), delimiter="\t"))
    cds_rows = [row for row in rows if row["record_type"] == "read_cds"]
    aa = {}
    for row in cds_rows:
        changes = [change for change in row["aa_change"].split(";") if change]
        if changes:
            aa[(row["read_id"], row["gene_name"])] = changes
    return aa, cds_rows


def read_cds_signature(rows):
    return sorted(
        (
            row["read_id"],
            row["gene_name"],
            row["transcript_id"],
            row["cds_id"],
            row["aa_change"],
            row["consequence"],
        )
        for row in rows
    )


def main():
    reads = build_reads()
    with tempfile.TemporaryDirectory(prefix="bam2msa-annotation-gofasta-") as tmpdir:
        tmp = Path(tmpdir)
        ref_path = tmp / "ref.fa"
        ref_path.write_text(f">chr1\n{REF}\n")
        gff_path = tmp / "annotation.gff"
        gff_path.write_text(annotation_gff())
        gb_path = tmp / "annotation.gb"
        gb_path.write_text(annotation_gb())
        sam_path = tmp / "sample.sam"
        write_sam(sam_path, reads)

        try:
            gof = run_gofasta_cached(
                "annotation",
                "annotation_gofasta",
                ["sam", "variants", "-s", str(sam_path), "-r", str(ref_path),
                 "-a", str(gff_path)],
                {"ref": ref_path, "gff": gff_path, "sam": sam_path},
                {"subcommand": "sam_variants", "chrom": "chr1", "start": 1, "end": REF_LEN},
                gofasta=GOFASTA,
            )
        except GofastaCacheError as exc:
            raise SystemExit(str(exc))
        gof_aa, gof_raw = parse_gofasta_aa(gof.stdout)

        unsorted_bam = tmp / "sample.unsorted.bam"
        bam_path = tmp / "sample.bam"
        with unsorted_bam.open("wb") as out:
            converted = subprocess.run(
                ["samtools", "view", "-bS", str(sam_path)],
                stdout=out,
                stderr=subprocess.PIPE,
                text=True,
            )
        if converted.returncode != 0:
            raise SystemExit(f"samtools view failed: {converted.stderr[:500]}")
        sorted_run = subprocess.run(
            ["samtools", "sort", "-o", str(bam_path), str(unsorted_bam)],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        if sorted_run.returncode != 0:
            raise SystemExit(f"samtools sort failed: {sorted_run.stderr[:500]}")
        indexed = subprocess.run(
            ["samtools", "index", str(bam_path)],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        if indexed.returncode != 0:
            raise SystemExit(f"samtools index failed: {indexed.stderr[:500]}")

        outputs = {}
        for label, annotation_path in (("gff3", gff_path), ("genbank", gb_path)):
            annotation_out = tmp / f"annotation.{label}.tsv"
            bam = subprocess.run(
                [
                    str(BIN),
                    str(ref_path),
                    str(bam_path),
                    f"chr1:1-{REF_LEN}",
                    "--annotation",
                    str(annotation_path),
                    "--annotation-out",
                    str(annotation_out),
                ],
                stdout=subprocess.DEVNULL,
                stderr=subprocess.PIPE,
                text=True,
            )
            if bam.returncode != 0:
                raise SystemExit(
                    f"bam2msa failed with {label} annotation: {bam.stderr[:500]}"
                )
            outputs[label] = parse_annotation_tsv(annotation_out)

        bam_aa, gff_rows = outputs["gff3"]
        _, gb_rows = outputs["genbank"]
        mismatches = []
        if read_cds_signature(gff_rows) != read_cds_signature(gb_rows):
            mismatches.append(("annotation format", "GFF3/GenBank read_cds mismatch", gff_rows, gb_rows))

        all_reads = set(reads) | {query for query, _ in gof_aa} | {read for read, _ in bam_aa}
        all_reads |= {row["read_id"] for row in gff_rows}
        boundary_exceptions = 0
        compared = 0
        for read_id in sorted(all_reads):
            genes = {GENE}
            genes |= {gene for query, gene in gof_aa if query == read_id}
            genes |= {gene for query, gene in bam_aa if query == read_id}
            for gene in sorted(genes):
                gof_changes = sorted(gof_aa.get((read_id, gene), []))
                bam_changes = sorted(bam_aa.get((read_id, gene), []))
                if read_id in EXPECTED_SNP and gene == GENE:
                    expected = sorted(EXPECTED_SNP[read_id])
                    if gof_changes != expected or bam_changes != expected:
                        mismatches.append(
                            (read_id, "unexpected SNP aa difference", gof_changes, bam_changes, expected)
                        )
                    compared += 1
                    continue
                if read_id in BOUNDARY_INDEL_EXCEPTIONS and gene == GENE:
                    expected = sorted(BOUNDARY_INDEL_EXCEPTIONS[read_id])
                    if bam_changes != expected:
                        mismatches.append(
                            (read_id, "unexpected boundary-indel bam2msa aa", gof_changes, bam_changes, expected)
                        )
                    elif gof_changes == []:
                        boundary_exceptions += 1
                    elif gof_changes != expected:
                        mismatches.append(
                            (read_id, "unexpected boundary-indel gofasta aa", gof_changes, bam_changes, expected)
                        )
                    compared += 1
                    continue
                if gof_changes != bam_changes:
                    mismatches.append(
                        (read_id, "unexpected aa difference", gof_changes, bam_changes, gof_raw.get(read_id))
                    )
                compared += 1

        for read_id in EXPECTED_SNP:
            if sorted(bam_aa.get((read_id, GENE), [])) != sorted(EXPECTED_SNP[read_id]):
                mismatches.append(
                    (read_id, "missing expected bam2msa SNP summary", bam_aa.get((read_id, GENE), []))
                )
        for read_id in BOUNDARY_INDEL_EXCEPTIONS:
            if sorted(bam_aa.get((read_id, GENE), [])) != sorted(BOUNDARY_INDEL_EXCEPTIONS[read_id]):
                mismatches.append(
                    (read_id, "missing expected boundary bam2msa summary", bam_aa.get((read_id, GENE), []))
                )
        if bam_aa.get((NONCODING_READ, GENE)):
            mismatches.append((NONCODING_READ, "unexpected coding summary for noncoding read", bam_aa[(NONCODING_READ, GENE)]))

    print(
        f"gofasta/bam2msa aa comparisons: {compared} records; "
        f"boundary-indel exceptions: {boundary_exceptions}; "
        f"cache: {'hit' if gof.cache_hit else 'miss'}"
    )
    if mismatches:
        for mismatch in mismatches[:30]:
            print("MISMATCH:", mismatch)
        raise SystemExit(f"FAIL: {len(mismatches)} annotation/gofasta mismatches")
    print("ok, gofasta annotation cross-check passed!")


if __name__ == "__main__":
    main()
