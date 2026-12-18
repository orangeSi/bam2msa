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
MANIFEST = ROOT / "test/positive/synthetic/manifest.tsv"
REF_FASTA = ROOT / "test/positive/synthetic/ref.fa"

if shutil.which("samtools") is None:
    print("SKIP: samtools not found")
    raise SystemExit(0)


def read_fasta(path):
    refs = {}
    name = None
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            refs[name] = ""
        elif line.strip() and name is not None:
            refs[name] += line.strip()
    return refs


def parse_region(region):
    chrom, span = region.split(":")
    start, end = (int(x) for x in span.split("-"))
    return chrom, min(start, end), max(start, end)


def parse_gofasta_mutations(text):
    events = defaultdict(list)
    lines = text.splitlines()
    if not lines or not lines[0].startswith("query,"):
        raise RuntimeError(f"unexpected gofasta output: {text[:200]!r}")
    for line in lines[1:]:
        if not line.strip():
            continue
        query, mutations = line.split(",", 1)
        for mutation in mutations.split("|"):
            if not mutation:
                continue
            if mutation.startswith("nuc:"):
                match = re.fullmatch(r"nuc:([ACGTN])(\d+)([ACGTN])", mutation)
                if not match:
                    raise RuntimeError(f"unrecognized nuc: {mutation}")
                events[query].append(("SNP", int(match.group(2)), match.group(1), match.group(3), 0))
            elif mutation.startswith("ins:"):
                _, position, length = mutation.split(":")
                events[query].append(("INS", int(position), None, None, int(length)))
            elif mutation.startswith("del:"):
                _, position, length = mutation.split(":")
                events[query].append(("DEL", int(position), None, None, int(length)))
            else:
                raise RuntimeError(f"unrecognized gofasta mutation: {mutation}")
    return events


def parse_vcf(path):
    events = defaultdict(list)
    for line in path.read_text().splitlines():
        if not line.startswith("#") and line.strip():
            fields = line.split("\t")
            info = dict(item.split("=", 1) for item in fields[7].split(";") if "=" in item)
            event = info["EVENT"]
            ref, alt = fields[3], fields[4]
            if event == "SNP":
                events[info["READ_ID"]].append(("SNP", int(fields[1]), ref, alt, 0))
            elif event == "INS":
                events[info["READ_ID"]].append(("INS", int(fields[1]), None, None, len(alt) - len(ref)))
            elif event == "DEL":
                pos = int(fields[1])
                first_missing = pos + 1 if pos > 1 else 1
                events[info["READ_ID"]].append(("DEL", first_missing, None, None, len(ref) - len(alt)))
            else:
                raise RuntimeError(f"unrecognized VCF event: {event}")
    return events


def main():
    refs = read_fasta(REF_FASTA)
    rows = list(csv.DictReader(open(MANIFEST), delimiter="\t"))
    mismatches = []
    boundary_exceptions = 0
    compared = 0
    cache_hits = 0
    gofasta_runs = 0
    with tempfile.TemporaryDirectory(prefix="bam2msa-vcf-gofasta-") as tmpdir:
        tmp = Path(tmpdir)
        for row in rows:
            chrom, region_start, region_end = parse_region(row["region"])
            if chrom not in refs:
                continue
            ref_path = tmp / "ref.fa"
            ref_path.write_text(f">{chrom}\n{refs[chrom]}\n")
            gff_path = tmp / "ref.gff"
            gff_path.write_text(
                f"##gff-version 3\n{chrom}\t.\tregion\t1\t{len(refs[chrom])}\t.\t+\t.\tID={chrom}\n"
            )
            sam_path = tmp / "reads.sam"
            with sam_path.open("wb") as out:
                subprocess.run(["samtools", "view", "-h", str(ROOT / row["bam"])], stdout=out, check=True)
            try:
                gof = run_gofasta_cached(
                    "vcf",
                    row["id"],
                    ["sam", "variants", "-s", str(sam_path), "-r", str(ref_path),
                     "-a", str(gff_path), "--start", str(region_start), "--end", str(region_end)],
                    {"bam": ROOT / row["bam"], "ref": ref_path, "gff": gff_path, "sam": sam_path},
                    {"subcommand": "sam_variants", "chrom": chrom, "region": row["region"],
                     "start": region_start, "end": region_end},
                    gofasta=GOFASTA,
                )
            except GofastaCacheError as exc:
                raise SystemExit(str(exc))
            if gof.cache_hit:
                cache_hits += 1
            else:
                gofasta_runs += 1
            gof_events = parse_gofasta_mutations(gof.stdout)
            vcf_path = tmp / "out.vcf"
            bam = subprocess.run(
                [str(BIN), str(ROOT / row["ref"]), str(ROOT / row["bam"]), row["region"],
                 "--primary-only", row["primary_only"],
                 "--span-whole-region-read-only", row["span_whole"],
                 "--gap-char", row["gap_char"],
                 "--boundary-char", row["boundary_char"],
                 "--softclip-char", row["softclip_char"],
                 "--vcf", str(vcf_path)],
                stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True,
            )
            if bam.returncode != 0:
                raise SystemExit(f"bam2msa failed for {row['id']}: {bam.stderr[:500]}")
            vcf_events = parse_vcf(vcf_path)
            for query in set(gof_events) | set(vcf_events):
                expected = gof_events.get(query, [])
                got = vcf_events.get(query, [])
                filtered = []
                for event in got:
                    if event in expected:
                        filtered.append(event)
                        continue
                    if event[0] == "INS" and event[1] == 1:
                        boundary_exceptions += 1
                        continue
                    if event[0] == "DEL" and (event[1] == 1 or event[1] < region_start):
                        boundary_exceptions += 1
                        continue
                    mismatches.append((row["id"], query, "unexpected VCF event", event, expected))
                    filtered.append(event)
                if filtered != expected:
                    mismatches.append((row["id"], query, "gofasta/VCF mismatch", expected, filtered))
                compared += 1
    print(
        f"gofasta/VCF comparisons: {compared} read records; "
        f"boundary-only exceptions: {boundary_exceptions}; "
        f"cache hits: {cache_hits}; gofasta runs: {gofasta_runs}"
    )
    if mismatches:
        for mismatch in mismatches[:30]:
            print("MISMATCH:", mismatch)
        raise SystemExit(f"FAIL: {len(mismatches)} VCF/gofasta mismatches")
    print("ok, gofasta VCF positive control passed!")


if __name__ == "__main__":
    main()
