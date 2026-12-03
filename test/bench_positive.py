#!/usr/bin/env python3
import argparse
import csv
import os
import statistics
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_MANIFEST = ROOT / "test/positive/manifest.tsv"
DEFAULT_BIN = ROOT / "bin/bam2msa"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", default=str(DEFAULT_MANIFEST))
    parser.add_argument("--binary", default=os.environ.get("BAM2MSA", str(DEFAULT_BIN)))
    parser.add_argument("--reps", type=int, default=3)
    parser.add_argument("--output")
    parser.add_argument("--quiet", action="store_true")
    args = parser.parse_args()

    binary = Path(args.binary)
    if not binary.is_file():
        raise SystemExit(f"binary not found: {binary}")

    rows = list(csv.DictReader(open(args.manifest), delimiter="\t"))
    results = []
    for index, row in enumerate(rows, 1):
        command = [
            str(binary), row["ref"], row["bam"], row["region"],
            "--primary-only", row["primary_only"],
            "--span-whole-region-read-only", row["span_whole"],
            "--gap-char", row["gap_char"],
            "--boundary-char", row["boundary_char"],
            "--softclip-char", row["softclip_char"],
        ]
        subprocess.run(command, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, check=True)
        times = []
        for _ in range(args.reps):
            started = time.perf_counter()
            subprocess.run(command, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, check=True)
            times.append(time.perf_counter() - started)
        median = statistics.median(times)
        results.append((row["id"], row["source"], median, min(times), max(times)))
        if not args.quiet:
            print(f"[{index}/{len(rows)}] {row['id']} {median * 1000:.2f} ms", file=sys.stderr)

    if args.output:
        output = Path(args.output)
        output.parent.mkdir(parents=True, exist_ok=True)
        with output.open("w") as handle:
            handle.write("id\tsource\tmedian_s\tmin_s\tmax_s\n")
            for case_id, source, median, minimum, maximum in results:
                handle.write(f"{case_id}\t{source}\t{median:.9f}\t{minimum:.9f}\t{maximum:.9f}\n")

    groups = defaultdict(list)
    for _, source, median, _, _ in results:
        groups[source].append(median)

    print(f"\nAll positive cases: {len(results)}; reps={args.reps}; times include process startup")
    print(f"{'source':<14} {'cases':>5} {'total_s':>10} {'mean_ms':>10} {'median_ms':>11} {'max_ms':>10}")
    for source in sorted(groups):
        values = groups[source]
        print(f"{source:<14} {len(values):>5} {sum(values):>10.3f} {statistics.mean(values) * 1000:>10.2f} {statistics.median(values) * 1000:>11.2f} {max(values) * 1000:>10.2f}")
    values = [median for _, _, median, _, _ in results]
    print(f"{'ALL':<14} {len(values):>5} {sum(values):>10.3f} {statistics.mean(values) * 1000:>10.2f} {statistics.median(values) * 1000:>11.2f} {max(values) * 1000:>10.2f}")
    print("\nSlowest 10:")
    for case_id, source, median, _, _ in sorted(results, key=lambda item: item[2], reverse=True)[:10]:
        print(f"  {case_id:<45} {source:<12} {median * 1000:8.2f} ms")
    if args.output:
        print(f"\nWrote {args.output}")


if __name__ == "__main__":
    main()
