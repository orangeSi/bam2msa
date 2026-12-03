#!/usr/bin/env python3
"""Fair core benchmark: both tools consume the same SAM through stdin."""
import argparse
import os
import random
import statistics
import subprocess
import tempfile
import time
from pathlib import Path

PATTERNS = ["150M", "5S145M", "145M5S", "10M2I138M", "20M3D127M"]


def make_sam(ref, n, path, seed):
    rng = random.Random(seed)
    with open(path, "w") as out:
        out.write("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:10000\n")
        for i in range(n):
            pos = rng.randint(1, 1851)
            pattern = PATTERNS[i % len(PATTERNS)]
            if pattern == "150M":
                cigar, seq = "150M", ref[pos - 1:pos + 149]
            elif pattern == "5S145M":
                cigar, seq = pattern, "".join(rng.choice("ACGT") for _ in range(5)) + ref[pos - 1:pos + 144]
            elif pattern == "145M5S":
                cigar, seq = pattern, ref[pos - 1:pos + 144] + "".join(rng.choice("ACGT") for _ in range(5))
            elif pattern == "10M2I138M":
                cigar, seq = pattern, ref[pos - 1:pos + 9] + "GG" + ref[pos + 9:pos + 147]
            else:
                cigar, seq = pattern, ref[pos - 1:pos + 19] + ref[pos + 22:pos + 149]
            out.write(f"r{i}\t0\tchr1\t{pos}\t60\t{cigar}\t*\t0\t0\t{seq}\t*\n")


def timed(cmd, stdin_path, reps):
    times = []
    with open(stdin_path, "rb") as f:
        for _ in range(reps):
            t = time.perf_counter()
            subprocess.run(cmd, stdin=f, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, check=True)
            times.append(time.perf_counter() - t)
            f.seek(0)
    return min(times), statistics.median(times)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reads", default="1000,5000,10000,20000")
    ap.add_argument("--reps", type=int, default=3)
    ap.add_argument("--region", default="chr1:1-2000")
    args = ap.parse_args()
    sizes = [int(x) for x in args.reads.split(",") if x]

    bin_path = Path(os.environ.get("BAM2MSA", "bin/bam2msa")).resolve()
    gofasta = os.environ.get("GOFASTA", "gofasta")
    if not bin_path.is_file():
        raise SystemExit(f"bam2msa binary not found: {bin_path}")
    if not shutil_which(gofasta):
        raise SystemExit(f"gofasta not found: {gofasta}")

    region_name, span = args.region.split(":")
    region_start, region_end = (int(x) for x in span.split("-"))
    rng = random.Random(20261203)
    ref = "".join(rng.choice("ACGT") for _ in range(10000))
    print(f"bam2msa: {bin_path}")
    print(f"gofasta: {gofasta}")
    print(f"region: {args.region}; repetitions: {args.reps}; times are minimums")
    print(f"{'reads':>7} {'gofasta_s':>12} {'bam2msa_s':>12} {'bam2msa_speedup':>18}")
    with tempfile.TemporaryDirectory(prefix="bam2msa-core-bench-") as td:
        td = Path(td)
        ref_fa = td / "ref.fa"
        ref_fa.write_text(">chr1\n" + ref + "\n")
        for n in sizes:
            sam = td / f"reads{n}.sam"
            make_sam(ref, n, sam, seed=1000 + n)
            gcmd = [gofasta, "sam", "toPairAlign", "-r", str(ref_fa),
                    "--start", str(region_start), "--end", str(region_end), "-o", "stdout"]
            bcmd = [str(bin_path), str(ref_fa), "STDIN", args.region,
                    "--primary-only", "1", "--span-whole-region-read-only", "0",
                    "--gap-char", "-", "--boundary-char", "-", "--softclip-char", "-"]
            # Warm up file cache and both processes.
            with open(sam, "rb") as f:
                subprocess.run(gcmd, stdin=f, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, check=True)
                f.seek(0)
                subprocess.run(bcmd, stdin=f, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, check=True)
            gmin, _ = timed(gcmd, sam, args.reps)
            bmin, _ = timed(bcmd, sam, args.reps)
            print(f"{n:7d} {gmin:12.4f} {bmin:12.4f} {gmin / bmin:17.2f}x")


def shutil_which(command):
    if os.path.sep in command:
        return os.access(command, os.X_OK)
    for p in os.environ.get("PATH", "").split(os.pathsep):
        candidate = os.path.join(p, command)
        if os.access(candidate, os.X_OK):
            return candidate
    return None


if __name__ == "__main__":
    main()
