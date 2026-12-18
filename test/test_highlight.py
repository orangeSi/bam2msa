#!/usr/bin/env python3
import os
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
BIN = Path(os.environ.get("BAM2MSA", ROOT / "bin/bam2msa"))
REF = ROOT / "test/positive/synthetic/ref.fa"
BAM = ROOT / "test/positive/synthetic/cases/combo/sample.bam"
REGION = "chr1:1-200"


def ref_sequence():
    name = None
    parts = []
    for line in REF.read_text().splitlines():
        if line.startswith(">"):
            if name is not None:
                return parts[0] if len(parts) == 1 else "".join(parts)
            name = line[1:].split()[0]
            parts = []
        elif name == "chr1" and line.strip():
            parts.append(line.strip())
    return "".join(parts)


class HighlightCliTest(unittest.TestCase):
    def run_bam(self, *args, expect=0):
        proc = subprocess.run(
            [str(BIN), *[str(a) for a in args]],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        self.assertEqual(proc.returncode, expect, proc.stderr)
        return proc

    def format1_row(self, *extra, region=REGION):
        proc = self.run_bam(REF, BAM, region, *extra)
        lines = [line for line in proc.stdout.splitlines() if line.split("\t")[0] != "#query_msa"]
        self.assertTrue(lines)
        return lines[0].split("\t")

    def test_highlight_ref_coordinate_does_not_color_query(self):
        fields = self.format1_row("--highlight-ref", "chr1:1-5")
        self.assertNotIn("\x1b[", fields[0])
        self.assertIn("\x1b[43m", fields[1])

    def test_highlight_ref_seq_is_case_insensitive_and_region_scoped(self):
        seq = ref_sequence()[10:15].upper()
        fields = self.format1_row("--highlight-ref-seq", seq.lower())
        self.assertNotIn("\x1b[43m", fields[0])
        self.assertIn("\x1b[43m", fields[1])

        fields = self.format1_row("--highlight-ref-seq", "NNNNN", region="chr1:20-40")
        self.assertNotIn("\x1b[", fields[0])
        self.assertNotIn("\x1b[", fields[1])

    def test_highlight_overrides_ref_mismatch_and_deletion_colors(self):
        fields = self.format1_row(
            "--colorize-snp-indel", "1",
            "--highlight-ref", "chr1:1-200",
        )
        self.assertTrue(
            any(marker in fields[0] for marker in ("\x1b[41m", "\x1b[44m", "\x1b[45m"))
        )
        self.assertIn("\x1b[43m", fields[1])
        self.assertNotIn("\x1b[41m", fields[1])
        self.assertNotIn("\x1b[44m", fields[1])

    def test_format2_ref_highlight(self):
        proc = self.run_bam(
            REF, BAM, REGION,
            "--output-format", "2",
            "--highlight-ref", "chr1:1-5",
        )
        lines = proc.stdout.splitlines()
        self.assertIn("Yellow->ref-highlight", lines[0])
        ref_fields = lines[1].split("\t")
        query_fields = [line.split("\t") for line in lines if line.startswith("query")][0]
        self.assertIn("\x1b[43m", ref_fields[2])
        self.assertNotIn("\x1b[43m", query_fields[2])
        self.assertNotIn("\x1b[32m", ref_fields[2])

        proc = self.run_bam(
            REF, BAM, REGION,
            "--output-format", "2",
            "--colorize-snp-indel", "1",
            "--highlight-ref", "chr1:1-5",
        )
        lines = proc.stdout.splitlines()
        ref_fields = lines[1].split("\t")
        self.assertIn("\x1b[43m", ref_fields[2])
        self.assertIn("\x1b[32m", ref_fields[2])
        query_fields = [line.split("\t") for line in lines if line.startswith("query")][0]
        self.assertNotIn("\x1b[43m", query_fields[2])

    def test_msa_ignores_highlight_rendering_but_validates_flags(self):
        proc = self.run_bam(REF, BAM, REGION, "--msa", "--highlight-ref", "chr1:1-5")
        self.assertNotIn("\x1b[", proc.stdout)
        proc = self.run_bam(REF, BAM, REGION, "--msa", "--highlight-ref-seq", "ACGU", expect=1)
        self.assertIn("only A, C, G, T, or N", proc.stderr)

    def test_highlight_validation_and_other_chromosome_ignored(self):
        proc = self.run_bam(REF, BAM, REGION, "--highlight-ref", "chr1:1-9999", expect=1)
        self.assertIn("exceeds chr1 length", proc.stderr)
        proc = self.run_bam(REF, BAM, REGION, "--highlight-ref", "chr2:1-10")
        fields = [line for line in proc.stdout.splitlines() if not line.startswith("#query_msa")][0].split("\t")
        self.assertNotIn("\x1b[", fields[0])
        self.assertNotIn("\x1b[", fields[1])


if __name__ == "__main__":
    unittest.main()
