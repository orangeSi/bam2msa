#!/usr/bin/env python3
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import bam2msa_tui as tui


class TuiParserTest(unittest.TestCase):
    def test_parse_format1_and_filters(self):
        text = "\n".join([
            "#query_msa\tref_msa\tconsensus_msa\tref_cut_region\tquery_id\tr1_or_r2\tread_strand\tFLAG_in_Bam\tPOS_in_Bam\tMAPQ\tCIGAR\tref_align_start\tref_align_end\tsoftclip_left\tsoftclip_right\tread_align_start\tread_align_end\tread_length",
            "A-CGT\tATCGT\t=D===\tchr1:10-14\tr1\tse\t+\t0\t10\t60\t5M\t10\t14\t0\t0\t1\t5\t5",
            "AGCGT\tATCGT\t=X===\tchr1:10-14\tr2\tread1\t-\t16\t10\t20\t5M\t10\t14\t0\t0\t1\t5\t5",
            "ATCGT\tATCGT\t=====\tchr1:10-14\tr3\tse\t+\t0\t10\t60\t5M\t10\t14\t0\t0\t1\t5\t5",
        ])
        data = tui.parse_input(text)
        self.assertEqual(data.format, "format1")
        self.assertEqual(len(data.rows), 3)
        self.assertTrue(data.rows[0].is_variant())
        self.assertFalse(data.rows[2].is_variant())
        self.assertEqual(len(tui.filter_rows(data.rows)), 3)
        self.assertEqual([r.query_id for r in tui.filter_rows(data.rows, query_text="r2")], ["r2"])
        self.assertEqual([r.query_id for r in tui.filter_rows(data.rows, strand="+")], ["r1", "r3"])
        self.assertEqual([r.query_id for r in tui.filter_rows(data.rows, only_variant=True)], ["r1", "r2"])
        self.assertEqual([r.query_id for r in tui.filter_rows(data.rows, min_mapq=50)], ["r1", "r3"])

    def test_parse_format2_and_reconstruct_reference(self):
        text = "\n".join([
            "#seq_type\tid\talignment\tconsensus\tr1_or_r2\tread_strand\tFLAG_in_Bam\tPOS_in_Bam\tMAPQ\tCIGAR\tref_align_start\tref_align_end\tsoftclip_left\tsoftclip_right\tread_align_start\tread_align_end\tread_length",
            "ref\tchr1:10-14\tATCGT\t\t\t\t\t\t\t\t\t\t\t\t\t\t",
            "query\tr1\tA-CGT\t=D===\tse\t+\t0\t10\t60\t5M\t10\t14\t0\t0\t1\t5\t5",
        ])
        data = tui.parse_input(text)
        self.assertEqual(data.format, "format2")
        self.assertEqual(len(data.rows), 1)
        row = data.rows[0]
        self.assertEqual(row.region, "chr1:10-14")
        self.assertEqual(row.ref_msa, "ATCGT")
        self.assertEqual(row.query_id, "r1")

    def test_parse_msa_fasta(self):
        text = ">ref_chr1:1-4\nACGT\n>r1\nA-GT\n>r2\nACGA\n"
        data = tui.parse_input(text)
        self.assertEqual(data.format, "msa")
        self.assertEqual(data.rows[0].region, "chr1:1-4")
        self.assertEqual(data.rows[0].consensus, "=D==")
        self.assertEqual(data.rows[1].consensus, "===X")

    def test_parse_annotation(self):
        text = "\n".join([
            "record_type\tread_id\tpos\tevent\tgene_name\taa_change\tconsequence",
            "read_cds\tr1\t\t\tGeneOne\tP1T\tmissense",
            "variant\tr1\t10\tSNP\tGeneOne\tP1T\tmissense",
        ])
        grouped = tui.parse_annotation(text)
        self.assertEqual(grouped["r1"].summaries, ["GeneOne: P1T (missense)"])
        self.assertEqual(len(grouped["r1"].variants), 1)

    def test_reference_coordinates_skip_insertion_columns(self):
        row = tui.AlignmentRow(
            query_id="r",
            query_msa="ACGGT",
            ref_msa="AC-GT",
            consensus="==I==",
            region="chr1:10-13",
        )
        self.assertEqual(tui.reference_coordinates(row), [10, 11, None, 12, 13])

    def test_strip_ansi_and_ruler(self):
        self.assertEqual(tui.strip_ansi("\x1b[31mAC\x1b[0m"), "AC")
        row = tui.AlignmentRow(
            query_id="r", query_msa="A" * 30, ref_msa="A" * 30,
            consensus="=" * 30, region="chr1:10-39",
        )
        ruler = tui.build_ruler(row, 0, 25)
        self.assertIn("10", ruler)
        self.assertIn("20", ruler)


if __name__ == "__main__":
    unittest.main()
