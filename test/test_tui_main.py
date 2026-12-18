#!/usr/bin/env python3
import fcntl
import os
import pty
import re
import select
import struct
import subprocess
import termios
import time
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
BIN = Path(os.environ.get("BAM2MSA", ROOT / "bin/bam2msa"))
REF = ROOT / "test/positive/synthetic/ref.fa"
COMBO = ROOT / "test/positive/synthetic/cases/combo/sample.bam"
MISMATCH = ROOT / "test/positive/synthetic/cases/grid_full_mismatch_X/sample.bam"
GFF = ROOT / "test/annotation/fixtures/test.gff3"


@unittest.skipIf(os.name != "posix", "PTY tests require POSIX")
class TuiMainPtyTest(unittest.TestCase):
    def run_pty(self, args, send=b"q", timeout=15, size=(24, 80)):
        master, slave = pty.openpty()
        fcntl.ioctl(slave, termios.TIOCSWINSZ, struct.pack("HHHH", size[0], size[1], 0, 0))
        proc = subprocess.Popen(
            [str(BIN), *args],
            stdin=slave,
            stdout=slave,
            stderr=slave,
            cwd=ROOT,
            close_fds=True,
        )
        os.close(slave)
        output = b""
        try:
            time.sleep(0.4)
            os.write(master, send)
            deadline = time.time() + timeout
            while time.time() < deadline:
                ready, _, _ = select.select([master], [], [], 0.2)
                if ready:
                    try:
                        chunk = os.read(master, 8192)
                    except OSError:
                        break
                    if not chunk:
                        break
                    output += chunk
                if proc.poll() is not None:
                    break
            try:
                proc.wait(timeout=5)
            except subprocess.TimeoutExpired:
                proc.kill()
                proc.wait()
            return proc.returncode, output
        finally:
            os.close(master)

    def test_tui_direct_bam(self):
        rc, output = self.run_pty(["--tui", str(REF), str(COMBO), "chr1:1-200", "--no-color"])
        self.assertEqual(rc, 0, output[-500:])
        visible = re.sub(rb"\x1b\[[0-9;?]*[A-Za-z]", b"", output)
        self.assertIn(b"bam2msa TUI", visible)
        for token in (b"Legend:", b"m:MAPQ", b"v:variants", b"s:strand", b"r:reset"):
            self.assertIn(token, visible)

    def test_tui_help_overlay_includes_colors_and_filters(self):
        rc, output = self.run_pty(
            ["--tui", str(REF), str(COMBO), "chr1:1-200", "--no-color"],
            send=b"?xq",
        )
        self.assertEqual(rc, 0, output[-500:])
        visible = re.sub(rb"\x1b\[[0-9;?]*[A-Za-z]", b"", output)
        self.assertIn(b"Colors", visible)
        self.assertIn(b"Filters:", visible)
        self.assertIn(b"Enter", visible)
        self.assertIn(b"Esc", visible)

    def test_tui_filter_prompt_is_visible(self):
        rc, output = self.run_pty(
            ["--tui", str(REF), str(COMBO), "chr1:1-200"],
            send=b"/\rq",
        )
        self.assertEqual(rc, 0, output[-500:])
        visible = re.sub(rb"\x1b\[[0-9;?]*[A-Za-z]", b"", output)
        self.assertIn(b"Search read ID (Enter apply, Esc cancel)", visible)

    def test_tui_highlight_legend_and_color_toggle(self):
        rc, output = self.run_pty(
            ["--tui", str(REF), str(COMBO), "chr1:1-200", "--highlight-ref", "chr1:1-5"],
            send=b"q",
        )
        self.assertEqual(rc, 0, output[-500:])
        visible = re.sub(rb"\x1b\[[0-9;?]*[A-Za-z]", b"", output)
        self.assertIn(b"Ybg=ref-highlight", visible)
        self.assertIn(b"38;5;0", output)
        self.assertIn(b"43m", output)

        rc, output = self.run_pty(
            ["--tui", str(REF), str(COMBO), "chr1:1-200", "--highlight-ref", "chr1:1-5"],
            send=b"cq",
        )
        self.assertEqual(rc, 0, output[-500:])
        visible = re.sub(rb"\x1b\[[0-9;?]*[A-Za-z]", b"", output)
        self.assertIn(b"colors off", visible)

    def test_tui_msa_and_annotation_without_output_file(self):
        rc, output = self.run_pty(
            ["--tui", "--msa", str(REF), str(MISMATCH), "chr1:1-200",
             "--annotation", str(GFF)]
        )
        self.assertEqual(rc, 0, output[-500:])
        visible = re.sub(rb"\x1b\[[0-9;?]*[A-Za-z]", b"", output)
        self.assertIn(b"bam2msa TUI", visible)

    def test_tui_redirected_stdout_fails(self):
        proc = subprocess.run(
            [str(BIN), "--tui", str(REF), str(COMBO), "chr1:1-200"],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("TUI requires interactive stdout", proc.stderr)


if __name__ == "__main__":
    unittest.main()
