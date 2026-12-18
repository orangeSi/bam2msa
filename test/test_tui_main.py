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
    def run_pty(self, args, send=b"q", timeout=15):
        master, slave = pty.openpty()
        fcntl.ioctl(slave, termios.TIOCSWINSZ, struct.pack("HHHH", 30, 120, 0, 0))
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
