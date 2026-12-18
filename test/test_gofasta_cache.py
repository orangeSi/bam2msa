#!/usr/bin/env python3
import json
import tempfile
import unittest
from pathlib import Path

from gofasta_cache import GofastaCacheError, run_gofasta_cached


class GofastaCacheTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="bam2msa-gofasta-cache-test-")
        self.root = Path(self.tmp.name)
        self.cache_dir = self.root / "cache"
        self.ref = self.root / "ref.fa"
        self.sam = self.root / "reads.sam"
        self.ref.write_text(">chr1\nACGTACGT\n")
        self.sam.write_text("r1\t0\tchr1\t1\t60\t8M\t*\t0\t0\tACGTACGT\t*\n")
        self.log = self.root / "invocations.log"
        self.gofasta = self.root / "fake-gofasta"
        self.gofasta.write_text(
            "#!/bin/sh\n"
            f"printf '%s\\n' \"$*\" >> {self.log}\n"
            "if [ \"$1\" = \"--version\" ]; then\n"
            "  echo 'gofasta version test'\n"
            "  exit 0\n"
            "fi\n"
            "printf 'run:%s\\n' \"$*\"\n"
        )
        self.gofasta.chmod(0o755)

    def tearDown(self):
        self.tmp.cleanup()

    def run_cached(self, **overrides):
        kwargs = {
            "scope": "unit",
            "cache_id": "case1",
            "args": ["sam", "variants", "-s", str(self.sam), "-r", str(self.ref)],
            "input_files": {"sam": self.sam, "ref": self.ref},
            "key_values": {"subcommand": "sam_variants", "start": 1, "end": 8},
            "cache_dir": self.cache_dir,
            "gofasta": str(self.gofasta),
        }
        kwargs.update(overrides)
        return run_gofasta_cached(**kwargs)

    def invocations(self):
        if not self.log.exists():
            return []
        return self.log.read_text().splitlines()

    def test_miss_then_hit_without_gofasta(self):
        first = self.run_cached()
        self.assertFalse(first.cache_hit)
        self.assertEqual(first.returncode, 0)
        self.assertEqual(first.gofasta_version, "gofasta version test")
        self.assertTrue(first.cache_path.exists())
        self.assertEqual(len(self.invocations()), 2)  # run + --version
        data = json.loads(first.cache_path.read_text())
        self.assertEqual(data["schema"], 1)
        self.assertEqual(set(data["input_hashes"]), {"sam", "ref"})
        self.assertNotIn("/tmp", json.dumps(data["args"]))
        self.assertIn("<sam>", data["args"])
        self.assertIn("<ref>", data["args"])
        self.assertFalse(list(first.cache_path.parent.glob("*.tmp.*")))

        second = self.run_cached(gofasta="/nonexistent/gofasta")
        self.assertTrue(second.cache_hit)
        self.assertEqual(second.stdout, first.stdout)
        self.assertEqual(len(self.invocations()), 2)

    def test_input_change_invalidates_cache(self):
        self.run_cached()
        self.ref.write_text(">chr1\nACGTACGA\n")
        changed = self.run_cached()
        self.assertFalse(changed.cache_hit)
        self.assertEqual(len(self.invocations()), 4)  # two runs, two versions
        self.assertEqual(len(list(self.cache_dir.rglob("*.json"))), 1)

    def test_key_value_change_invalidates_cache(self):
        self.run_cached()
        changed = self.run_cached(key_values={"subcommand": "sam_variants", "start": 1, "end": 7})
        self.assertFalse(changed.cache_hit)
        self.assertEqual(len(self.invocations()), 4)

    def test_refresh_forces_run(self):
        self.run_cached()
        refreshed = self.run_cached(refresh=True)
        self.assertFalse(refreshed.cache_hit)
        self.assertEqual(len(self.invocations()), 4)

    def test_missing_cache_without_gofasta_errors(self):
        with self.assertRaisesRegex(GofastaCacheError, "cache miss"):
            self.run_cached(gofasta="/nonexistent/gofasta")

    def test_corrupt_cache_without_gofasta_errors(self):
        path = self.cache_dir / "unit" / "case1.json"
        path.parent.mkdir(parents=True)
        path.write_text("{not json")
        with self.assertRaisesRegex(GofastaCacheError, "invalid cache entry"):
            self.run_cached(gofasta="/nonexistent/gofasta")

    def test_corrupt_cache_with_gofasta_is_rebuilt(self):
        path = self.cache_dir / "unit" / "case1.json"
        path.parent.mkdir(parents=True)
        path.write_text("{not json")
        rebuilt = self.run_cached()
        self.assertFalse(rebuilt.cache_hit)
        self.assertEqual(json.loads(path.read_text())["schema"], 1)


if __name__ == "__main__":
    unittest.main()
