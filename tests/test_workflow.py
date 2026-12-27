"""Run the public demo through both installed commands, including both phase modes."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import pysam


class WorkflowTest(unittest.TestCase):
    def test_joint_to_call(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp) / "example"
            maker = Path(__file__).resolve().parents[1] / "examples" / "make_demo.py"
            subprocess.run([sys.executable, str(maker), str(base)], check=True)

            def run(*args):
                res = subprocess.run([sys.executable, "-m", "hapsv", *args], cwd=base,
                                     text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                     timeout=90)
                self.assertEqual(res.returncode, 0, res.stdout)

            for mode, expected in [("joint", 2), ("snv-only", 0)]:
                bam = mode + ".bam"
                run("phasing", "seed.bam", "het.vcf.gz", "--mode", mode,
                    "-r", "ref.fa", "-t", "1", "-o", bam)
                counts = json.loads((base / (bam + ".stats.json")).read_text())["counts"]
                self.assertEqual(counts["records"], 24)
                self.assertEqual(counts.get("new", 0), expected)
                self.assertEqual(counts.get("new_meth", 0), expected)
                with pysam.AlignmentFile(str(base / bam)) as f:
                    tags = [r.get_tag("HP") for r in f.fetch() if r.has_tag("HP")]
                    self.assertEqual(len(tags), 22 + expected)
            run("call", "joint.bam", "-r", "ref.fa", "-o", "calls")
            with pysam.VariantFile(str(base / "calls" / "hapsv.vcf.gz")) as f:
                calls = list(f.fetch("chr22"))
                self.assertEqual(list(f.header.samples), ["DEMO"])
                self.assertEqual([r.pos for r in calls], [5200, 5200])
                self.assertEqual(len({r.alts[0] for r in calls}), 2)
                self.assertEqual([r.samples[0]["DV"] for r in calls], [12, 12])
                self.assertEqual([r.samples[0]["GT"] for r in calls], [(1, 0), (0, 1)])
                self.assertTrue(all(r.samples[0].phased for r in calls))
                self.assertEqual([r.samples[0]["PS"] for r in calls], [4101, 4101])
