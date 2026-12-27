import json
import os
import subprocess
import sys
import tempfile
import unittest
from collections import Counter
from pathlib import Path

import numpy as np
import pysam as ps

import hapsv
from hapsv.phasing.cli import parser
from hapsv.phasing.evidence import observations, methyl, fast_methyl
from hapsv.phasing.model import Model


def setup(root):
    ref = root / "ref.fa"
    ref.write_text(
        "".join(
            ">" + c + "\n" + "A" * 100 + "CG" * 6 + "A" * 888 + "\n"
            for c in ("chr1", "chr2", "chrM")
        )
    )
    ps.faidx(str(ref))
    v = root / "het.vcf"
    v.write_text(
        '##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n##contig=<ID=chr2,length=1000>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n'
        + "".join(
            f"{c}\t{p}\t.\tA\tT\t50\tPASS\t.\tGT\t0/1\n"
            for c in ["chr1", "chr2"]
            for p in [31, 631]
        )
    )
    ps.tabix_index(str(v), preset="vcf")
    b = root / "test.bam"
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": c, "LN": 1000} for c in ["chr1", "chr2", "chrM"]],
    }
    with ps.AlignmentFile(b, "wb", header=header) as bam:

        def read(name, pos=0, h=0, p=None, base="A", prob=250, flag=0, length=400):
            r = ps.AlignedSegment(bam.header)
            r.query_name = name
            r.reference_id = tid
            r.reference_start = pos
            r.flag = flag
            r.cigarstring = f"{length}M"
            seq = list("A" * length)
            if not pos:
                seq[30] = base
                seq[100:112] = "CG" * 6
                r.set_tag("MM", "C+mh?,0,0,0,0,0,0;")
                r.set_tag("ML", [prob, 1] * 6)
            if pos or length > 630:
                seq[630 - pos] = base
            r.query_sequence = "".join(seq)
            r.query_qualities = [30] * length
            r.mapping_quality = 60
            if h:
                r.set_tag("HP", h)
            if p:
                r.set_tag("PS", p)
            bam.write(r)

        for tid in (0, 1):
            for i in range(8):
                read(f"a{i}", h=1, p=31, flag=16 if i % 2 else 0)
                read(f"b{i}", h=2, p=31, base="T", prob=2)
            read("meth", base="N")
            read("conflict", h=2, p=31)
            read("noPS", h=2)
            read("addPS", h=1)
            read("secondary", flag=256)
            for i in range(3):
                read("bridge" + str(i), length=800)
            for i in range(8):
                read(f"c{i}", 500, 2, 631)
                read(f"d{i}", 500, 1, 631, base="T")
            read("sup", 500, 2, 631, flag=2048)
            read("new", 500)
        tid = 2
        read("mt", h=2, p=631)
        r = ps.AlignedSegment(bam.header)
        r.query_name = "none"
        r.flag = 4
        r.query_sequence = "AAA"
        bam.write(r)
    ps.index(str(b))


class Tests(unittest.TestCase):
    def setUp(self):
        t = tempfile.TemporaryDirectory()
        self.addCleanup(t.cleanup)
        self.dir = Path(t.name)
        setup(self.dir)

    def command(self, *args, fail=False, reference=None):
        cmd = [sys.executable, "-m", "hapsv", "phasing"]
        env = os.environ.copy()
        env["PYTHONPATH"] = str(Path(hapsv.__file__).resolve().parent.parent)
        env.pop("HAPSV_REFERENCE", None)
        if reference is not None:
            env["HAPSV_REFERENCE"] = reference
        r = subprocess.run(
            cmd + ["test.bam", "het.vcf.gz", "-t", "2", *args],
            cwd=self.dir,
            text=True,
            capture_output=True,
            check=False,
            env=env,
        )
        self.assertEqual(r.returncode != 0, fail, r.stderr)
        return r.stderr

    def test_reference(self):
        self.assertIn("HAPSV_REFERENCE", self.command("--check", fail=True))
        self.assertIn("Preflight complete", self.command("--check", reference="ref.fa"))
        self.assertFalse(list(self.dir.glob("*.hapsv.*")))

    def test_end_to_end(self):
        self.command("-r", "ref.fa", "--check")
        self.command("-r", "ref.fa", "-o", "j.bam", "--legacy-tags", "--keep-work")
        self.command("-r", "ref.fa", "-o", "j.bam", fail=True)
        with (
            ps.AlignmentFile(self.dir / "test.bam") as src,
            ps.AlignmentFile(self.dir / "j.bam") as out,
        ):
            self.assertTrue(out.has_index())
            pg = out.header.to_dict()["PG"][-1]
            self.assertEqual(pg["VN"], hapsv.__version__)
            self.assertTrue(pg["CL"].startswith("hapsv phasing test.bam "))
            info = json.loads((self.dir / "j.bam.stats.json").read_text())
            self.assertEqual(info["version"], hapsv.__version__)

            def key(r):
                return (
                    r.query_name,
                    r.flag,
                    r.reference_id,
                    r.reference_start,
                    r.cigarstring,
                    r.query_sequence,
                )

            self.assertEqual(list(map(key, src)), list(map(key, out)))
            out.reset()
            d = {r.query_name: r for r in out if r.reference_id in (0, 2)}
            self.assertEqual(d["meth"].get_tag("HP"), 1)
            self.assertEqual(d["meth"].get_tag("ZS"), 0)
            self.assertGreater(d["meth"].get_tag("ZM"), 3)
            self.assertEqual(d["meth"].get_tag("XO"), d["meth"].get_tag("ZQ"))
            self.assertEqual(d["meth"].get_tag("ML")[0], 250)
            self.assertEqual(d["addPS"].get_tag("PS"), 31)
            self.assertFalse(d["noPS"].has_tag("PS"))
            self.assertEqual(d["noPS"].get_tag("HP"), 2)
            self.assertFalse(d["conflict"].has_tag("HP"))
            self.assertEqual(d["secondary"].has_tag("HP"), False)
            self.assertEqual(d["mt"].get_tag("HP"), 2)
            for name in ["new", "sup", "c1"]:
                self.assertEqual(d[name].get_tag("ZC"), 31)
                self.assertEqual(d[name].get_tag("PS"), 631)
                self.assertEqual(d[name].get_tag("HP"), 1)
        for f in self.dir.glob("j.bam*"):
            if f.is_file():
                f.unlink()
        self.command(
            "-r", "ref.fa", "-o", "j.bam", "--resume", "--threshold", "8", fail=True
        )
        self.assertIn(
            "Verified checkpoints 2 / 2",
            self.command("-r", "ref.fa", "-o", "j.bam", "--legacy-tags", "--resume"),
        )

    def test_snv_only(self):
        self.command("--mode", "snv-only", "-o", "s.bam", "-c", "chr1", "--no-align")
        with ps.AlignmentFile(self.dir / "s.bam") as out:
            d = {r.query_name: r for r in out.fetch("chr1")}
            self.assertFalse(d["meth"].has_tag("HP"))
            self.assertEqual(d["new"].get_tag("HP"), 2)
            self.assertFalse(next(out.fetch("chr2")).has_tag("ZA"))
        self.assertEqual(
            json.loads((self.dir / "s.bam.stats.json").read_text())["by_chrom"]["chr1"][
                "asm_anchors"
            ],
            0,
        )

    def test_cleanup_leftover(self):
        self.command("--mode", "snv-only", "-o", "retry.bam", "--keep-work")
        marker = self.dir / "retry.bam.work" / ".nfs-test"
        marker.write_text("keep")
        for f in self.dir.glob("retry.bam*"):
            if f.is_file():
                f.unlink()
        stderr = self.command("--mode", "snv-only", "-o", "retry.bam", "--resume")
        self.assertIn("WARNING: output verified", stderr)
        self.assertIn("SUCCESS", stderr)
        self.assertEqual(marker.read_text(), "keep")
        with ps.AlignmentFile(self.dir / "retry.bam") as b:
            self.assertTrue(b.has_index())

    def test_classic(self):
        self.command("-r", "ref.fa", "-o", "old.bam", "--classic")
        self.command("-r", "ref.fa", "-o", "fast.bam")
        with (
            ps.AlignmentFile(self.dir / "old.bam") as x,
            ps.AlignmentFile(self.dir / "fast.bam") as y,
        ):
            self.assertEqual([r.to_string() for r in x], [r.to_string() for r in y])
        for ext in [".edges.tsv", ".blocks.tsv"]:
            self.assertEqual(
                (self.dir / ("old.bam" + ext)).read_bytes(),
                (self.dir / ("fast.bam" + ext)).read_bytes(),
            )

    def test_loo(self):
        m = Model(parser().parse_args(["a", "b"]))
        for h in [1, 2]:
            for _ in range(6):
                m.add(h, 1, 1, 0, [(1, h - 1, 30)], [])
            for _ in range(3):
                m.add(h, 1, 1, 0, [], [(1, h - 1, 3)])
        self.assertFalse(m.score(1, 1, 1, [(1, 0, 30)], [(1, 0, 3)]))
        self.assertEqual(m.score(0, None, 1, [(1, 0, 30)], [(1, 0, 3)])[1][2:], [1, 1])

    def test_strands(self):
        with (
            ps.AlignmentFile(self.dir / "test.bam") as b,
            ps.FastaFile(str(self.dir / "ref.fa")) as f,
        ):
            ref = np.frombuffer(f.fetch("chr1").encode(), dtype=np.uint8)
            for r in list(b.fetch("chr1"))[:4]:
                _, (pos, val) = observations(
                    r, (np.array([], dtype=int), {}), ref, Counter()
                )
                self.assertEqual(pos.tolist(), list(range(100, 112, 2)))
                self.assertEqual(val[0], (r.get_tag("ML")[0] + 0.5) / 256)
            r.set_tag("ML", None)
            self.assertEqual(
                len(
                    observations(r, (np.array([], dtype=int), {}), ref, Counter())[1][0]
                ),
                0,
            )

    def test_no_seeds(self):
        self.command("-c", "chrM", "-r", "ref.fa", "--check", fail=True)
        self.command("--mode", "snv-only", "--min-qual", "100", "--check", fail=True)
        self.command("--mode", "snv-only", "--threshold", "0", fail=True)

    def test_cigar(self):
        r = ps.AlignedSegment()
        r.reference_start = 100
        r.cigarstring = "2S2M1I1M2D3M1S"
        r.query_sequence = "CCCGCACGAC"
        r.query_qualities = [22] * 10
        r.set_tag("MM", "C+m.,1;")
        r.set_tag("ML", [150])
        ref = np.frombuffer(("A" * 100 + "CGAAACGAAA").encode(), dtype=np.uint8)
        pos = np.arange(100, 108)
        bases, (rp, v) = observations(
            r, (pos, {x: ("A", "C") for x in pos}), ref, Counter()
        )
        self.assertEqual([x[0] for x in bases], [100, 102, 105, 107])
        self.assertEqual(list(rp), [100, 105])
        self.assertEqual(list(v), [0, 0])
        r.set_tag("MM", "C+m?,2;")
        _, (rp, v) = observations(r, (pos[:0], {}), ref, Counter())
        self.assertEqual(list(rp), [100])
        self.assertEqual(list(v), [150.5 / 256])

    def test_graph(self):
        m = Model(parser().parse_args(["a", "b"]))
        m.starts = {1: 100, 2: 150, 3: 900, 4: 1000}
        m.edges = {
            (1, 2): [4, 0, 20],
            (2, 3): [4, 0, 18],
            (1, 3): [3, 0, 10],
            (3, 4): [1, 0, 10],
        }
        orient, rows = m.orient()
        self.assertEqual(orient, {1: (1, 0), 2: (1, 1), 3: (1, 0), 4: (4, 0)})
        self.assertEqual(
            [r[-1] for r in rows], ["joined", "joined", "conflict", "weak"]
        )


class Decode(unittest.TestCase):
    def test_paired_decoding(self):
        rng = np.random.default_rng(11)
        for flag in (0, 16):
            for group in (
                "C+m",
                "C+mh",
                "C+hm",
                "C+m?,2,3;C+h",
                "C+h?,2,3;C+m",
                "C+h?,3;C+m",
            ):
                for suffix in ("?", ".", ""):
                    r = ps.AlignedSegment()
                    r.flag = flag
                    r.query_sequence = "CGTAGC" * 300
                    mm = group + suffix + ",0,1,9,18,0,0,3;"
                    if group.endswith("+h"):
                        continue
                    r.set_tag("MM", mm)
                    n = 7 * (2 if group in ("C+mh", "C+hm") else 1) + group.count(",")
                    r.set_tag("ML", rng.integers(0, 256, n).tolist())
                    x = methyl(r, None, Counter())
                    y = fast_methyl(r, None, Counter())
                    self.assertIsNotNone(x)
                    for u, v in zip(x, y):
                        np.testing.assert_array_equal(u, v)

    def test_hg002_mixed_layouts(self):
        rng = np.random.default_rng(102)
        for seq in ("AAACGTCG" * 100, "A" * 400 + "CG" * 100 + "T" * 400):
            for flag in [0, 16]:
                for layout in [(0, 1, 2), (1, 2, 0), (1, 0, 2)]:
                    for suffix in (".", "?", ""):
                        r = ps.AlignedSegment()
                        r.flag = flag
                        r.query_sequence = seq
                        groups = [
                            "A+a.,0,2,0,5,7,0,10,0,2,4",
                            "C+h.,0,1,2,3",
                            "C+m" + suffix + ",1,3,4,2,1",
                        ]
                        r.set_tag("MM", ";".join(groups[i] for i in layout) + ";")
                        r.set_tag("ML", rng.integers(0, 256, 19).tolist())
                        stats = Counter()
                        x = methyl(r, None, Counter())
                        y = fast_methyl(r, None, stats)
                        self.assertEqual(stats["decode_fast_with_a"], 1)
                        self.assertEqual(stats["decode_fallback"], 0)
                        self.assertIsNotNone(x)
                        for u, v in zip(x, y):
                            np.testing.assert_array_equal(u, v)

    def test_long_and_empty_groups(self):
        for flag in (0, 16):
            for n in (0, 70000):
                r = ps.AlignedSegment()
                r.flag = flag
                r.query_sequence = "ACGT" * 84000
                r.set_tag("MM", "A+a." + ",0" * n + ";C+h.,0,1;C+m.,1,0;")
                r.set_tag("ML", [4] * n + [20, 40, 171, 200])
                stats = Counter()
                x = methyl(r, None, Counter())
                y = fast_methyl(r, None, stats)
                self.assertEqual(stats["decode_fast"], 1)
                for u, v in zip(x, y):
                    np.testing.assert_array_equal(u, v)

    def test_fallback(self):
        r = ps.AlignedSegment()
        r.query_sequence = "ACGT" * 100
        r.set_tag("MM", "A+a.,0;C+m.,1;G+o?,0;")
        r.set_tag("ML", [15, 100, 20])
        stats = Counter()
        y = fast_methyl(r, None, stats)
        self.assertEqual(stats["decode_fallback"], 1)
        x = methyl(r, None, Counter())
        for u, v in zip(x, y):
            np.testing.assert_array_equal(u, v)


if __name__ == "__main__":
    unittest.main()
