"""Synthetic caller tests using the public command and temporary fixtures."""
import csv
import gzip
import json
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest

import pysam

from hapsv import __version__
from hapsv.calling import cli, refinement


def build(root, sample=None, reference_only=False):
    rng=random.Random(9271)
    ref=root/'ref.fa'
    bam=root/'joint.bam'
    seqs={ch:''.join(rng.choices('ACGT',k=62000)) for ch in ('chr2','chr22')}
    ref.write_text(''.join('>'+ch+'\n'+s+'\n' for ch,s in seqs.items()))
    pysam.faidx(str(ref))
    hdr={'HD':{'VN':'1.6','SO':'coordinate'},'SQ':[{'SN':ch,'LN':len(s)} for ch,s in seqs.items()]}
    if sample:
        hdr["RG"] = [{"ID": "rg", "SM": sample}]
    with pysam.AlignmentFile(bam,'wb',header=hdr) as f:
        for ci, (ch,seq) in enumerate(seqs.items()):
            for j in range(4):
                # Equal-length distinct alleles, identical alleles, incompatible PS, heterozygous DEL.
                start=4000+j*12000
                for i in range(24):
                    r=pysam.AlignedSegment(f.header)
                    r.query_name=f'mol{ci}_{j}_{i}'
                    r.reference_id=ci
                    p=r.reference_start=start
                    r.mapping_quality=60
                    r.flag=0
                    hp=1 if i<12 else 2
                    insertion='G'*90 if hp==1 or j==1 else 'G'*42+'C'+'G'*47
                    if reference_only:
                        r.cigartuples=[(0,2400)]
                    elif j==3:
                        r.cigartuples=[(0,1200),(2,80),(0,1200)] if hp==1 else [(0,2480)]
                    else:
                        r.cigartuples=[(0,1200),(1,90),(0,1200)]
                    b=''
                    for op,n in r.cigartuples:
                        if op==0:b+=seq[p:p+n]
                        if op==1:b+=insertion
                        if op!=1:p+=n
                    r.query_sequence=b
                    r.query_qualities=[35]*len(b)
                    r.set_tag('HP',hp)
                    r.set_tag('PS',start+hp if j==2 else start)
                    f.write(r)
    pysam.index(str(bam))
    return bam,ref


def invoke(*args,ok=True):
    proc=subprocess.run([sys.executable,'-B','-m','hapsv','call',*map(str,args)],
                        stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    if (proc.returncode==0)!=ok:raise RuntimeError(proc.stdout)
    return proc.stdout


class CallIntegration(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(prefix="SV test ")
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.out = self.root / "calls"

    def test_public_cli(self):
        bam, ref = build(self.root)
        opts = [bam, "-r", ref, "-s", "test", "-o", self.out]
        self.assertIn(__version__, invoke("--version"))
        self.assertIn("Preflight complete", invoke(*opts, "--check"))
        self.assertFalse(self.out.exists())
        invoke(*opts)
        doc = cli.read(self.out / "run.json")
        self.assertEqual(doc["status"], "complete")
        self.assertEqual(doc["records"], 10)
        for ch in ["chr2", "chr22"]:
            summary = cli.read(self.out / ch / "summary.json")
            self.assertEqual(summary["split"], 1)
            self.assertEqual(summary["changes"][0]["pos"], 5200)
            self.assertEqual(summary["reasons"]["same_allele"], 1)
            self.assertEqual(summary["reasons"]["no_unique_balanced_PS"], 1)
            self.assertEqual(summary["calls"]["DEL"], 1)
            with gzip.open(self.out / ch / "child_support.tsv.gz", "rt") as fh:
                sets = [set(json.loads(r["names_json"])) for r in csv.DictReader(fh, delimiter="\t")]
                self.assertEqual([len(x) for x in sets], [12, 12])
                self.assertTrue(sets[0].isdisjoint(sets[1]))
        with pysam.VariantFile(str(self.out / "hapsv.vcf.gz")) as fl:
            self.assertEqual(list(fl.header.samples), ["test"])
            vs = list(fl)
            self.assertEqual(len(list(fl.fetch("chr22"))), 5)
            kids = [x for x in vs if "F_PARENT" in x.info]
            self.assertEqual(len({v.id for v in vs}), 10)
            self.assertEqual(len(kids), 4)
            self.assertEqual(len({x.info["F_PARENT"] for x in kids}), 2)
            self.assertEqual([x.samples[0]["GT"] for x in kids], [(1, 0), (0, 1)] * 2)
            for x in kids:
                self.assertTrue(x.samples[0].phased)
                self.assertEqual(x.samples[0]["PS"], 4000)
                self.assertEqual(x.samples[0]["DV"], 12)
                self.assertIsNone(x.qual)
                self.assertIsNone(x.samples[0]["GQ"])
        self.assertIn("already exists", invoke(*opts, ok=False))

    def test_empty_calls_and_sample(self):
        bam, ref = build(self.root, sample="demo", reference_only=True)
        invoke(bam, "-r", ref, "-o", self.out, "-c", "chr22")
        self.assertEqual(cli.read(self.out / "run.json")["counts"], {"chr22": 0})
        with pysam.VariantFile(str(self.out / "hapsv.vcf.gz")) as fl:
            self.assertEqual(list(fl.header.samples), ["demo"])
            self.assertEqual(list(fl), [])
        self.assertTrue((self.out / "hapsv.vcf.gz.tbi").exists())

    def test_validation(self):
        bam, ref = build(self.root)
        opts = [bam, "-r", ref, "--check"]
        self.assertIn("Sample SAMPLE", invoke(*opts))
        self.assertIn("autosomes", invoke(*opts, "-c", "chrX", ok=False))
        self.assertIn("autosomes", invoke(*opts, "-c", "chr22,chr22", ok=False))
        Path(str(bam) + ".bai").unlink()
        self.assertIn("BAM index is missing", invoke(*opts, ok=False))

    def test_refinement(self):
        refinement.selftest()


if __name__ == "__main__":
    unittest.main()
