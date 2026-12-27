"""Create tiny artificial data for testing both commands. Requires pysam."""
import argparse
import random
from pathlib import Path

import pysam


def make_demo(folder):
    folder.mkdir(parents=True, exist_ok=False)
    seq = list("".join(random.Random(101).choices("AGT", k=16000)))
    seq[4100] = "A"
    seq[4400:4416] = "CG" * 8
    seq = "".join(seq)
    fasta = folder / "ref.fa"
    fasta.write_text(">chr22\n" + seq + "\n")
    pysam.faidx(str(fasta))
    vcf = folder / "het.vcf"
    vcf.write_text(
        '##fileformat=VCFv4.2\n##contig=<ID=chr22,length=16000>\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDEMO\n'
        'chr22\t4101\t.\tA\tT\t50\tPASS\t.\tGT\t0/1\n'
    )
    pysam.tabix_index(str(vcf), preset="vcf")
    bam = folder / "seed.bam"
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"},
           "SQ": [{"SN": "chr22", "LN": len(seq)}],
           "RG": [{"ID": "demo", "SM": "DEMO"}]}
    with pysam.AlignmentFile(str(bam), "wb", header=hdr) as output:
        for i in range(24):
            hp = 1 if i < 12 else 2
            held = i % 12 == 11
            r = pysam.AlignedSegment(output.header)
            r.reference_id = 0
            r.reference_start = 4000
            r.query_name = "example_%02d" % i
            r.mapping_quality = 60
            r.flag = 0
            r.cigarstring = "1200M90I1200M"
            allele = "G" * 90 if hp == 1 else "G" * 42 + "A" + "G" * 47
            base = "N" if held else ("A" if hp == 1 else "T")
            r.query_sequence = seq[4000:4100] + base + seq[4101:5200] + allele + seq[5200:6400]
            r.query_qualities = [35] * r.query_length
            r.set_tag("RG", "demo")
            r.set_tag("MM", "C+m?," + ",".join(["0"] * 8) + ";")
            r.set_tag("ML", [250 if hp == 1 else 3] * 8)
            if not held:
                r.set_tag("HP", hp)
                r.set_tag("PS", 4101)
            output.write(r)
    pysam.index(str(bam))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="new directory to create")
    make_demo(parser.parse_args().directory)
