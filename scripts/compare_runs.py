"""Check paired runs on identical inputs. Print counts and positions in the stream, never read IDs."""
import argparse
import csv
import gzip
from itertools import zip_longest
import json
from pathlib import Path
import sys

import pysam


def require(ok, label):
    if not ok:
        raise ValueError(label)


def compare(a, b, label):
    n = 0
    for n, (left, right) in enumerate(zip_longest(a, b), 1):
        require(left == right, f"{label} differs at record {n}")
    return n


def vcf(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as stream:
        for row in stream:
            if not row.startswith("#"):
                yield row.rstrip("\r\n")


def support(path):
    with gzip.open(path, "rt", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            names = json.loads(row.pop("names_json"))
            require(len(set(names)) == len(names), "Duplicate support read")
            yield row, sorted(names)


def phase(old, new):
    with pysam.AlignmentFile(str(old), "rb", require_index=True) as a, \
            pysam.AlignmentFile(str(new), "rb", require_index=True) as b:
        require(a.references == b.references and a.lengths == b.lengths, "Reference dictionary differs")
        # Program-line metadata may change between releases.
        n = compare((r.to_string() for r in a), (r.to_string() for r in b), "SAM fields/tags")
    require(n > 0, "Empty BAM")
    for ext in [".blocks.tsv", ".edges.tsv"]:
        require(Path(str(old) + ext).read_bytes() == Path(str(new) + ext).read_bytes(), ext)
    counts = [json.loads(Path(str(p) + ".stats.json").read_text())["counts"] for p in (old, new)]
    require(counts[0] == counts[1] and counts[0]["records"] == n, "Phasing counts differ")
    print("PASS phasing", n, "alignments, SAM fields, tags, edges, blocks and counts")


def calls(old, new):
    a, b = [json.loads((folder / "run.json").read_text()) for folder in (old, new)]
    for data in (a, b):
        require(data["status"] == "complete", "Incomplete run")
    for name in ["sample", "chromosomes", "records", "counts"]:
        require(a[name] == b[name], f"run.json {name} mismatch")
    n = compare(vcf(old / "hapsv.vcf.gz"), vcf(new / "hapsv.vcf.gz"), "final VCF")
    require(n == a["records"], "VCF count mismatch")
    with pysam.VariantFile(str(new / "hapsv.vcf.gz")) as f:
        require(list(f.header.samples) == [a["sample"]], "VCF sample mismatch")
        require(sum(1 for ch in a["chromosomes"] if a["counts"][ch] for _ in f.fetch(ch)) == n, "VCF index")
    for chrom in a["chromosomes"]:
        x, y = old / chrom, new / chrom
        for key in ["initial/calls.vcf", "refined.vcf.gz"]:
            compare(vcf(x / key), vcf(y / key), chrom + " " + key)
        for key in ["initial/support.tsv.gz", "child_support.tsv.gz"]:
            compare(support(x / key), support(y / key), chrom + " " + key)
        require(json.loads((x / "summary.json").read_text()) ==
                json.loads((y / "summary.json").read_text()), chrom + " decisions differ")
    print("PASS call", n, "VCF rows, support sets and split decisions across",
          len(a["chromosomes"]), "chromosome(s)")


def main():
    csv.field_size_limit(64 * 1024 * 1024)
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("command", choices=("phasing", "call"))
    p.add_argument("old", type=Path, help="Old tagged BAM or caller output directory")
    p.add_argument("new", type=Path, help="New tagged BAM or caller output directory")
    args = p.parse_args()
    require(not args.old.samefile(args.new), "Choose two different results")
    (phase if args.command == "phasing" else calls)(args.old, args.new)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, OSError, csv.Error) as exc:
        print("FAIL", exc, file=sys.stderr)
        sys.exit(1)
