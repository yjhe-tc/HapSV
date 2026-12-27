"""Per-chromosome INS/DEL caller. Launched in an isolated process by hapsv call."""
import csv
from pathlib import Path
import sys

from .cli import worker


if __name__ == "__main__":
    csv.field_size_limit(64 * 1024 * 1024)
    _, chrom, bam, reference, sample, destination = sys.argv
    worker(chrom, Path(bam), Path(reference), sample, Path(destination))
