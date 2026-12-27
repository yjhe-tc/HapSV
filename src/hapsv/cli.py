"""Entry point shared by the installed script and python -m hapsv."""
import argparse
import sys

from . import __version__


def main(argv=None):
    args = list(sys.argv[1:] if argv is None else argv)
    parser = argparse.ArgumentParser(
        prog="hapsv", usage="hapsv [-h] [--version] {phasing,call} ...",
        description="HapSV " + __version__ + " | Haplotype-aware long-read analysis",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""Commands:
  phasing   Refine HP/PS tags in an indexed, seeded BAM using SNVs and optional 5mC.
  call      Call single-sample insertions and deletions from a tagged BAM.

Examples:
  hapsv phasing tagged.bam het.vcf.gz -r ref.fa -o joint.bam
  hapsv call joint.bam -r ref.fa -o calls

Run 'hapsv phasing -h' or 'hapsv call -h' for inputs and options."""
    )
    parser.add_argument("--version", action="version", version=f"hapsv {__version__}")
    if not args:
        parser.print_help()
        return 0
    command = args.pop(0)
    try:
        if command == "phasing":
            from .phasing.cli import main as run
        elif command == "call":
            from .calling.cli import main as run
        else:
            if command in ("-h", "--help", "--version"):
                parser.parse_args([command])
            parser.error(f"unknown command {command!r}. Use 'phasing' or 'call'.")
        return run(args)
    except KeyboardInterrupt:
        print(f"hapsv {command}: interrupted", file=sys.stderr)
        return 130
    except ModuleNotFoundError as exc:
        if exc.name not in ("pysam", "numpy", "fcntl"):
            raise
        print(f"hapsv {command}: missing {exc.name}. Use Linux and install the "
              "dependencies described in README.md.", file=sys.stderr)
        return 1
