import argparse
import json
import os
import re
import shlex
import shutil
import sys
import time
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from pathlib import Path

from .. import __version__


def parser():
    p = argparse.ArgumentParser(
        prog="hapsv phasing",
        description=(
            "Refine a single-sample HP/PS-tagged long-read BAM. Input files must be indexed. "
            "Joint mode also needs CpG modification tags (MM/ML)."
        ),
        epilog="Outputs: BAM, BAM.bai, BAM.stats.json, BAM.blocks.tsv and BAM.edges.tsv.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("bam", help="Coordinate sorted BAM with HP and PS seeds")
    p.add_argument("vcf", help="Indexed VCF.gz with heterozygous SNVs")
    p.add_argument("--version", action="version", version="%(prog)s " + __version__)
    p.add_argument(
        "-r",
        "--reference",
        help="Indexed FASTA, or HAPSV_REFERENCE. Required for joint mode.",
    )
    p.add_argument(
        "-o",
        "--output",
        help="Output BAM, default <input>.hapsv.<mode>.bam in current directory",
    )
    p.add_argument(
        "-t",
        "--threads",
        type=int,
        default=4,
        help="Parallel chromosomes; memory grows with workers",
    )
    p.add_argument(
        "--mode",
        choices=["joint", "snv-only"],
        default="joint",
        help="Use SNV + methylation or SNV alone",
    )
    p.add_argument(
        "--classic",
        action="store_true",
        help="Use the 0.2.1 multi-scan algorithm for comparison",
    )
    p.add_argument("--sample", help="VCF sample name. BAM must contain one sample.")
    p.add_argument(
        "-c",
        "--chromosomes",
        help="Comma-separated names; default human autosomes, other records pass through",
    )
    p.add_argument(
        "--check",
        action="store_true",
        help="Preflight only; sample up to 10000 mapped records per selected chromosome",
    )
    p.add_argument(
        "--resume",
        action="store_true",
        help="Reuse verified completed chromosome plans",
    )
    p.add_argument(
        "--keep-work",
        action="store_true",
        help="Keep intermediate plans after successful output",
    )
    p.add_argument("--no-align", action="store_true", help="Disable block orientation")
    p.add_argument(
        "--legacy-tags",
        action="store_true",
        help="Write legacy XS/XM/XO aliases; replaces existing aliases",
    )
    for name, default, desc in [
        ("min-mapq", 1, "Minimum mapping quality"),
        ("min-length", 200, "Minimum read length"),
        ("min-qual", 5.0, "Minimum PASS SNV QUAL"),
        ("min-gq", 0, "Minimum genotype quality"),
        ("min-dp", 0, "Minimum genotype depth"),
        (
            "min-snv-reads",
            3,
            "Consensus reads per HP; total per HP must be at least double",
        ),
        ("min-snv-weight", 3.0, "Minimum summed base weights per HP"),
        ("allele-frac", 0.8, "Consensus fraction"),
        ("window", 200, "Greedy CpG window size in bp"),
        ("min-cpg", 3, "Distinct CpG dyads per window"),
        ("min-hp-reads", 3, "Minimum reads per HP per ASM region"),
        ("min-asm", 0.2, "Minimum absolute methylation difference"),
        ("threshold", 3.0, "Minimum absolute assignment score"),
        ("margin", 0.0, "Top absolute score must exceed runner-up by more than this"),
        (
            "min-confidence",
            0.3,
            "Clear existing conflicting HP below this support; 0 disables clearing",
        ),
        ("bridge-score", 3.0, "Minimum absolute score in both blocks"),
        ("min-bridges", 3, "Minimum number of bridge reads"),
        ("consistency", 0.8, "Required weighted agreement"),
    ]:
        p.add_argument("--" + name, type=type(default), default=default, help=desc)
    return p


def check(a):
    import numpy as np
    import pysam

    from .evidence import hp_ps, weight
    from .pipeline import log

    for k, v in vars(a).items():
        if type(v) in (int, float) and (not np.isfinite(v) or v < 0):
            raise ValueError("Invalid parameter " + k)
    for k in (
        "threads",
        "min_length",
        "min_snv_reads",
        "min_snv_weight",
        "min_cpg",
        "window",
        "min_hp_reads",
        "threshold",
        "bridge_score",
        "min_bridges",
    ):
        if not getattr(a, k):
            raise ValueError(k + " must be positive")
    if not (
        0.5 < a.allele_frac <= 1
        and 0.5 < a.consistency <= 1
        and a.min_confidence <= 0.5
        and a.min_asm <= 1
    ):
        raise ValueError(
            "Invalid fraction: allele-frac and consistency in (0.5,1], min-confidence in [0,.5], min-asm in [0,1]"
        )
    if a.mode == "joint":
        a.reference = a.reference or os.getenv("HAPSV_REFERENCE")
        if not a.reference:
            raise ValueError("Joint mode requires -r/--reference or HAPSV_REFERENCE.")
    else:
        a.reference = None
    for key in ["bam", "vcf"] + (["reference"] if a.reference else []):
        f = Path(getattr(a, key)).resolve(strict=True)
        setattr(a, key, str(f))
    a.output = str(
        Path(a.output or (Path(a.bam).stem + ".hapsv." + a.mode + ".bam")).absolute()
    )
    if not a.output.endswith(".bam"):
        raise ValueError("Output must end in .bam")
    pysam.quickcheck(a.bam)
    with (
        pysam.AlignmentFile(a.bam, "rb", require_index=True) as b,
        pysam.VariantFile(a.vcf) as v,
    ):
        if not b.is_bam or b.header.get("HD", {}).get("SO") != "coordinate":
            raise ValueError("Expected BAM with SO:coordinate")
        if len({rg["SM"] for rg in b.header.get("RG", []) if rg.get("SM")}) > 1:
            raise ValueError("Multi-sample BAM is unsupported")
        samples = list(v.header.samples)
        if a.sample is None and len(samples) == 1:
            a.sample = samples[0]
        if a.sample not in samples:
            raise ValueError("Choose --sample from " + str(samples))
        names = {name.strip() for name in a.chromosomes.split(",")} if a.chromosomes is not None else None
        mapped = {x.contig: x.mapped for x in b.get_index_statistics()}
        if names and names - set(b.references):
            raise ValueError(
                "Contig absent from BAM: " + str(names - set(b.references))
            )
        chroms = [
            c
            for c in b.references
            if (
                (c in names)
                if names
                else (re.fullmatch(r"(chr)?([1-9]|1[0-9]|2[0-2])", c) and mapped[c] > 0)
            )
        ]
        if not chroms:
            raise ValueError("No selected chromosomes; use -c chr1,chr2")
        if a.reference:
            if not Path(a.reference + ".fai").is_file():
                raise ValueError("Missing FASTA .fai")
            with pysam.FastaFile(a.reference) as f:
                for ch in chroms:
                    if b.get_reference_length(ch) != f.get_reference_length(ch):
                        raise ValueError(ch + " reference length mismatch")
        n = seeds = mm = 0
        log("Checking indexes and seed tags on", len(chroms), "chromosomes")
        for ch in chroms:
            if ch not in v.header.contigs or v.header.contigs[ch].length not in (
                None,
                b.get_reference_length(ch),
            ):
                raise ValueError(ch + " missing in VCF header or length mismatch")
            next(v.fetch(ch), None)
            for i, r in enumerate(b.fetch(ch)):
                if i >= 10000 or (
                    i >= 300 and not a.check and seeds and (mm or not a.reference)
                ):
                    break
                n += 1
                h, p = hp_ps(r)
                if h and p is not None and weight(r, a) >= 0.3:
                    seeds += 1
                    if (
                        a.mode == "joint"
                        and (r.has_tag("MM") or r.has_tag("Mm"))
                        and (r.has_tag("ML") or r.has_tag("Ml"))
                    ):
                        mm += 1
        log(
            "sample",
            a.sample,
            "mode",
            a.mode,
            "chromosomes",
            ",".join(chroms),
            "reference",
            a.reference,
        )
        log(
            "sampled",
            n,
            "HP+PS seeds",
            seeds,
            "seed MM/ML",
            mm if a.mode == "joint" else "off",
        )
        if not seeds or (a.mode == "joint" and not mm):
            if n >= sum(mapped[ch] for ch in chroms):
                raise ValueError(
                    "No usable HP+PS seeds or joint input lacks MM/ML. Use a tagged BAM."
                )
            log(
                "WARNING: no seed or MM/ML tags in sample. Full run requires usable seeds and joint mode requires CpGs."
            )
        if a.check:
            from collections import Counter

            from .evidence import sites

            ns = sum(len(sites(v, ch, a, Counter())[0]) for ch in chroms)
            if not ns:
                raise ValueError("No eligible heterozygous SNVs")
            log("Eligible SNVs", ns)
    target = Path(a.output).parent
    while not target.exists():
        target = target.parent
    log(
        "Free GiB",
        round(shutil.disk_usage(target).free / 2**30, 1),
        "input GiB",
        round(os.stat(a.bam).st_size / 2**30, 1),
    )
    if Path(a.output).exists():
        raise FileExistsError("Output exists. Choose a new -o.")
    log("output", a.output, "workers", a.threads)
    return chroms


def signature(a, chroms):
    import numpy as np
    import pysam

    from .pipeline import sha

    args = {
        k: v
        for k, v in vars(a).items()
        if k not in ["check", "resume", "threads", "keep_work", "command_line"]
    }
    paths = [a.bam, a.vcf] + ([a.reference] if a.reference else [])
    for f in list(paths):
        paths.extend(
            str(q)
            for q in [Path(f + ext) for ext in (".bai", ".csi", ".tbi", ".fai")]
            + [Path(f).with_suffix(".bai")]
            if q.exists()
        )
    return {
        "args": args,
        "chroms": chroms,
        "version": __version__,
        "pysam": pysam.__version__,
        "numpy": np.__version__,
        "code": {f.name: sha(f) for f in Path(__file__).parent.glob("*.py")},
        "files": {f: [os.stat(f).st_size, os.stat(f).st_mtime_ns] for f in paths},
    }


def run(a, chroms):
    import fcntl

    from .pipeline import cached, emit, log, plan

    output = Path(a.output)
    output.parent.mkdir(exist_ok=True, parents=True)
    suffixes = ["", ".bai", ".blocks.tsv", ".edges.tsv", ".stats.json"]
    if (
        any(os.path.lexists(a.output + ext) for ext in suffixes)
        or output.with_suffix(".bai").exists()
        or Path(a.output + ".csi").exists()
    ):
        raise FileExistsError("Output or sidecar exists. Choose a new -o.")
    work = Path(a.output + ".work")
    if work.is_symlink() or (work.exists() and not a.resume):
        raise ValueError("Work directory exists. Use --resume or a new -o.")
    work.mkdir(exist_ok=True)
    with open(work / "lock", "a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if any(os.path.lexists(a.output + ext) for ext in suffixes):
            raise FileExistsError("Output already published")
        sig = signature(a, chroms)
        manifest = work / "manifest.json"
        if manifest.exists():
            if json.loads(manifest.read_text()) != sig:
                raise ValueError("Input, version or parameters changed. Use a new -o.")
        elif set(work.iterdir()) - {work / "lock"}:
            raise ValueError("Unexpected files in work directory")
        else:
            manifest.write_text(json.dumps(sig, indent=2))
        files = {ch: str(work / f"chr{i}") for i, ch in enumerate(chroms)}
        jobs = [(a, ch, files[ch]) for ch in chroms if not cached(files[ch], ch)]
        done = len(chroms) - len(jobs)
        log(
            "Verified checkpoints",
            done,
            "/",
            len(chroms),
            "free GiB",
            round(shutil.disk_usage(work).free / 2**30, 1),
        )
        with ProcessPoolExecutor(max_workers=min(a.threads, len(chroms))) as pool:
            pending = {pool.submit(plan, j) for j in jobs}
            while pending:
                ready, pending = wait(pending, timeout=30, return_when=FIRST_COMPLETED)
                if not ready:
                    log("Running", done, "/", len(chroms), "chromosomes complete")
                for job in ready:
                    ch = job.result()
                    done += 1
                    log("Completed", ch, done, "/", len(chroms))
        plans = {ch: cached(files[ch], ch) for ch in chroms}

        def total(k):
            return sum(v["stats"].get(k, 0) for v in plans.values())

        if not total("seeds") or not total("snvs"):
            raise ValueError("No eligible HP+PS seeds or no PASS heterozygous SNVs")
        if a.mode == "joint" and not total("windows"):
            raise ValueError(
                "No eligible CpG windows. Check C+m/MM/ML tags and reference."
            )
        if not total("snv_anchors") or (a.mode == "joint" and not total("asm_anchors")):
            log("WARNING: missing SNV or ASM anchors; inspect stats before analysis.")
        tmp = work / "result.bam"
        counts, per = emit(a, plans, files, tmp)
        if signature(a, chroms) != sig:
            raise ValueError("Inputs changed during run")
        with (
            open(str(tmp) + ".blocks.tsv", "w") as b,
            open(str(tmp) + ".edges.tsv", "w") as e,
        ):
            print("chrom", "PS", "component_PS", "flip", sep="\t", file=b)
            print(
                "chrom",
                "PS1",
                "PS2",
                "n",
                "same",
                "opposite",
                "status",
                sep="\t",
                file=e,
            )
            for ch, v in plans.items():
                for key, (root, flip) in sorted(v["orient"].items()):
                    print(ch, key, root, flip, sep="\t", file=b)
                for row in v["edges"]:
                    print(ch, *row, sep="\t", file=e)
        sig.update(
            counts=counts,
            by_chrom={c: dict(plans[c]["stats"], **per[c]) for c in plans},
        )
        Path(str(tmp) + ".stats.json").write_text(json.dumps(sig, indent=2))
        for ext in suffixes[1:] + [""]:
            os.link(str(tmp) + ext, a.output + ext)
            os.unlink(str(tmp) + ext)
    # Close the lock before unlinking it, including on NFS. Publication
    # has completed, so a cleanup failure must not invalidate the BAM.
    if not a.keep_work:
        try:
            for prefix in files.values():
                for ext in (".bin", ".json"):
                    os.remove(prefix + ext)
            manifest.unlink()
            (work / "lock").unlink()
            work.rmdir()
        except OSError as exc:
            log("WARNING: output verified, temporary files retained:", work, exc)
    log("SUCCESS", a.output, dict(counts))


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    a = parser().parse_args(argv)
    a.command_line = shlex.join(["hapsv", "phasing", *argv])
    try:
        import pysam

        from .pipeline import log
    except ImportError as exc:
        print("hapsv phasing: could not load dependencies:", exc, file=sys.stderr)
        return 1
    try:
        start = time.monotonic()
        chroms = check(a)
        if a.check:
            log("Preflight complete; full evidence validation occurs during run")
        else:
            run(a, chroms)
        log("Elapsed seconds", round(time.monotonic() - start, 1))
        return 0
    except (ValueError, OSError, RuntimeError, ImportError, pysam.SamtoolsError) as exc:
        log("ERROR", type(exc).__name__, str(exc))
        return 1
