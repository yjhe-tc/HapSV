import hashlib
import json
import os
import struct
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
import pysam

from .evidence import hp_ps, observations, regions, sites, weight, windows
from .model import Model, best, decide

# One small record per mapped alignment in index order, independent of BAM size.
REC = struct.Struct("<i dd II")
SKIP = -2


def log(*msg):
    print(time.strftime("[%F %T]"), *msg, file=sys.stderr, flush=True)


def digest(r, d):
    d.update((r.query_name or "").encode())
    d.update(struct.pack("<iH", r.reference_start, r.flag))


def plan(job):
    a, chrom, prefix = job
    start = time.monotonic()
    stats = Counter()
    model = Model(a)
    path = Path(prefix + ".bin")
    with pysam.AlignmentFile(a.bam, "rb") as bam, pysam.VariantFile(a.vcf) as vcf:

        def scan(stage):
            then = time.monotonic()
            for i, r in enumerate(bam.fetch(chrom), 1):
                if i % 1000 == 0 and time.monotonic() - then > 60:
                    log(chrom, stage, i, "alignments visited")
                    then = time.monotonic()
                yield r

        positions = sites(vcf, chrom, a, stats)
        ref = None
        if a.mode == "joint" and not a.classic:
            from .spool import extract

            d = hashlib.sha256()
            with pysam.FastaFile(a.reference) as f:
                ref = np.frombuffer(f.fetch(chrom).upper().encode(), dtype=np.uint8)
            extract(a, chrom, scan, ref, positions, model, stats, path, d, log)
        else:
            starts = []
            if a.mode == "joint":
                with pysam.FastaFile(a.reference) as f:
                    ref = np.frombuffer(f.fetch(chrom).upper().encode(), dtype=np.uint8)
                mask = bytearray(len(ref))
                view = np.frombuffer(mask, dtype=np.uint8)
                log(chrom, "1/3 CpG discovery")
                for r in scan("CpG"):
                    if not weight(r, a):
                        continue
                    h, p = hp_ps(r)
                    if not h or p is None:
                        continue
                    _, (cpg, _) = observations(r, (positions[0][:0], {}), ref, stats)
                    if len(cpg):
                        view[cpg] = 1
                starts = windows(mask, a)
                stats["windows"] = len(starts)
                del mask, view
            log(chrom, "2/3 anchors", stats["snvs"], "SNVs", len(starts), "windows")
            seen = set()
            for r in scan("anchors"):
                w = weight(r, a)
                if w < 0.3:
                    continue
                h, p = hp_ps(r)
                if not h or p is None:
                    continue
                if r.query_name in seen:
                    raise ValueError(
                        f"{chrom}: repeated primary seed QNAME {r.query_name}, expected single-sample long reads"
                    )
                seen.add(r.query_name)
                stats["seeds"] += 1
                bases, mods = observations(r, positions, ref, Counter())
                model.add(h, p, w, r.reference_start, bases, regions(mods, starts, a))
            del seen
            stats["snv_anchors"] = sum(
                model.consensus(x) is not None
                for group in model.snv.values()
                for x in group.values()
            )
            stats["asm_anchors"] = sum(
                model.methyl_anchor(x) is not None
                for group in model.asm.values()
                for x in group.values()
            )
            log(
                chrom,
                "3/3 scoring",
                stats["snv_anchors"],
                "SNV anchors",
                stats["asm_anchors"],
                "ASM anchors",
            )
            d = hashlib.sha256()
            with open(str(path) + ".part", "wb") as out:
                for r in scan("scoring"):
                    if r.is_unmapped:
                        continue
                    digest(r, d)
                    stats["mapped"] += 1
                    w = weight(r, a)
                    if not w:
                        out.write(REC.pack(SKIP, 0.0, 0.0, 0, 0))
                        continue
                    h, p = hp_ps(r)
                    bases, mods = observations(r, positions, ref, Counter())
                    scores = model.score(h, p, w, bases, regions(mods, starts, a))
                    if not a.no_align:
                        model.bridge(scores, w)
                    key, (s, m, ns, nm) = best(scores, p, a)
                    if p is None and scores and key is None:
                        stats["block_ties"] += 1
                    out.write(REC.pack(-1 if key is None else key, s, m, ns, nm))
            os.replace(str(path) + ".part", path)
    orient, edges = model.orient()
    stats.update(
        {
            "blocks": len(orient),
            "flips": sum(v[1] for v in orient.values()),
            "joined": sum(e[-1] == "joined" for e in edges),
            "conflicts": sum(e[-1] == "conflict" for e in edges),
        }
    )
    stats["seconds"] = round(time.monotonic() - start, 2)
    data = {
        "chrom": chrom,
        "stats": stats,
        "orient": orient,
        "edges": edges,
        "digest": d.hexdigest(),
        "plan_sha": sha(path),
    }
    tmp = Path(prefix + ".json.part")
    tmp.write_text(json.dumps(data))
    tmp.replace(prefix + ".json")
    return chrom


def sha(path):
    d = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1048576), b""):
            d.update(b)
    return d.hexdigest()


def cached(prefix, chrom):
    f = Path(prefix + ".json")
    if not f.exists():
        return None
    data = json.loads(f.read_text())
    if data["chrom"] != chrom or sha(prefix + ".bin") != data["plan_sha"]:
        raise ValueError(f"Invalid checkpoint: {prefix}")
    data["orient"] = {int(k): v for k, v in data["orient"].items()}
    return data


def remove(r, keys):
    for k in keys:
        if r.has_tag(k):
            r.set_tag(k, None)


def update(r, rec, orient, a, counts):
    key, s, m, ns, nm = rec
    h, p = hp_ps(r)
    if key == SKIP:
        counts["excluded"] += 1
        if not h or p not in orient:
            return
        root, flip = orient[p]
        r.set_tag("ZC", root, "i")
        if flip:
            r.set_tag("HP", 3 - h, "i")
            for k in ("ZL", "ZS", "ZM"):
                if r.has_tag(k):
                    r.set_tag(k, -float(r.get_tag(k)), "f")
            if a.legacy_tags:
                for k in ("XS", "XM"):
                    if r.has_tag(k):
                        r.set_tag(k, -float(r.get_tag(k)), "f")
            counts["excluded_flipped"] += 1
        return
    previous_hapsv = r.has_tag("ZL") or r.has_tag("ZQ")
    action, new, ps, root, score = decide(
        h, p, None if key < 0 else key, s, m, ns, nm, orient, a
    )
    counts[action] += 1
    remove(
        r,
        ["ZQ", "ZM", "ZS", "ZL", "ZC", "ZN", "ZI", "ZA"]
        + (
            ["XS", "XM", "XO"]
            if a.legacy_tags or (previous_hapsv and r.has_tag("XO"))
            else []
        ),
    )
    if (h, p) != (new, ps) or not new:
        remove(r, ["PC", "PS", "HP"])
    if new:
        r.set_tag("HP", new, "i")
        if ps is not None:
            r.set_tag("PS", ps, "i")
        if root is not None:
            r.set_tag("ZC", root, "i")
    r.set_tag("ZA", action)
    if score:
        s, m, c, ns, nm = score
        for k, x in [("ZS", s), ("ZM", m), ("ZL", s + m), ("ZQ", c)]:
            r.set_tag(k, x, "f")
        r.set_tag("ZN", ns, "i")
        r.set_tag("ZI", nm, "i")
        if a.legacy_tags:
            for k, x in [("XS", s), ("XM", m), ("XO", c)]:
                r.set_tag(k, x, "f")
        if action == "new":
            counts["new_both" if ns and nm else "new_snv" if ns else "new_meth"] += 1


def emit(a, plans, files, tmp):
    counts = Counter()
    per = {c: Counter() for c in plans}
    streams = {}
    ds = {c: hashlib.sha256() for c in plans}
    t = min(a.threads, 8)
    last = time.monotonic()
    try:
        with pysam.AlignmentFile(a.bam, "rb", threads=max(1, t // 3)) as src:
            head = src.header.to_dict()
            pg = head.setdefault("PG", [])
            name = "hapsv_phasing"
            while any(x["ID"] == name for x in pg):
                name += ".1"
            from . import __version__

            pg.append(
                {
                    "ID": name,
                    "PN": "hapsv",
                    "VN": __version__,
                    "CL": a.command_line.replace("\t", " ").replace("\n", " ").replace("\r", " "),
                }
            )
            with pysam.AlignmentFile(
                tmp, "wb", header=head, threads=max(1, t - t // 3)
            ) as dst:
                n_expected = src.mapped + src.unmapped
                for r in src.fetch(until_eof=True):
                    if counts["records"] % 1000 == 0 and time.monotonic() - last > 30:
                        log("Writing BAM", counts["records"], "/", n_expected)
                        last = time.monotonic()
                    counts["records"] += 1
                    if not r.is_unmapped and r.reference_name in plans:
                        ch = r.reference_name
                        if ch not in streams:
                            streams[ch] = open(files[ch] + ".bin", "rb")  # noqa: SIM115 - closed in finally
                            log("Writing", ch, "records so far", counts["records"])
                        digest(r, ds[ch])
                        update(
                            r,
                            REC.unpack(streams[ch].read(REC.size)),
                            plans[ch]["orient"],
                            a,
                            per[ch],
                        )
                    else:
                        counts["passthrough"] += 1
                    dst.write(r)
        for ch, data in plans.items():
            if ds[ch].hexdigest() != data["digest"] or (
                ch in streams and streams[ch].read(1)
            ):
                raise ValueError(f"{ch}: BAM and plan order mismatch")
            counts.update(per[ch])
    finally:
        for stream in streams.values():
            stream.close()
    log("Index and verify", counts["records"], "records")
    pysam.quickcheck(str(tmp))
    pysam.index("-@", str(t), str(tmp))
    with pysam.AlignmentFile(a.bam, "rb") as src, pysam.AlignmentFile(tmp, "rb") as dst:

        def summary(b):
            return (
                b.references,
                b.lengths,
                b.mapped,
                b.unmapped,
                [(v.mapped, v.unmapped) for v in b.get_index_statistics()],
            )

        if (
            summary(src) != summary(dst)
            or dst.mapped + dst.unmapped != counts["records"]
        ):
            raise ValueError("Input and output alignment counts differ")
    return counts, per
