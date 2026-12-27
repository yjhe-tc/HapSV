"""One BAM pass per chromosome, then replay sparse observations twice."""

import os
import struct
import tempfile
import time
from pathlib import Path

import numpy as np
from .evidence import fast_methyl, hp_ps, observations, regions, weight, windows
from .model import best

HEADER = struct.Struct("<iBidII")
BASE = struct.Struct("<IBB")


def replay(f, n):
    f.seek(0)
    for _ in range(n):
        start, h, p, w, nb, nc = HEADER.unpack(f.read(HEADER.size))
        bases = list(BASE.iter_unpack(f.read(nb * BASE.size)))
        if nc:
            pos = np.frombuffer(f.read(nc * 4), dtype="<u4")
            values = np.frombuffer(f.read(nc * 2), dtype="<u2") / 512.0
        else:
            pos, values = [], []
        yield start, h, None if p < 0 else p, w, bases, (pos, values)


def extract(a, chrom, scan, ref, positions, model, stats, path, d, log):
    from .pipeline import digest, REC, SKIP

    for name in (
        "decode_fast",
        "decode_fast_with_a",
        "decode_fallback",
        "multi_ps_scored",
        "multi_ps_qualified",
        "bridges_with_asm",
        "bridges_threshold_gain",
        "bridges_threshold_loss",
    ):
        stats[name] = 0
    mask = bytearray(len(ref))
    view = np.frombuffer(mask, dtype=np.uint8)
    seen = set()
    scratch = os.environ.get("HAPSV_TMPDIR") or Path(path).parent
    log(chrom, "1/3 extract SNV and CpG once")
    t = time.monotonic()
    with tempfile.TemporaryFile(dir=scratch, buffering=1024 * 1024) as f:
        for r in scan("extract"):
            if r.is_unmapped:
                continue
            stats["mapped"] += 1
            digest(r, d)
            w = weight(r, a)
            if not w:
                f.write(HEADER.pack(0, 0, -1, 0, 0, 0))
                continue
            h, p = hp_ps(r)
            seeded = h and p is not None
            bases, (pos, v) = observations(r, positions, ref, stats, fast_methyl)
            if seeded:
                if len(pos):
                    view[pos] = 1
                if w >= 0.3:
                    if r.query_name in seen:
                        raise ValueError(
                            f"{chrom}: repeated primary seed QNAME {r.query_name}"
                        )
                    seen.add(r.query_name)
            f.write(
                HEADER.pack(
                    r.reference_start,
                    h,
                    p if p is not None else -1,
                    w,
                    len(bases),
                    len(pos),
                )
            )
            if bases:
                f.write(b"".join(BASE.pack(*b) for b in bases))
            if len(pos):
                f.write(pos.astype("<u4", copy=False).tobytes())
                # ML midpoints (2*byte+1)/512 and implicit zeros are exact.
                f.write((v * 512).astype("<u2").tobytes())
        log(
            chrom,
            "decode fast",
            stats["decode_fast"],
            "incl A+a",
            stats["decode_fast_with_a"],
            "fallback",
            stats["decode_fallback"],
        )
        stats["scratch_bytes"] = f.tell()
        stats["seeds"] = len(seen)
        del seen
        starts = windows(mask, a)
        del mask, view
        stats["windows"] = len(starts)
        stats["extract_seconds"] = round(time.monotonic() - t, 3)
        t = time.monotonic()
        log(chrom, "2/3 anchors", stats["snvs"], "SNVs", len(starts), "windows")
        for start, h, p, w, bases, mods in replay(f, stats["mapped"]):
            if h and p is not None and w >= 0.3:
                model.add(h, p, w, start, bases, regions(mods, starts, a))
        stats["snv_anchors"] = sum(
            model.consensus(x) is not None
            for g in model.snv.values()
            for x in g.values()
        )
        stats["asm_anchors"] = sum(
            model.methyl_anchor(x) is not None
            for g in model.asm.values()
            for x in g.values()
        )
        stats["anchor_seconds"] = round(time.monotonic() - t, 3)
        t = time.monotonic()
        log(
            chrom,
            "3/3 scoring",
            stats["snv_anchors"],
            "SNV anchors",
            stats["asm_anchors"],
            "ASM anchors",
        )
        with open(str(path) + ".part", "wb") as out:
            for _, h, p, w, bases, mods in replay(f, stats["mapped"]):
                if not w:
                    out.write(REC.pack(SKIP, 0.0, 0.0, 0, 0))
                    continue
                scores = model.score(h, p, w, bases, regions(mods, starts, a))
                if len(scores) >= 2:
                    stats["multi_ps_scored"] += 1
                    good = [
                        v for v in scores.values() if abs(v[0] + v[1]) >= a.bridge_score
                    ]
                    enough = (
                        sum(abs(v[0]) >= a.bridge_score for v in scores.values()) >= 2
                    )
                    if len(good) >= 2:
                        stats["multi_ps_qualified"] += 1
                        stats["bridges_with_asm"] += int(any(v[3] > 0 for v in good))
                        stats["bridges_threshold_gain"] += int(not enough)
                    elif enough:
                        stats["bridges_threshold_loss"] += 1
                if not a.no_align:
                    model.bridge(scores, w)
                key, (s, m, ns, nm) = best(scores, p, a)
                if p is None and scores and key is None:
                    stats["block_ties"] += 1
                out.write(REC.pack(-1 if key is None else key, s, m, ns, nm))
        os.replace(str(path) + ".part", path)
        stats["score_seconds"] = round(time.monotonic() - t, 3)
