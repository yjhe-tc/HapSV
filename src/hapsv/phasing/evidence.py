"""All positions internal to this module are zero-based. PS values remain opaque."""

import math
import re

import numpy as np


def hp_ps(r):
    h = r.get_tag("HP") if r.has_tag("HP") else 0
    p = r.get_tag("PS") if r.has_tag("PS") else None
    if p is not None and (not isinstance(p, int) or not 0 <= p < 2**31):
        raise ValueError(f"Invalid integer PS on {r.query_name}")
    return h if h in (1, 2) else 0, p


def weight(r, a):
    if r.flag & (4 | 256 | 512 | 1024 | 2048) or r.mapping_quality < a.min_mapq:
        return 0.0
    length = r.query_length or 0
    if length < a.min_length or not r.cigartuples:
        return 0.0
    rate = (r.get_tag("NM") if r.has_tag("NM") else 0) / length
    if rate > 0.30:
        return 0.0
    span = 0
    if r.has_tag("SA"):
        for item in r.get_tag("SA").rstrip(";").split(";"):
            fields = item.split(",")
            if len(fields) > 1 and fields[0] == r.reference_name:
                span = max(span, abs(int(fields[1]) - 1 - r.reference_start))
    if span > 1000000:
        return 0.0
    return (
        max(0.001, 1 - 10 ** (-r.mapping_quality / 10))
        * math.exp(-rate / 0.1)
        * min(1, length / 1000)
        * max(0.001, math.exp(-span / 50000))
    ) ** 0.25


def sites(vcf, chrom, a, stats):
    d = {}
    for v in vcf.fetch(chrom):
        stats["vcf_records"] += 1
        if (
            not v.alts
            or len(v.alts) != 1
            or any(b not in ("A", "C", "G", "T") for b in v.alleles)
        ):
            continue
        if v.samples[a.sample].get("GT") not in ((0, 1), (1, 0)):
            continue
        if "PASS" not in v.filter or v.qual is None or v.qual < a.min_qual:
            continue
        if a.min_gq and (v.samples[a.sample].get("GQ") or 0) < a.min_gq:
            continue
        if a.min_dp and (v.samples[a.sample].get("DP") or 0) < a.min_dp:
            continue
        if v.start in d:
            d[v.start] = None
        else:
            d[v.start] = v.alleles
    d = {pos: b for pos, b in d.items() if b}
    stats["snvs"] = len(d)
    return np.array(sorted(d), dtype=np.int64), d


def methyl(r, ref, stats):
    """Decode C+m via htslib. Do not interpret absent or malformed ML as zero."""
    mm = "MM" if r.has_tag("MM") else "Mm"
    ml = "ML" if r.has_tag("ML") else "Ml"
    if not r.has_tag(mm) or not r.has_tag(ml):
        stats["missing_mod_tags"] += 1
        return None
    if r.has_tag("MN") and r.get_tag("MN") != r.query_length:
        stats["invalid_mod_tags"] += 1
        return None
    groups = re.findall(r"(?:^|;)C\+([a-z]+)([.?]?)(?=,|;|$)", r.get_tag(mm))
    modes = [mode for codes, mode in groups if "m" in codes]
    if len(modes) != 1:
        stats["unsupported_mod_groups"] += 1
        return None
    decoded = r.modified_bases
    if decoded is None:
        stats["invalid_mod_tags"] += 1
        return None
    calls = decoded.get(("C", int(r.is_reverse), "m"), [])
    if any(q < 0 for _, q in calls):
        stats["invalid_mod_tags"] += 1
        return None
    if modes[0] == "?":
        if not calls:
            return None
        arr = np.asarray(calls, dtype=np.int64)
        qp = arr[:, 0]
        prob = (arr[:, 1] + 0.5) / 256
    else:
        seq = np.frombuffer(r.query_sequence.encode(), dtype="S1")
        qp = np.flatnonzero(seq == (b"G" if r.is_reverse else b"C"))
        prob = np.zeros(len(qp))
        if calls:
            arr = np.asarray(calls, dtype=np.int64)
            idx = np.searchsorted(qp, arr[:, 0])
            if np.any(idx >= len(qp)) or np.any(qp[idx] != arr[:, 0]):
                stats["invalid_mod_tags"] += 1
                return None
            prob[idx] = (arr[:, 1] + 0.5) / 256
    if not len(qp):
        return None
    return qp, prob


def observations(r, snvs, ref, stats, decoder=methyl):
    """Map sparse sites by CIGAR runs without per-base aligned-pair tuples."""
    pos, alleles = snvs
    lo, hi = pos.searchsorted([r.reference_start, r.reference_end])
    mods = decoder(r, ref, stats) if ref is not None else None
    if lo == hi and mods is None:
        return [], ([], [])
    ops = np.asarray(r.cigartuples, dtype=np.int64)
    op, n = ops.T
    if np.any(op > 8):
        raise ValueError("Unsupported CIGAR operation")
    aligned = (op == 0) | (op == 7) | (op == 8)
    qend = np.cumsum(n * (aligned | (op == 1) | (op == 4)))[aligned]
    rend = r.reference_start + np.cumsum(n * (aligned | (op == 2) | (op == 3)))[aligned]
    lens = n[aligned]
    if not len(lens):
        return [], ([], [])

    def project(x, src, dst):
        idx = np.minimum(src.searchsorted(x, side="right"), len(src) - 1)
        delta = src[idx] - x
        valid = (delta > 0) & (delta <= lens[idx])
        return valid, (dst[idx] - delta)[valid]

    bases = []
    if lo < hi and r.query_qualities is not None:
        x = pos[lo:hi]
        ok, q = project(x, rend, qend)
        seq = r.query_sequence
        qual = r.query_qualities
        for rp, qp in zip(x[ok].tolist(), q.tolist()):
            b = seq[qp]
            if b in alleles[rp] and 4 <= qual[qp] < 255:
                bases.append((rp, int(b == alleles[rp][1]), qual[qp]))
    if mods is None:
        return bases, ([], [])
    ok, p = project(mods[0], qend, rend)
    p -= int(r.is_reverse)
    prob = mods[1][ok]
    good = (p >= 0) & (p + 1 < len(ref))
    p = p[good]
    mask = (ref[p] == 67) & (ref[p + 1] == 71)
    return bases, (p[mask], prob[good][mask])


def windows(mask, a):
    # bytearray.find scans runs in C, no chromosome-wide Python position set.
    starts = []
    p = mask.find(b"\1")
    while p >= 0:
        if mask.count(b"\1", p, p + a.window) >= a.min_cpg:
            starts.append(p)
        p = mask.find(b"\1", p + a.window)
    return np.asarray(starts, dtype=np.int64)


def regions(mods, starts, a):
    p, v = mods
    if not len(p) or not len(starts):
        return []
    ids = starts.searchsorted(p, side="right") - 1
    keep = (ids >= 0) & (p < starts[ids] + a.window)
    ids = ids[keep]
    if not len(ids):
        return []
    k = np.r_[0, np.flatnonzero(np.diff(ids)) + 1]
    counts = np.diff(np.r_[k, len(ids)])
    return list(
        zip(
            ids[k].tolist(),
            (np.add.reduceat(v[keep], k) / counts).tolist(),
            counts.tolist(),
        )
    )


def fast_methyl(r, ref, stats):
    """Vectorized standard ONT C+ groups; delegate other layouts to htslib."""

    def fallback():
        stats["decode_fallback"] += 1
        return methyl(r, ref, stats)

    if (
        not r.has_tag("MM")
        or not r.has_tag("ML")
        or (r.has_tag("MN") and r.get_tag("MN") != r.query_length)
    ):
        return fallback()
    tag = r.get_tag("MM")
    if not tag.endswith(";"):
        return fallback()
    ml = r.get_tag("ML")
    if getattr(ml, "typecode", None) != "B":
        return fallback()
    offset = 0
    target = None
    nmax = 0
    amax = 0
    has_a = False
    for part in tag[:-1].split(";"):
        head, sep, body = part.partition(",")
        group = re.fullmatch(r"(C\+(?:m|h|mh|hm)|A\+a)([.?]?)", head)
        if not group or (
            sep
            and (
                not body
                or not re.fullmatch("[0-9,]+", body)
                or ",," in body
                or body.startswith(",")
                or body.endswith(",")
            )
        ):
            return fallback()
        label, mode = group.groups()
        codes = label[2:]
        if label == "A+a":
            if has_a:
                return fallback()
            has_a = True
        size = body.count(",") + 1 if sep else 0
        if "m" in codes:
            if target is not None:
                return fallback()
            target = body, mode, offset + codes.index("m"), size, len(codes)
        elif size:
            sk = np.fromstring(body, sep=",", dtype=np.int64)
            if len(sk) != size or (sk < 0).any() or sk.max() > r.query_length:
                return fallback()
            if label == "A+a":
                amax = int(sk.sum()) + size
            else:
                nmax = max(nmax, int(sk.sum()) + size)
        offset += size * len(codes)
    if target is None or len(ml) != offset:
        return fallback()
    body, mode, off, n, stride = target
    sequence = r.query_sequence
    if not sequence or (amax and amax > sequence.count("T" if r.is_reverse else "A")):
        return fallback()
    seq = np.frombuffer(sequence.encode(), dtype=np.uint8)
    q = np.flatnonzero(seq == (71 if r.is_reverse else 67))
    if nmax > len(q) or n > len(q):
        return fallback()
    delta = (
        np.fromstring(body, sep=",", dtype=np.int64)
        if n
        else np.empty(0, dtype=np.int64)
    )
    if len(delta) != n or (n and (delta.min() < 0 or delta.max() > r.query_length)):
        return fallback()
    ix = np.cumsum(delta + 1) - 1
    if n and ix[-1] >= len(q):
        return fallback()
    prob = (
        np.frombuffer(ml, dtype=np.uint8)[off : off + n * stride : stride] + 0.5
    ) / 256.0
    if r.is_reverse:
        ix = len(q) - 1 - ix[::-1]
        prob = prob[::-1]
    stats["decode_fast"] += 1
    if has_a:
        stats["decode_fast_with_a"] += 1
    if mode == "?":
        return (q[ix], prob) if n else None
    v = np.zeros(len(q))
    v[ix] = prob
    return (q, v) if len(q) else None
