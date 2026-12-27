"""Per-contig anchor statistics. The read under evaluation is subtracted before thresholds."""

import math
from array import array
from collections import defaultdict
from itertools import combinations


class Model:
    def __init__(self, a):
        self.a = a
        self.snv = {}
        self.asm = {}
        self.starts = {}
        self.edges = defaultdict(lambda: [0, 0.0, 0.0])

    def add(self, h, p, w, start, bases, regs):
        self.starts[p] = min(start, self.starts.get(p, start))
        i = 4 * (h - 1)
        for pos, b, q in bases:
            group = self.snv.setdefault(pos, {})
            if p not in group:
                group[p] = array("d", [0]) * 8
            x = group[p]
            x[i + b] += 1
            x[i + 2 + b] += w * (1 - 10 ** (-q / 10))
        i = 3 * (h - 1)
        for reg, v, _ in regs:
            group = self.asm.setdefault(reg, {})
            if p not in group:
                group[p] = array("d", [0]) * 6
            x = group[p]
            x[i] += 1
            x[i + 1] += w
            x[i + 2] += v * w

    def consensus(self, x):
        out = []
        for i in (0, 4):
            n, m, u, v = x[i : i + 4]
            if n + m < 2 * self.a.min_snv_reads or u + v < self.a.min_snv_weight:
                return None
            b = int(v > u)
            if (m if b else n) < self.a.min_snv_reads or max(
                u, v
            ) < self.a.allele_frac * (u + v):
                return None
            out.append(b)
        return out[0] if out[0] != out[1] else None

    def methyl_anchor(self, x):
        n, w, t, m, z, u = x
        if min(n, m) < self.a.min_hp_reads or min(w, z) <= 0:
            return None
        left, right = t / w, u / z
        diff = abs(left - right)
        lam = diff * (1 - math.exp(-min(n, m) / 5))
        if diff < self.a.min_asm or lam < 0.05:
            return None
        return max(0.01, min(0.99, left)), max(0.01, min(0.99, right)), lam

    def score(self, h, p, w, bases, regs):
        scores = defaultdict(lambda: [0.0, 0.0, 0, 0])
        own = h in (1, 2) and p is not None and w >= 0.3
        for pos, b, q in bases:
            for key, x in self.snv.get(pos, {}).items():
                if own and key == p:
                    x = x[:]
                    i = 4 * (h - 1) + b
                    x[i] -= 1
                    x[i + 2] -= w * (1 - 10 ** (-q / 10))
                first = self.consensus(x)
                if first is None:
                    continue
                err = max(10 ** (-q / 10), 1e-6)
                s = math.log((1 - err) / err)
                scores[key][0] += s if first == b else -s
                scores[key][2] += 1
        for reg, v, n in regs:
            for key, x in self.asm.get(reg, {}).items():
                if own and key == p:
                    x = x[:]
                    i = 3 * (h - 1)
                    x[i] -= 1
                    x[i + 1] -= w
                    x[i + 2] -= w * v
                pars = self.methyl_anchor(x)
                if pars is None:
                    continue
                l, r, lam = pars
                scores[key][1] += (
                    lam
                    * min(n, 5)
                    * (v * math.log(l / r) + (1 - v) * math.log((1 - l) / (1 - r)))
                )
                scores[key][3] += 1
        return scores

    def bridge(self, scores, w):
        good = sorted(
            (p, s + m)
            for p, (s, m, _, _) in scores.items()
            if abs(s + m) >= self.a.bridge_score
        )
        for (p, x), (q, y) in combinations(good, 2):
            vote = self.edges[p, q]
            vote[0] += 1
            vote[1 if x * y > 0 else 2] += min(abs(x), abs(y), 12) * w

    def orient(self):
        # Parity forest. The earliest block fixes component direction.
        parent = {p: p for p in self.starts}
        parity = dict.fromkeys(parent, 0)

        def find(p):
            path = []
            while parent[p] != p:
                path.append(p)
                p = parent[p]
            for j in reversed(path):
                parity[j] ^= parity[parent[j]]
                parent[j] = p
            return p

        rows = []
        for (p, q), (n, x, y) in sorted(
            self.edges.items(), key=lambda z: (-max(z[1][1:]), z[0])
        ):
            rel = int(y > x)
            status = "weak"
            if (
                n >= self.a.min_bridges
                and x + y >= 6
                and max(x, y) / (x + y) >= self.a.consistency
            ):
                u, v = find(p), find(q)
                k = parity[p] ^ parity[q] ^ rel
                if u == v:
                    status = "conflict" if k else "redundant"
                else:
                    parent[u] = v
                    parity[u] = k
                    status = "joined"
            rows.append((p, q, n, x, y, status))
        first = {}
        for p in sorted(parent, key=lambda x: (self.starts[x], x)):
            first.setdefault(find(p), p)
        out = {}
        for p in parent:
            root = first[find(p)]
            out[p] = (root, parity[p] ^ parity[root])
        return out, rows


def best(scores, p, a):
    if p is not None:
        return p, scores.get(p, (0.0, 0.0, 0, 0))
    order = sorted(scores, key=lambda k: (-abs(sum(scores[k][:2])), k))
    if not order:
        return None, (0.0, 0.0, 0, 0)
    if (
        len(order) > 1
        and abs(sum(scores[order[0]][:2])) - abs(sum(scores[order[1]][:2])) <= a.margin
    ):
        return None, (0.0, 0.0, 0, 0)
    return order[0], scores[order[0]]


def decide(h, p, key, s, m, ns, nm, orient, a):
    """Only compare a PS-less existing HP with local, pre-flip orientation."""
    total = s + m
    action = "keep"
    if h and p is None:
        if key is None or abs(total) < a.threshold or (total > 0) != (h == 1):
            return "hp_without_ps", h, None, None, None
        action = "ps_added"
    elif not h:
        if key is None or abs(total) < a.threshold:
            return "ambiguous", 0, None, None, None
        h = 1 if total > 0 else 2
        action = "new"
    root, flip = orient.get(key, (None, 0))
    if flip:
        h, s, m, total = 3 - h, -s, -m, -total
    if not ns + nm:
        return "unsupported", h, key, root, None
    support = total if h == 1 else -total
    confidence = 1 / (1 + math.exp(-max(-30, min(30, support))))
    if action == "keep" and confidence < a.min_confidence:
        return "cleared", 0, None, None, None
    return action, h, key, root, (s, m, confidence, ns, nm)
