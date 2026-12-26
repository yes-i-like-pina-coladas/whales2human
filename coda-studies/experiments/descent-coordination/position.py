"""Counterfactual propagation. Enumerate the continuous set of winning lags.

The lag z measures B minus A at an unspecified receiver, in half CSV ticks.
Assume straight paths and unchanged individual rhythms. See position-plan.md.
"""

from bisect import bisect_right
from collections import defaultdict, namedtuple
from fractions import Fraction as Q
from itertools import pairwise
from pathlib import Path
import math
import sys

import numpy as np
import paths
import verify as v

MS = 2 * v.MS
STEP = MS // 4
W = 50 * MS
FAR = 300 * MS  # Larger than any shift between two admissible lags.


class Span(namedtuple("Base", "lo hi left right", defaults=[True, True])):
    """Nonempty interval, with explicit membership of each edge."""

    def has(self, x):
        return (x > self.lo or (x == self.lo and self.left)) and (
            x < self.hi or (x == self.hi and self.right)
        )

    def move(self, n):
        return Span(self.lo + n, self.hi + n, self.left, self.right)

    def cut(self, other):
        a, b = max(self.lo, other.lo), min(self.hi, other.hi)
        if a > b:
            return None
        left = self.has(a) and other.has(a)
        right = self.has(b) and other.has(b)
        if a < b or left:
            return Span(a, b, left, right)
        return None


def push(out, item):
    """Join consecutive disjoint pieces only if the connecting point exists."""
    if out and out[-1].hi == item.lo and (out[-1].right or item.left):
        prev = out.pop()
        out.append(Span(prev.lo, item.hi, prev.left, item.right))
    else:
        out.append(item)


def add(events, s, j):
    if s is None:
        return
    # Update at the point, then immediately to its right.
    events[s.lo][j + (0 if s.left else 2)] += 1
    events[s.hi][j + (2 if s.right else 0)] -= 1


def sweep(events):
    n = k = 0
    prev = None
    for x, (a, b, c, d) in sorted(events.items()):
        if n:
            yield Span(prev, x, False, False), n, k
        n += a
        k += b
        if n:
            yield Span(x, x), n, k
        n += c
        k += d
        assert 0 <= k <= n
        prev = x
    assert n == k == 0


def affine(a, b, z):
    """Slope and intercept on the cell containing z, or None if ineligible."""
    if min(a[-1], b[-1] + z) - max(0, z) < 100 * MS:
        return None
    if any(abs(x - y - z) <= 2 * MS for x in a for y in b):
        return None
    lines = []
    for nodes, queries, sign in ((a, b, 1), (b, a, -1)):
        terms = []
        for t in queries:
            i = bisect_right(nodes, t + sign * z)
            if 0 < i < len(nodes):
                x, y = nodes[i - 1 : i + 1]
                width = y - x
                numer = 2 * t - x - y
                branch = 1 if numer + 2 * sign * z >= 0 else -1
                terms.append(
                    (Q(-2 * sign * branch, width), Q(width - branch * numer, width))
                )
        if terms:
            lines.append([sum(k) / len(terms) for k in zip(*terms)])
    if lines:
        return tuple(sum(k) / len(lines) for k in zip(*lines))


def cells(a, b, region):
    # All data coordinates are doubled integers. Each midpoint is exact.
    assert all(x % 2 == 0 for x in a + b)
    knots = {region.lo, region.hi, 100 * MS - b[-1], a[-1] - 100 * MS}
    knots.update(x - y + e for x in a for y in b for e in (-2 * MS, 0, 2 * MS))
    knots.update((x + y) // 2 - t for x, y in pairwise(a) for t in b)
    knots.update(t - (x + y) // 2 for x, y in pairwise(b) for t in a)
    edges = sorted(t for t in knots if region.lo <= t <= region.hi)
    pieces = []
    for i, x in enumerate(edges):
        sub = []
        if i:
            sub.append(Span(edges[i - 1], x, False, False))
        if region.has(x):
            sub.append(Span(x, x))
        for interval in sub:
            z = Q(interval.lo + interval.hi, 2)
            line = affine(a, b, z)
            if line is None:
                continue
            if (
                pieces
                and pieces[-1][1] == line
                and pieces[-1][0].hi == interval.lo
                and (pieces[-1][0].right or interval.left)
            ):
                prev, _ = pieces.pop()
                interval = Span(prev.lo, interval.hi, prev.left, interval.right)
            pieces.append((interval, line))
    return pieces


def above(s, m, b):
    """Subset of s on which m*x + b is strictly greater than tolerance."""
    if not m:
        return s if b > v.TOL else None
    root = (v.TOL - b) / m
    if m > 0:
        return s.cut(Span(root, FAR, False, True)) if root < FAR else None
    return s.cut(Span(-FAR, root, True, False)) if root > -FAR else None


def winning(a, b):
    """All allowed z where fewer than a tenth of the grid score higher."""
    assert min(len(a), len(b)) >= 3 and a[0] == b[0] == 0
    if len(a) == len(b) and all(
        abs((q - p) - (y - x)) <= 10 * MS
        for (p, q), (x, y) in zip(pairwise(a), pairwise(b))
    ):
        return []
    out = []
    for j in range(-3, 3):
        zone = Span(j * W, (j + 1) * W, j > 0, j < -1)
        pieces = cells(a, b, zone)
        for actual, (m, c) in pieces:
            events = defaultdict(lambda: [0] * 4)
            for alt, (p, q) in pieces:
                # The alternative z+h must lie in the same signed bin as z.
                low = -((actual.hi - alt.lo) // STEP)
                high = (alt.hi - actual.lo) // STEP
                for i in range(low, high + 1):
                    h = i * STEP
                    if both := actual.cut(alt.move(-h)):
                        add(events, both, 0)
                        add(events, above(both, p - m, q + p * h - c), 1)
            for interval, n, k in sweep(events):
                assert n <= 200 and k < n
                if n >= 25 and k * 10 < n:
                    push(out, interval)
    return out


def offsets(D, r):
    limit = FAR if D is None else Q(2 * D * 1000 * MS, 1450)
    return Span(-limit, limit if r is None else min(limit, Q(2 * r * 1000 * MS, 1450)))


def peak(group, region):
    events = defaultdict(lambda: [0] * 4)
    for case in group:
        for s in case.windows:
            add(events, s.cut(region), 0)
    return max((n for _, n, _ in sweep(events)), default=0)


def dist(windows, r):
    candidates = [
        max(0, s.lo, -s.hi) for w in windows if (s := w.cut(offsets(None, r)))
    ]
    return min(candidates, default=math.inf)


def controls(a, b, d):
    for k in range(-199, 200):
        trial = d + k * STEP
        if d * trial > 0 and abs(d) // W == abs(trial) // W and affine(a, b, trial):
            yield trial


def direct(w, o, z):
    """Recalculate the entire rank using the two-CSV verifier."""
    shift = Q(z, 2) + w.t[0] - o.t[0]
    moved = o._replace(t=tuple(x + shift for x in o.t))
    if not v.allowed(w, moved, [w], 0, 0):
        return None
    return v.rank(w, moved, [w])


def check(w, o, a, b, d, spans):
    # Independent 50-microsecond enumeration from the reciprocal-pair test.
    z, hits = paths.allowed(
        np.array(a, dtype=float) / (1000 * MS),
        np.array(b, dtype=float) / (1000 * MS),
        d / (1000 * MS),
    )
    mask = np.zeros(len(z), bool)
    units = np.rint((z - d / (1000 * MS)) * 20000).astype(int)
    # searchsorted on exact integer tick positions to honor closed edges
    grid = [d + int(j) * (MS // 20) for j in units]
    for s in spans:
        left = bisect_right(grid, s.lo)
        if left and grid[left - 1] == s.lo and s.left:
            left -= 1
        right = bisect_right(grid, s.hi)
        if right and grid[right - 1] == s.hi and not s.right:
            right -= 1
        mask[left:right] = True
    assert np.array_equal(mask, hits), (w.line, len(z), z[mask != hits][:5])
    # Exact check at d, the two edges and a point inside the closest win.
    closest = min(spans, key=lambda s: max(s.lo - d, d - s.hi, 0))
    for t in {d, closest.lo, closest.hi, Q(closest.lo + closest.hi, 2)}:
        if not 0 < abs(t) < 3 * W:
            continue
        result = direct(w, o, t)
        assert any(s.has(t) for s in spans) == bool(
            result and result[0] * 10 < result[1]
        ), (w.line, t, result)
    return len(z)


Case = namedtuple("Case", "line signature start windows controls")


def collect(folder):
    source = folder / "S19A/dswp-2014-2016-retagged-maor-2025.csv"
    data, down = v.load(
        source, Path(__file__).resolve().parents[1] / "behaviour-labels/bouts.csv"
    )
    meta = dict(
        enumerate(
            v.rows(
                source,
                "17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856",
            ),
            2,
        )
    )
    changes = []
    groups = []
    count = 0
    print(
        "wearer other | original rank, pair-only rank | number of winning intervals | closest s in ms, advance only in ms (infima)"
    )
    for tag in v.TAGS:
        wear = [c for c in data[tag] if c.wearer]
        for w, o in v.roster(data[tag], down[tag]):
            a, b = [tuple(2 * (x - c.t[0]) for x in c.t) for c in (w, o)]
            d = 2 * (o.t[0] - w.t[0])
            base = v.rank(w, o, [p for p in wear if abs(p.t[0] - o.t[0]) < 10 * v.SEC])
            new = direct(w, o, d)
            if new != base:
                changes.append(w.line)
            spans = winning(a, b)
            count += check(w, o, a, b, d, spans)
            windows = [s.move(-d) for s in spans]
            grid = list(controls(a, b, d))
            assert len(grid) == new[1] and any(s.has(0) for s in windows) == (
                10 * new[0] < new[1]
            )
            print(
                w.line,
                o.line,
                "%d/%d" % base,
                "%d/%d" % new,
                len(windows),
                *(round(float(dist(windows, r) / MS), 6) for r in (None, 0)),
                flush=True,
            )
            x, y = meta[w.line], meta[o.line]
            key = tag, x["REC"], x["Whale"], y["Whale"]
            if not (all(key) and key[1] == y["REC"] and key[2] != key[3]):
                key = None
            c = Case(w.line, key, w.t[0], windows, [t - d for t in grid])
            if not (
                key
                and groups
                and key == groups[-1][-1].signature
                and c.start - groups[-1][-1].start <= 5 * v.SEC
            ):
                groups.append([])
            groups[-1].append(c)
    print("changed ranks at T", changes, "50 us eligible comparisons", count)
    print(
        "constant-shift groups",
        len(groups),
        "multiples",
        [[c.line for c in g] for g in groups if len(g) > 1],
    )
    return groups


def summarize(groups):
    cases = [c for g in groups for c in g]
    assert len(cases) == 42
    print(
        "r D | individual maximum, expected after same optimization under uniform placement, common-shift maximum"
    )
    for r in [None, 0, 5, 10]:
        for D in [0, 1, 2, 5, 10, 20, 50, 100, None]:
            search = offsets(D, r)
            actual = sum(peak([c], search) for c in cases)
            shared = sum(peak(g, search) for g in groups)
            null = 0
            for c in cases:
                n = sum(
                    any(w.cut(search.move(z)) for w in c.windows) for z in c.controls
                )
                null += Q(n, len(c.controls))
            print(r, D, actual, round(float(null), 4), shared)
        least = sorted(dist(c.windows, r) for c in cases)[21]
        if least == math.inf:
            print("majority infeasible", r)
            continue
        meters = Q(least * 1450, 2 * 1000 * MS)
        n = sum(peak([c], offsets(meters, r)) for c in cases)
        high = sum(peak([c], offsets(meters + Q(1, 10**6), r)) for c in cases)
        print(
            "infimum D for 22",
            r,
            round(float(meters), 9),
            "at bound",
            n,
            "one micrometer above",
            high,
        )
        assert n <= high and high >= 22


if __name__ == "__main__":
    summarize(collect(Path(sys.argv[1])))
