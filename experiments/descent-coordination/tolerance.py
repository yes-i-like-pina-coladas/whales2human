"""Independent combinatorial bound on movement needed to rescue the March cases."""

from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
import sys
import numpy as np
from position import MS, Span, Case, peak, offsets, direct, winning, paths, v
from sequence import moving, union


def minima(cases, region, k):
    """Lower envelope over every possible winning subset and interval choice."""
    alternatives = [
        [(i, s) for s0 in c.windows if (s := region.cut(s0))]
        for i, c in enumerate(cases)
    ]
    differences = {}
    for left, right in combinations(alternatives, 2):
        for (i, s), (j, t) in product(left, right):
            dt = cases[j].start - cases[i].start
            assert dt > 0
            gap = max(0, s.lo - t.hi, t.lo - s.hi)
            differences[(i, s), (j, t)] = gap, Q(gap * v.SEC, dt * MS)
    spans = []
    rates = []
    for group in combinations(alternatives, k):
        for choose in product(*group):
            d = [differences[key] for key in combinations(choose, 2)]
            spans.append(max(g for g, r in d))
            rates.append(max(r for g, r in d))
    if not spans:
        return None
    return min(spans), min(rates)


def rigid_count(cases, region, span):
    """Translate a shared lag by up to half the specified span in each pair."""
    pad = Q(span, 2)
    result = []
    for c in cases:
        choices = [
            Span(w.lo - pad, w.hi + pad, w.left, w.right)
            for s in c.windows
            if (w := s.cut(region))
        ]
        # A merge is necessary to avoid double counting wide windows.
        result.append(c._replace(windows=union(choices)))
    return peak(result, region)


def test_lag(w, o, alternate):
    if alternate and o.line == 136:
        o = o._replace(t=(*o.t[:2], o.t[0] + 29861667 * (v.MS // 100000)))
    a, b = [tuple(2 * (t - c.t[0]) for t in c.t) for c in (w, o)]
    d = 2 * (o.t[0] - w.t[0])
    spans = winning(a, b)
    count = 0
    for s in spans:
        for t in (s.lo, s.hi, Q(s.lo + s.hi, 2)):
            if not 0 < abs(t) < 150 * MS:
                assert not s.has(t)
                continue
            rank = direct(w, o, t)
            assert bool(rank and 10 * rank[0] < rank[1]) == s.has(t), (
                w.line,
                s,
                t,
                rank,
            )
            count += 1
    # Ignore all intervals and build another set by testing each 50 us sample.
    x, y = [np.array(p, dtype=float) / (1000 * MS) for p in (a, b)]
    z, win = paths.allowed(x, y, d / (1000 * MS))
    indices = np.rint((z[win] - d / (1000 * MS)) * 20000).astype(int)
    return Case(w.line, None, w.t[0], [s.move(-d) for s in spans], []), indices, count


def describe(cases, indices, D, r):
    region = offsets(D, r)
    n = len(cases)
    target = 1 + n // 2
    exact = peak(cases, region)
    grid = np.zeros(12001, dtype=int)
    for ks in indices:
        use = [k for k in ks if region.has(int(k) * (MS // 20))]
        grid[np.array(use, dtype=int) + 6000] += 1
    assert max(grid) == exact
    prefix = [D, r, exact, int(max(grid))]
    best = minima(cases, region, target)
    if best is None:
        assert sum(peak([c], region) for c in cases) < target
        print(*prefix, "infeasible")
        return
    span, rate = best
    # A nanosecond or nanosecond per second on each side.
    delta = Q(1, 10**6)
    if span > 0:
        assert rigid_count(cases, region, max(0, span - delta * MS)) < target
    if rate > 0:
        assert moving(cases, region, max(0, rate - delta)) < target
    assert rigid_count(cases, region, span + delta * MS) >= target
    assert moving(cases, region, rate + delta) >= target
    print(
        *prefix,
        "%.7f %.7f %.7f" % (span / MS, span / (2 * MS), rate),
        rigid_count(cases, region, span) >= target,
        moving(cases, region, rate) >= target,
    )


def main(folder):
    source = folder / "S19A/dswp-2014-2016-retagged-maor-2025.csv"
    data, down = v.load(
        source, Path(__file__).resolve().parents[1] / "behaviour-labels/bouts.csv"
    )
    for tag, lines, alt in [
        ("061b", [137, 143], False),
        ("090a", [2269, 2270, 2273, 2275, 2276, 2278], False),
        ("061b", [137, 143], True),
    ]:
        cases, indices, counts = zip(
            *(
                test_lag(w, o, alt)
                for w, o in v.roster(data[tag], down[tag])
                if w.line in lines
            )
        )
        assert lines == [c.line for c in cases]
        print("tag", tag, "changed annotation", alt, "exact point checks", sum(counts))
        print(
            "D r | stationary maximum, independent grid | span ms, half span ms, rate ms/s | span, rate attained"
        )
        for D, r in [*product((10, 20, None), (None, 0)), (None, 5)]:
            describe(cases, indices, D, r)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
