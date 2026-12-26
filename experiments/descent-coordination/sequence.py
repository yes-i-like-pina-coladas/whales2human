"""Could the two- and six-pair sequences fit one steady relative delay?"""

from fractions import Fraction as Q
from pathlib import Path
import sys
import numpy as np
from position import MS, Span, Case, peak, offsets, controls, winning, v


def union(intervals):
    out = []
    for s in sorted(intervals, key=lambda s: (s.lo, not s.left, s.hi)):
        if (
            not out
            or out[-1].hi < s.lo
            or (out[-1].hi == s.lo and not (out[-1].right or s.left))
        ):
            out.append(s)
            continue
        a = out.pop()
        hi = max(a.hi, s.hi)
        out.append(Span(a.lo, hi, a.left, a.has(hi) or s.has(hi)))
    return out


def moving(cases, region, rate):
    """Sets of allowed s reaching at least k wins in a prefix."""
    prior = cases[0].start
    reach = [[region]]
    for c in cases:
        step = (c.start - prior) * rate * MS / v.SEC
        prior = c.start
        advanced = [
            union(
                Span(s.lo - step, s.hi + step, s.left, s.right).cut(region) for s in row
            )
            for row in reach
        ]
        next_rows = [advanced[0]]
        for k, ranges in enumerate(advanced):
            hit = [q for s in ranges for w in c.windows if (q := s.cut(w))]
            stay = advanced[k + 1] if k + 1 < len(advanced) else []
            next_rows.append(union(hit + stay))
        reach = next_rows
    return max(i for i, row in enumerate(reach) if row)


def constant_null(cases, bounds, generator):
    """Compress coordinates exactly. Even integers mark endpoints and odd integers gaps."""
    n = 10000
    bank = [[[s.move(-d) for s in c.windows] for d in c.controls] for c in cases]
    coords = {t for rows in bank for row in rows for s in row for t in (s.lo, s.hi)}
    coords.update(t for b in bounds for t in (b.lo, b.hi))
    ranks = {x: 2 * i for i, x in enumerate(sorted(coords))}
    ix = [generator.integers(len(c.controls), size=n) for c in cases]

    def ends(s):
        return ranks[s.lo] + int(not s.left), ranks[s.hi] - int(not s.right)

    coded = [
        np.array([[ends(s) for s in row] for row in rows])[idn]
        for rows, idn in zip(bank, ix)
    ]
    intervals = np.concatenate(coded, axis=1)
    for region in bounds:
        left, right = ends(region)
        lo = np.maximum(intervals[..., 0], left)
        hi = np.minimum(intervals[..., 1], right)
        # At coincident coordinates apply ends at hi+1 before new starts.
        events = np.concatenate(
            [np.where(lo <= hi, 2 * lo + 1, -1), np.where(lo <= hi, 2 * (hi + 1), -1)],
            axis=1,
        )
        events.sort(axis=1)
        delta = np.where(events == -1, 0, 2 * (events % 2) - 1)
        counts = delta.cumsum(axis=1).max(axis=1)
        assert np.all((0 <= counts) & (counts <= len(cases)))
        for j in range(25):
            shifted = [
                c._replace(windows=rows[draws[j]])
                for c, rows, draws in zip(cases, bank, ix)
            ]
            assert peak(shifted, region) == counts[j]
        yield counts


def label(s):
    return "%s%.6f,%.6f%s" % (
        "[" if s.left else "(",
        float(s.lo / MS),
        float(s.hi / MS),
        "]" if s.right else ")",
    )


def audit(cases, generator):
    choices = [(D, r) for D in (10, 20, None) for r in (None, 0)]
    regions = [offsets(D, r) for D, r in choices]
    print("line, elapsed s, controls, signed s in ms (edges rounded)")
    for c in cases:
        print(
            c.line,
            round((c.start - cases[0].start) / v.SEC, 6),
            len(c.controls),
            *(label(s) for s in c.windows),
        )
    print(
        "D r | max stationary | null distribution 0..n, >=observed, majority | maxima with drift 1.5, 6, 12 ms/s"
    )
    for (D, r), region, draws in zip(
        choices, regions, constant_null(cases, regions, generator), strict=True
    ):
        n = peak(cases, region)
        dynamic = [moving(cases, region, Q(k, 2)) for k in (0, 3, 12, 24)]
        assert dynamic[0] == n and sorted(dynamic) == dynamic
        print(
            D,
            r,
            n,
            np.bincount(draws, minlength=len(cases) + 1).tolist(),
            int(sum(draws >= n)),
            int(sum(2 * draws > len(cases))),
            dynamic[1:],
        )


def select(folder):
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
    rng = np.random.default_rng(251241)
    for tag, lines, alt in [
        ("061b", [137, 143], False),
        ("090a", [2269, 2270, 2273, 2275, 2276, 2278], False),
        ("061b", [137, 143], True),
    ]:
        cases = []
        for w, o in v.roster(data[tag], down[tag]):
            if w.line not in lines:
                continue
            x, y = meta[w.line], meta[o.line]
            key = x["REC"], x["Whale"], y["Whale"]
            assert all(key) and key[0] == y["REC"] and key[1] != key[2]
            a, b = [tuple(2 * (t - c.t[0]) for t in c.t) for c in (w, o)]
            if o.line == 136 and alt:
                b = (*b[:2], 29861667 * (MS // 100000))
            d = 2 * (o.t[0] - w.t[0])
            wins = [s.move(-d) for s in winning(a, b)]
            grid = [t - d for t in controls(a, b, d)]
            assert len(grid) >= 25 and 0 in grid
            cases.append(Case(w.line, key, w.t[0], wins, grid))
        assert (
            lines == [c.line for c in cases] and len({c.signature for c in cases}) == 1
        )
        print("tag", tag, "changed annotation", alt)
        audit(cases, rng)


if __name__ == "__main__":
    select(Path(sys.argv[1]))
