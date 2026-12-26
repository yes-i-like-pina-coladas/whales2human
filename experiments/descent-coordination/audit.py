"""Independent arithmetic and signal checks on the same inputs.

Rebuild selection on 10 femtosecond ticks. Use a scalar grid scan, direct integration
of wrapped intervals and different root solver. Compare only after scoring.
"""

import csv
from collections import defaultdict, Counter
from decimal import Decimal
from dataclasses import dataclass
from fractions import Fraction
from itertools import product, accumulate
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import brentq

T = 10**14
MS = T // 1000
BIN = 50 * MS
STEP = MS // 4
HERE = Path(__file__).resolve().parent
TAGS = "061b 078a 085a 090a 091a 097a 100b 103a 106a 114b 115b 119a 133a 134a".split()


def ticks(x):
    return round(Decimal(x or "0") * T)


@dataclass
class Entry:
    line: int
    tag: str
    role: bool
    clock: tuple
    count: int
    phase: str

    @property
    def a(self):
        return self.clock[0]

    @property
    def b(self):
        return self.clock[-1]

    @property
    def gaps(self):
        return tuple(v - u for u, v in zip(self.clock, self.clock[1:]))


def rebuild(folder):
    bouts = defaultdict(list)
    with open(HERE.parent / "behaviour-labels" / "bouts.csv") as f:
        for r in csv.DictReader(f):
            bouts[r["tag"][-4:]].append(
                (int(r["start_s"]) * T, int(r["end_s"]) * T, r["phase"])
            )
    data = defaultdict(list)
    with open(
        folder / "S19A" / "dswp-2014-2016-retagged-maor-2025.csv", encoding="utf-8-sig"
    ) as f:
        for line, r in enumerate(csv.DictReader(f), 2):
            tag = r["Tag"][-4:]
            if tag not in TAGS or not r["Focal"].strip():
                continue
            start = ticks(r["TsTo"])
            n = int(float(r["nClicks"]))
            times = [start]
            for i in range(1, min(41, n)):
                dt = ticks(r["ICI" + str(i)])
                if dt <= 0:
                    break
                times.append(dt)
            phase = next((k for a, b, k in bouts[tag] if a <= start < b), "unknown")
            data[tag].append(
                Entry(
                    line,
                    tag,
                    int(float(r["Focal"])) == 1,
                    tuple(accumulate(times)),
                    n,
                    phase,
                )
            )
    return dict(data)


def shape(a, b, extra=0):
    return (
        a.count == b.count
        and len(a.clock) == len(b.clock)
        and all(abs(x - y) <= 10 * MS + extra for x, y in zip(a.gaps, b.gaps))
    )


def collision(a, b, d, width):
    return any(abs(x - y - d) <= width for x in a.clock for y in b.clock)


def group(data):
    allgroups = []
    for tag in TAGS:
        blocks = []
        wearer = [c for c in data[tag] if c.role]
        edge = -(10**30)
        for c in sorted(data[tag], key=lambda q: q.a):
            if not c.role and any(
                (abs(x.a - c.a) <= 2 * T and shape(x, c))
                or (x.a <= c.b + MS and c.a <= x.b + MS and collision(x, c, 0, MS))
                for x in wearer
            ):
                continue
            if c.a - edge > 30 * T:
                blocks.append([])
            edge = max(edge, c.b)
            blocks[-1].append(c)
        for block in blocks:
            roles = Counter(x.role for x in block)
            if (
                roles[False] >= 2
                and roles[True] >= 2
                and max(x.b for x in block) - block[0].a >= 25 * T
            ):
                allgroups.append(block)
    return allgroups


def spans(u, v, lo, hi):
    return max(0, min(v, hi) - max(u, lo))


def integrals(groups):
    history = defaultdict(lambda: np.zeros(3, dtype=np.int64))
    pairs = []
    for g in groups:
        a = g[0].a
        b = max(q.b for q in g)
        duration = b - a
        for w, o in product([x for x in g if x.role], [x for x in g if not x.role]):
            key = (w.tag, w.phase)
            s = w.a - 150 * MS
            e = w.a + 150 * MS
            found = int(s < o.a < e)
            if found:
                pairs.append((w, o))
            # Directly split the jittered nonwearer interval at the start/end
            # instead of wrapping the target windows.
            rigid = 0
            for x, y in ((o.a - 10 * T, o.a - 2 * T), (o.a + 2 * T, o.a + 10 * T)):
                x = (x - a) % duration + a
                y = x + 8 * T
                rigid += spans(x, min(y, b), s, e)
                if y > b:
                    rigid += spans(a, a + y - b, s, e)
            # Absolute clock cells with ten origins have the same left edges
            # as the ten consecutive decisecond ticks at or before o.
            edge = (o.a // (T // 10)) * (T // 10)
            block = sum(
                spans(k, k + T, s, e)
                for k in range(edge - 9 * T // 10, edge + 1, T // 10)
            )
            history[key] += np.array([found, rigid, block], dtype=np.int64)
    bydate = defaultdict(lambda: np.zeros((2, 3)))
    for (tag, phase), cell in history.items():
        if phase != "unknown":
            bydate[tag][int(phase != "descent")] += cell / [1, 16 * T, 10 * T]
    tot = sum(history.values())
    print(
        "tick count and exposures",
        int(tot[0]),
        str(Fraction(int(tot[1]), 16 * T)),
        str(Fraction(int(tot[2]), 10 * T)),
    )
    print("joint support, cohort and log-root solution")
    solutions = []
    for j in [1, 2]:
        selected = [v for tag, v in bydate.items() if min(v[:, j]) > 0]

        def score(logr):
            return sum(
                x[0, 0] - x[:, 0].sum() / (1 + np.exp(-logr) * x[1, j] / x[0, j])
                for x in selected
            )

        value = np.exp(brentq(score, -20, 20))
        print(
            len(selected),
            np.array(selected).sum(axis=0)[:, [0, j]].round(6).tolist(),
            round(value, 9),
        )
        solutions.append(value)
    return pairs, solutions


def interior(a, b):
    # Collect fractions by nesting each query in its unique gap.
    z = []
    for low, high in zip(a, a[1:]):
        z.extend(2 * min(x - low, high - x) / (high - low) for x in b if low < x < high)
    return sum(z) / len(z) if z else None


def scalar(w, o, neighbors):
    out = {}
    original = o.a - w.a
    for j in range(-200, 201):
        d = j * STEP
        t = original + d
        if original * t <= 0 or abs(original) // BIN != abs(t) // BIN:
            continue
        if min(w.b, o.b + d) - max(w.a, o.a + d) < 100 * MS or collision(
            w, o, d, 2 * MS
        ):
            continue
        if any(
            collision(v, o, d, MS) or (abs(v.a - o.a - d) <= 2 * T and shape(v, o))
            for v in neighbors
        ):
            continue
        shifted = tuple(t + d for t in o.clock)
        terms = [
            x
            for x in (interior(w.clock, shifted), interior(shifted, w.clock))
            if x is not None
        ]
        if terms:
            out[d] = sum(terms) / len(terms)
    assert 0 in out and len(out) >= 25
    return out


def envelope(x, y, d, e):
    """Bounds by monotonicity of the fractional position, rational arithmetic.

    Extreme fractional positions within a gap occur when the query moves
    one way and BOTH fixed gap ends move the other way.
    """
    estimates = []
    for a, b in [(x, tuple(v + d for v in y)), (tuple(v + d for v in y), x)]:
        each = []
        for i, j in zip(a, a[1:]):
            for v in b:
                if i < v < j:
                    off = abs(2 * v - i - j)
                    lo = max(0, j - i - off - 4 * e)
                    hi = j - i - max(0, off - 4 * e)
                    each.append((Fraction(lo, j - i), Fraction(hi, j - i)))
        if each:
            estimates.append(tuple(sum(q) / len(each) for q in zip(*each)))
    if not estimates:
        return None
    return tuple(sum(q) / len(estimates) for q in zip(*estimates))


def independent_bound(w, o, neighbors, e):
    """A weaker certificate needing no shared-numerator optimization."""
    if min(*w.gaps, *o.gaps) <= 2 * e:
        return 0
    base = o.a - w.a
    high = envelope(w.clock, o.clock, 0, e)[1]
    result = []
    for i in (-3, -2, -1, 0, 1, 2):
        a, b = i * BIN, (i + 1) * BIN
        left, right = max(a, base - 2 * e), min(b, base + 2 * e)
        if right < left:
            continue
        better = 0
        for k in range(-199, 200):
            d = k * STEP
            if not d or left + d <= a or right + d >= b:
                continue
            if min(w.b, o.b + d) - max(w.a, o.a + d) <= 100 * MS + 2 * e or collision(
                w, o, d, 2 * MS + 2 * e
            ):
                continue
            if any(
                collision(v, o, d, MS + 2 * e)
                or (
                    abs(v.a - o.a) > 2 * T - 2 * e
                    and abs(v.a - o.a - d) <= 2 * T + 2 * e
                    and shape(v, o, 4 * e)
                )
                for v in neighbors
            ):
                continue
            bounds = envelope(w.clock, o.clock, d, e)
            if bounds and bounds[0] - high > Fraction(1, 10_000_000):
                better += 1
        result.append(better)
    return min(result)


def score(pairs, data):
    hits = Counter()
    exp = defaultdict(float)
    census = {}
    certified = Counter()
    for w, o in pairs:
        if w.phase == "unknown":
            continue
        neighbors = [
            q
            for q in data[w.tag]
            if q.role and q.a <= o.b + 3 * T and q.b >= o.a - 3 * T
        ]
        z = scalar(w, o, neighbors)
        ordered = sorted(z.values(), reverse=True)
        passed = sum(x > z[0] + 1e-10 for x in ordered) * 10 < len(z)
        cls = "down" if w.phase == "descent" else "other"
        hits[cls] += passed
        exp[cls] += sum(
            10 * sum(x > y + 1e-10 for x in ordered) < len(z) for y in ordered
        ) / len(z)
        census[w.line, o.line] = z
        if cls == "down":
            for ms in (1, 2):
                count = independent_bound(w, o, neighbors, ms * MS)
                certified[ms] += count >= 20
    print(
        "scalar top tenth",
        dict(hits),
        "expected",
        {k: round(v, 5) for k, v in exp.items()},
    )
    print("independent rational envelope, certain misses by ms", dict(certified))
    return census


def main(root):
    from records import check

    check(root)
    data = rebuild(root)
    gs = group(data)
    print("alternate group reconstruction", len(gs), sum(map(len, gs)))
    pp, solutions = integrals(gs)
    print("stage counts", dict(sorted(Counter(w.phase for w, o in pp).items())))
    census = score(pp, data)
    from records import Stages, roster, pairs, calls
    from onset import row_data, by_date, fit
    from geometry import assemble

    st, by = Stages(), calls(root)
    rows = row_data(roster(by), st)
    assert len(pp) == 116 and set((w.line, o.line) for w, o in pp) == set(
        (w.line, o.line) for s, w, o in pairs(roster(by))
    )
    for v, ctrl in zip(solutions, ["published", "block1"]):
        assert abs(v - fit(list(by_date(rows, ctrl).values()))) < 1e-7
    ps = assemble(by, st)
    assert len(ps) == len(census) == 114
    maxerr = 0
    for p in ps:
        z = census[p.w.line, p.o.line]
        ix = np.rint((p.offsets - p.offsets[p.actual]) * T).astype(int)
        assert sorted(z) == ix.tolist()
        maxerr = max(maxerr, np.max(abs(p.scores - np.array([z[i] for i in ix]))))
    print(
        "all pair IDs, date ratios, grid points and midpoint scores agree",
        len(ps),
        sum(len(z) for z in census.values()),
        "maximum error",
        f"{maxerr:.3g}",
    )
    assert maxerr < 1e-7


if __name__ == "__main__":
    main(Path(sys.argv[1]))
