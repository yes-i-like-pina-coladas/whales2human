"""Rebuild the 117 windows with fixed.py. Check each timing cap with a path-length LP."""

import csv
import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

import fixed
import records
import verify_paths061 as physical


@lru_cache(maxsize=None)
def optimize(u, d):
    """u in seconds, d in metres. Maximize L allowing both limiting directions of travel.

    x = incoming signal's range to the hearing point, y to the recorder,
    z = response range to the recorder. Each term is nonnegative. Let a and r be
    maximal projections of the animal's displacement and recorder motion onto the path.
    Infeasibility: find the extra reach needed for a zero-delay trigger instead.
    """
    dt = float(u)
    x, y, z, L, a, r, s = np.eye(7)
    eq = np.array([x - y + z + 1450 * L])
    rhs = [1450 * dt]
    constraints = np.stack([y - x - z - a - r - s, a - 15 * L, r])
    bounds = [d, 0, 15 * abs(dt)]
    positive = [(0, None)]
    opts = dict(A_ub=constraints, b_ub=bounds, A_eq=eq, b_eq=rhs, method="highs")
    fit = linprog(-L, bounds=positive * 6 + [(0, 0)], **opts)
    if fit.success:
        return -fit.fun * 1000
    assert fit.status == 2
    rescue = linprog(s, bounds=positive * 7, **opts)
    assert rescue.success and rescue.fun > 0
    return -1000 * rescue.fun / (1450 - 15)


def edge(heard, reply, d, bonus):
    # Maximize the measured spacing over both rates and errors.
    delta = F(reply - heard, records.S)
    u = bonus + max(
        (delta + e) / k
        for e, k in product([F(15, 1000), F(-15, 1000)], [F(9999, 10000), F(10001, 10000)])
    )
    dist = 1450 * u + 15 * abs(u) + d
    value = 1000 * dist / 1435
    got = optimize(u, d)
    assert abs(got - float(value)) < 1e-7, (u, d, got, float(value))
    return value


def values(a, b, c, d, lag=F(0)):
    # Combine the limiting pulse first, prior to calculating its reaction cap.
    pairs = [(x[k], y[0]) for x, y in [(a, b), (b, a)] for k in (0, 1, -1)]
    if c:
        pairs.extend((max(a[k], b[k]), t) for t in c[:2] for k in (0, 1, -1))
        pairs.extend((z, c[0]) for z in [a[-1], b[-1], b[1]])
    return tuple(edge(i, j, d, lag) for i, j in pairs)


def check(root):
    (p,) = records.inputs(root, {"S19A"})["S19A"]
    tags = records.timelines(p)
    mask = records.wear_times()
    roster = fixed.choose(tags, mask)
    assert len(roster) == 117
    data, _, z = physical.sources(root)
    with (Path(__file__).parent / "causal-path.txt").open() as f:
        lines = list(csv.reader(f, delimiter="\t"))
    assert [r[0] for r in lines[:5]] == ["FIRST", "NEG", "NEG", "LAGS", "WORST"]
    remaining = Counter(tuple(r) for r in lines[5:])
    count = Counter()

    def compare(*r):
        key = tuple(f"{float(t):.6f}" if isinstance(t, F) else str(t) for t in r)
        if remaining[key] != 1:
            raise AssertionError((key, [x for x in remaining if x[:4] == key[:4]][:1]))
        del remaining[key]
        count[key[0]] += 1

    for d in (0, 20, 30):
        tables = defaultdict(list)
        for w in roster:
            c = fixed.label(tags[w.tag], mask, w).c
            a, b = w.a, w.b
            info = values(a.clicks, b.clicks, c.clicks if c else None, d)
            tables[w.kind, "pairs"].append(info[:6])
            phase, active = "NA", "NA"
            if c:
                phase = "after" if c.t > b.t else "before"
                if phase == "before":
                    active = int(c.end >= b.t)
                tables[w.kind, phase].append(info[6:])
            compare(
                "FIRST",
                d,
                w.kind,
                w.tag,
                a.line,
                b.line,
                c.line if c else "NA",
                phase,
                active,
                *info,
                *(["NA"] * (15 - len(info))),
            )
        assert len(tables) == 9
        for (arm, phase), rows in tables.items():
            n = len(rows)
            out = [sum(v < 0 for v in group) for group in zip(*rows)]
            if phase == "pairs":
                out += [sum(max(v[1], v[4]) < 0 for v in rows)]
            compare("NEG", d, arm, phase, n, *out)
            compare(
                "LAGS",
                d,
                arm,
                phase,
                n,
                *(n - sum(v[0] >= t for v in rows) for t in [0, 50, 100, 150, 200, 250]),
            )
        for line, left, right in [(421, 14537, 14546), (558, 15608, 15614), (962, 17431, 17438)]:
            for guard in (0, 1, 10, 30, 60):
                if guard:
                    vals = z["b"][10 * (left - guard) : 10 * (right + guard) + 1]
                    depth = F(float(np.max(vals))) + F("5.76")
                    lag = depth * 2 / 1435
                else:
                    lag = F(0)
                allcases = [
                    values(a, b, c, d, lag) for a, b, c in product(*physical.retain(data, line))
                ]
                compare(
                    "WORST",
                    d,
                    line,
                    guard,
                    len(allcases),
                    *(max(column) for column in zip(*allcases)),
                )
    assert not remaining
    print("All position-free outputs match.", dict(count))
    print("Distinct path optimizations:", optimize.cache_info().currsize)


if __name__ == "__main__":
    check(Path(sys.argv[1]))
