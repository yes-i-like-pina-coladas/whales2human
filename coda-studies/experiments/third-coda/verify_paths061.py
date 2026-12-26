"""Independent check of paths061.txt. No study imports. Run with input root."""

import csv
import hashlib
import itertools
import math
import sys
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from scipy.io import loadmat
from scipy.optimize import linear_sum_assignment, linprog

HERE = Path(__file__).parent
ROWS = {
    418: (423, 421),
    558: (560, 558),
    576: (580, None),
    752: (756, None),
    823: (826, None),
    830: (832, None),
    962: (964, 962),
}
S = 10**16
SPEED = 1435


def checked(path, digest):
    with path.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != digest:
            raise ValueError(f"{path.name}: incorrect digest")
    return path


def sources(root):
    p = {}
    for name, pin in [
        ("b", "3d3e087e4a81676b1d643f9f92687da0fd6879458521642f6cadafb7111f8861"),
        ("c", "be609b63d2a8ba9a4d7e23b41a7eacd070009fd6d3e4eaf0a24536f62df9caa2"),
    ]:
        path = checked(root / "S06" / f"sw15_061{name}prh10.mat", pin)
        variables = loadmat(path, squeeze_me=True, variable_names=["fs", "p"])
        assert variables["fs"] == 10
        p[name] = variables["p"].astype(float)
    wear = {}
    mask = checked(
        HERE.parent / "behaviour-labels" / "deployments.csv",
        "a0b497060102af95b64392ffe0b38e2e4267d6804df58b6800853fcb45f6a4ee",
    )
    with mask.open() as f:
        for r in csv.DictReader(f):
            if r["tag"].startswith("sw15_061"):
                wear[r["tag"][-1]] = range(int(r["on_whale_s"]), int(r["off_whale_s"]))
    marks = {}
    path = checked(
        root / "S19A" / "dswp-2014-2016-retagged-maor-2025.csv",
        "17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856",
    )
    with path.open(encoding="utf-8-sig") as f:
        for line, r in enumerate(csv.DictReader(f), 2):
            if r["Tag"][-4:] != "061b":
                continue
            t = F(r["TsTo"]) * S
            n = int(F(r["nClicks"]))
            clicks = []
            for j in range(n):
                if j:
                    d = F(r[f"ICI{j}"] or 0)
                    if d <= 0:
                        break
                    t += d * S
                assert t.denominator == 1
                clicks.append(int(t))
            if any(start <= line <= end for start, (end, _) in ROWS.items()):
                assert len(clicks) == n
            marks[line] = clicks
    return marks, wear, p


def retain(data, key):
    # Independently decide if each mark has any cross-row neighbour.
    for j in range(key, key + 3):
        marked = []
        for t in data[j]:
            if any(abs(u - t) * 100 <= S for k in data if k != j for u in data[k]):
                marked.append([t, None])
            else:
                marked.append([t])
        outcomes = [tuple(t for t in x if t is not None) for x in itertools.product(*marked)]
        assert all(len(tr) >= 3 for tr in outcomes)
        yield outcomes


def elapsed(late, early):
    # Seconds. Try each endpoint of the unfavorable correction and rate.
    r = F(late - early, S)
    return min(
        (r + d) / rate
        for rate in [F(9999, 10000), F(10001, 10000)]
        for d in (F(15, 1000), F(-15, 1000))
    )


def bound(x, y, u, v):
    # Earliest actual time of the later event relative to the earlier one.
    # u,v are displacements from the marked arrival, containing both endpoints.
    delta = elapsed(x, y)
    return min(delta + a - b for a in u for b in v)


def verify_margins(a, b, c, lag):
    # Work in seconds. C emits at most one local + one reflected delay early.
    # The moving ear can receive later than the mark by one local 20 m step.
    own = (-lag - F(10, SPEED), 0)
    ear = (-lag - F(20, SPEED), F(20, SPEED))
    values = []
    for i in [0, 1]:
        values.append(min(bound(c[i], z[0], own, ear) for z in [a, b]))
        values.extend(bound(z[-1], c[i], ear, own) for z in [a, b])
    values += [bound(b[1], c[0], ear, own), bound(c[1], b[1], own, ear)]
    # For every train allow a different path for every mark.
    direct = (-lag, 0)
    values += [min(bound(x[-1], y[0], direct, direct) for x in (a, b, c) for y in (a, b, c))]
    return np.array([float(v * 1000) for v in values])


def assignment(x, y, lag):
    # Any possible credit scores one. Maximize the sum without sorting.
    W = np.array([[elapsed(max(i, j), min(i, j)) <= lag for j in y] for i in x], dtype=int)
    i, j = linear_sum_assignment(W, maximize=True)
    total = int(W[i, j].sum())
    return total, min(len(x), len(y)) - total


def direct(p, q):
    # Minimize delay-c minus delay-b. Offset and time of production are unrestricted.
    # Allow either sign of vertical line of sight. Variables in metres and seconds.
    # First signal Q from c and second signal C from b.
    # q_source, c_source, Q->b receiver, C->c receiver, Qb,Qc,Cb,Cc,eb,ec,emissions,Ib,Ic
    y, x, b, c, qb, qc, cb, cc, eb, ec, dt, ib, ic = np.eye(13)
    bds = [
        (q[0] - 10, q[1] + 10),
        (p[0] - 10, p[1] + 10),
        p,
        q,
        (0, None),
        (0, 10 / SPEED),
        (0, 10 / SPEED),
        (0, None),
        (-0.015, 0.015),
        (-0.015, 0.015),
        (None, None),
        (None, None),
        (None, None),
    ]
    A = np.array([y - b - 1550 * qb, b - y - 1550 * qb, x - c - 1550 * cc, c - x - 1550 * cc])
    M = np.array([ib - dt - cb + qb - eb, ic - dt - cc + qc - ec])
    res = linprog(
        ic - ib, A_ub=A, b_ub=np.zeros(4), A_eq=M, b_eq=np.zeros(2), bounds=bds, method="highs"
    )
    assert res.success
    return res.fun * 1000


def verify(root):
    marks, wear, p = sources(root)
    with (HERE / "paths061.txt").open() as f:
        lines = list(csv.reader(f, delimiter="\t"))
    header = {r[0]: r[1:] for r in lines[:4]}
    pending = Counter(tuple(r) for r in lines[4:])
    counts = Counter()

    def match(kind, *args):
        r = (kind, *(str(v) if type(v) in (str, int) else f"{float(v):.6f}" for v in args))
        if pending[r] != 1 or len(r) != len(header[kind]) + 1:
            raise AssertionError(r)
        del pending[r]
        counts[kind] += 1

    for start, (end, key) in ROWS.items():
        edges = [v for j in range(start, end + 1) for v in marks[j]]
        lo, hi = min(edges) // S - 2, -(-max(edges) // S) + 2
        if key:
            cases = list(itertools.product(*retain(marks, key)))
        for h in (60, 30, 10, 1):
            b1, b2 = lo - h, hi + h
            offsets = [-3832, -F("3833.8352")]
            c1 = math.floor(b1 + min(offsets))
            c2 = math.ceil(b2 + max(offsets))

            def ok(tag, u, v):
                return int(u in wear[tag] and v in wear[tag])

            assert ok("b", b1, b2) and ok("c", c1, c2)
            if h == 30:
                match("SEARCH", start, end, lo, hi, c1, c2, 1, 1, ok("a", b1 + 4986, b2 + 4986))
            if not key:
                continue

            def span(tag, left, right):
                z = p[tag][10 * left : 10 * right + 1]
                assert len(z) == (right - left) * 10 + 1 and np.isfinite(z).all()
                return max(F(0), F(float(z.min())) - F(144, 25)), F(float(z.max())) + F(144, 25)

            b = span("b", b1, b2)
            lag = 2 * b[1] / SPEED
            vals = [verify_margins(*triple, lag) for triple in cases]
            match("BOUNCE", key, h, len(cases), b[1], 1000 * lag, *np.min(vals, axis=0))
            for i, j, slug in [(0, 1, "AB"), (1, 2, "BC"), (0, 2, "AC")]:
                results = [assignment(v[i], v[j], lag) for v in cases]
                match(
                    "COPY",
                    key,
                    h,
                    slug,
                    *results[0],
                    max(a for a, d in results),
                    min(d for a, d in results),
                )
            if h >= 10:
                c = span("c", c1, c2)
                diff = direct(tuple(map(float, b)), tuple(map(float, c)))
                d = max(F(0), max(c[0], b[0]) - min(c[1], b[1]) - 10)
                match("SECOND", key, h, *b, *c, d, diff)
    assert not pending
    print("All March 2 path checks agree.", dict(counts))


if __name__ == "__main__":
    verify(Path(sys.argv[1]))
