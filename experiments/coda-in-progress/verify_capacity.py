"""Independent check from the Decimal source scan and midpoints of all latency cells."""

from fractions import Fraction as F
from pathlib import Path
from itertools import count
import sys

from audit import read, scan, load, equal


def primary(data, mask):
    raw = read(data, mask)
    rows = {i: t for seq in raw[0].values() for i, t, _, _ in seq}
    for name, tag, c, b, k, u, matched, *_ in scan(*raw):
        if name != "wearer" or not matched:
            continue
        grp = dict(zip(["091a", "100b", "134a"], ["090", "097", "133"])).get(tag, tag[:3])
        assert F(u) * 10000 / 10001 > 15 + F(20000, 1435)
        if k < len(rows[c]):
            assert rows[c][k] <= raw[2][tag] + 400
            t = F(rows[c][k] - rows[b][0])
            yield (
                c,
                k,
                grp,
                t * 10000 / 10001 - 15 - F(30000, 1435),
                t * 10000 / 9999 + 15 + F(20000, 1435),
            )
        else:
            yield c, k, grp, None, None


def counts(rows, a, b, d=None):
    maybe = set()
    must = {}
    for c, k, z, x, y in rows:
        if x is None:
            maybe.add(c)
            continue
        if d is not None and y - a >= d:
            maybe.add(c)
            continue
        if b <= x:
            must[c] = z
    return len(maybe), len(must), len(set(must.values()))


def portion(p, f, *_):
    return F(p, p + f) if p + f else None


def grid(rows, a, b, d):
    knots = {a, b}
    for c, k, z, x, y in rows:
        if x is not None:
            if a < x < b:
                knots.add(x)
            if d is not None and a < y - d < b:
                knots.add(y - d)
    seq = sorted(knots)
    all_points = knots.union(F(i + j, 2) for i, j in zip(seq, seq[1:]))
    values = [counts(rows, t, t, d) for t in sorted(all_points)]
    return max(values, key=lambda r: F(-1) if portion(*r) is None else portion(*r))


def check(source, mask, out):
    base = list(primary(source, mask))

    def subset(r):
        return r["data"] == "S19A" and r["path"] == "direct" and r["scope"] == "matched"

    def group(r):
        return [
            v
            for v in base
            if (r["k"] == "2-4" or (r["k"] == "2") == (v[1] == 2)) and r.get("omit") != v[2]
        ]

    def validate(r, res):
        assert tuple(map(int, [r["possible"], r["forced"], r["groups"]])) == res, (r, res)
        v = portion(*res)
        if v is None:
            assert not r["upper"]
        else:
            equal(v, r["upper"])

    n = 0
    for r in load(out / "capacity.tsv"):
        if not subset(r):
            continue
        a, b = int(r["a"]), int(r["b"])
        d = None if r["delay"] == "stop" else int(r["delay"])
        rows = group(r)
        validate(r, grid(rows, a, b, d) if r["rule"] == "common" else counts(rows, a, b, d))
        n += 1
    for r in load(out / "capacity_errors.tsv"):
        if not subset(r):
            continue
        rows = group(r)
        p, f, h = counts(rows, 100, 100)
        validate(r, (p, f, h))
        for t in (10, 25, 50):
            added = next(i for i in count() if p + i and (p + i) * 100 >= (p + f + i) * t)
            wrong = next((i for i in range(f + 1) if p + i and (p + i) * 100 >= (p + f) * t), None)
            assert int(r["lost" + str(t)]) == added
            assert r["wrong" + str(t)] == ("" if wrong is None else str(wrong))
        n += 1
    print(len(base), "matched rows,", n, "direct ceilings and sensitivity rows verified.")


if __name__ == "__main__":
    check(*map(Path, sys.argv[1:]))
