"""Last-mark replay from audited libraries, with a continuous linear-program check."""

import csv
from decimal import Decimal as D
from pathlib import Path
from statistics import median
import sys

import numpy as np
from scipy.optimize import linprog


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as src:
        return list(csv.DictReader(src, delimiter="\t" if path.suffix == ".tsv" else ","))


def eq(x, y):
    if y is None:
        assert not x
    else:
        assert abs(float(x) - float(y)) < 1e-7, (x, y)


def verify_bounds(row, listed, dists, e):
    # For any width, the changes are a linear interpolation of values
    # at successive breakpoints. The rightmost value stays constant.
    ds = np.array(dists, dtype=float)
    points = sorted(set([0.0, *ds]))

    def advances(w):
        p, u, v, s = np.maximum(0, w - ds)
        return (p - u, p - v, 2 * p - u - v, p - s)

    vertices = np.array([advances(x) for x in points])
    assert np.all(vertices[:, 0] >= vertices[:, 1] - 1e-9)
    assert np.all(vertices[:, 0] <= vertices[:, 3] + 1e-9)
    assert np.all(vertices[:, 2] >= vertices[:, 3] - 1e-9)

    def optimum(start, end, gain, h):
        # Put nonnegative mass on the selected breakpoints. Require
        # joint to lie closer than A and additive at both ends of [e-h,e+h].
        a, b, t, j = vertices[start:end].T
        constraints = np.column_stack(([a - j, j - t, a + j, -j - t], np.ones(4)))
        bounds = [0.0, 0.0, 2 * (e - h), -2 * (e + h)]
        cost = np.zeros(len(j) + 1)
        cost[-1] = -1
        total = np.append(np.ones(len(j)), 0.0)
        if gain is None:
            res = linprog(cost, A_ub=np.vstack((constraints, total)), b_ub=bounds + [1.0])
        else:
            res = linprog(cost, A_ub=constraints, b_ub=bounds, A_eq=[total], b_eq=[gain])
        if res.status == 2:
            return 0.0
        assert res.success
        return float(-res.fun)

    def single(gain):
        return max(optimum(i, i + 2, gain, 0) for i in range(len(points) - 1))

    e = float(e)
    assert row["reading"] == listed
    eq(row["own_minus_target_ms"], e)
    eq(row["a_ms"], max(vertices[:, 0]))
    eq(row["b_ms"], max(vertices[:, 1]))
    eq(row["half_max_advance_ms"], max(vertices[:, 3]) / 2)
    eq(row["half_max_margin_ms"], single(0.5))
    eq(row["hindsight_margin_ms"], single(None))
    guess = advances(float(row["hindsight_width_ms"]))
    a, b, t, j = [x * float(row["hindsight_k"]) for x in guess]
    eq(row["hindsight_margin_ms"], min(abs(e - x) for x in (0, a, b, t)) - abs(e - j))
    eq(row["midpoint_span_limit_ms"], max((r[2] - r[0]) / 2 for r in vertices))
    eq(row["required_span_ms"], 10)
    assert optimum(0, len(points), None, 5) == 0 and row["robust_strict_win"] == "0"


def main(root, out):
    def rows(name):
        return read(out / (name + ".tsv"))

    files = {
        "S19A": "S19A/dswp-2014-2016-retagged-maor-2025.csv",
        "S01": "S01/sperm-whale-dialogues.csv",
    }
    src = {s: read(root / p) for s, p in files.items()}
    keys = ("source", "A", "B", "C")

    def key(r):
        return tuple(r[n] for n in keys)

    refs = {key(r): r for r in rows("after_triples")}
    cases = rows("tail_cases")
    scores = rows("tail_comparison")
    limits = rows("tail_bounds")
    assert len(cases) == len(refs) * 2 and len(limits) == 2
    checks = 0
    for r in cases:
        info = refs[key(r)]

        def indices(k):
            return [int(i) for i in info[k].split(",") if i]

        def field(i, k):
            return 1000 * D(src[r["source"]][i - 2][k])

        def last(i, skip=()):
            entry = src[r["source"]][i - 2]
            s = y = D(0)
            for k in range(2, int(D(entry["nClicks"]))):
                v = D(entry.get("ICI" + str(k)) or 0)
                if v <= 0:
                    break
                s += 1000 * v
                if s <= 1000 and k + 1 not in skip:
                    y = s
            return y

        a, b, c = (int(r[k]) for k in keys[1:])
        excluded = indices("suffix_contact") if r["reading"] == "omit" else []
        y = last(c, excluded)
        eq(r["last_ms"], y)
        assert r["changed"] == str(int(y != last(c)))
        floor = D(info["floor_ms"])

        def clip(v):
            return max(floor, min(D(1000), v))

        eq(r["scored_ms"], clip(y))
        for pool in ("isolated", "all"):
            seq = indices("isolated" if pool == "isolated" else "earlier")
            for n in (1, 3):
                guess = clip(median(last(i) for i in seq[:n])) if seq else None
                eq(r[pool + str(n) + "_ms"], guess)
                eq(r[pool + str(n) + "_error_ms"], guess - clip(y) if seq else None)
        if info["joint_forecast"] == "0":
            continue
        base = last(indices("isolated")[0])

        def diff(i, s):
            return (
                field(i, "TsTo") + median(field(z, "ICI1") for z in indices("history_" + s)),
                field(i, "TsTo") + field(i, "ICI1"),
            )

        p, x = diff(a, "A")
        q, u = diff(b, "B")
        steps = [abs(v - w) for v, w in ((p, q), (x, q), (p, u), (x, u))]
        for feature in ("separation", "overlap150"):
            (record,) = [
                z
                for z in scores
                if key(z) == key(r) and z["reading"] == r["reading"] and z["feature"] == feature
            ]
            d0, one, two, both = (
                steps if feature == "separation" else [max(D(0), 150 - v) for v in steps]
            )
            moves = [D(0), one - d0, two - d0, one + two - 2 * d0, both - d0]
            errors = [clip(base + v / 2) - clip(y) for v in moves]
            for k, v in zip(("own", "A", "B", "add", "joint"), errors):
                eq(record[k + "_error_ms"], v)
            eq(record["gain_ms"], min(map(abs, errors[:-1])) - abs(errors[-1]))
            checks += 1
        if c == 1175 and r["source"] == "S19A":
            (limit,) = [z for z in limits if key(z) == key(r) and z["reading"] == r["reading"]]
            verify_bounds(limit, r["reading"], steps, base - y)
    assert len(scores) == checks
    assert len({(*key(r), r["reading"]) for r in cases}) == len(cases)
    print(
        len(cases),
        "last times,",
        checks,
        "forecasts,",
        len(limits),
        "bounds, including all widths and mixtures at ±5 ms",
    )


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
