"""Rebuild the primary probability forecasts using a direct integral over jumps.

This imports the independent reader from verify_inside.py, no scoring code.
"""

from collections import defaultdict
from decimal import Decimal
from functools import lru_cache
from math import log
from pathlib import Path
from statistics import median, mean
import sys

from verify_inside import inputs, choose, histories, distance, equal, load, answer


def brier(target, values, weights):
    result = []
    for y, vec in zip(target, zip(*values), strict=True):
        # Breaks at both predicted and actual arrivals.
        times = sorted({136, 1000, *vec, y})
        total = 0
        for a, b in zip(times, times[1:]):
            p = sum(v for t, v in zip(vec, weights) if t <= a)
            total += (b - a) * (p - int(y <= a)) ** 2
        result.append(total / 864)
    return (mean(result[1:]), *result)


def kernel(scores, q, step):
    v = [1 / (1 + ((x - q) / 20) ** 2) for x in scores]
    s = sum(v)
    return [(1 - step) / len(v) + step * x / s for x in v]


def verify(root, mask, out):
    meta, seq = inputs(root, mask)
    prefix = histories(meta)
    cases = {i: v for i, v in choose(meta, seq) if meta[i[0]][0][i[1] - 1] + 1150 <= meta[i[0]][4]}
    rows = {
        (int(r["C"]), int(r["k"]), r["method"]): r
        for r in load(out / "suffix_cases.tsv")
        if r["panel"] == "inside"
    }

    def future(i, k):
        a = meta[i][0]
        decision = a[k - 1] + 150
        return [
            max(136, min(1000, float(a[j] - decision))) if j < len(a) else 1000
            for j in range(k, k + 4)
        ]

    @lru_cache(maxsize=None)
    def predicted(ids, held):
        c, k, b, j = ids
        group, lag, actual, _ = cases[ids]
        y = meta[c][0]
        chosen = []
        for i, (a, f, g, start, stop) in meta.items():
            if (
                f != "0.0"
                or g in (held, group)
                or len(a) <= j
                or a[0] < start
                or a[j - 1] + lag + 150 > stop
            ):
                continue
            d = a[j] - a[j - 1] - lag
            if 35 < d <= 150:
                chosen.append((round(distance(prefix[b, j], prefix[i, j]), 12), i, d))
        if not chosen or y[k - 1] + 150 > meta[c][4]:
            raise ValueError(ids)
        h = median(x[-1] for x in sorted(chosen)[:21])
        return {"X": float(actual), "H": float(h), "D": float(actual - h)}

    gains = defaultdict(list)
    for ids, (g, lag, _, _) in cases.items():
        c, k, b, j = ids
        target = future(c, k)
        own = []
        for i, (a, f, date, lo, hi) in meta.items():
            if (
                f == "1.0"
                and date != g
                and len(a) >= k
                and a[0] >= lo
                and a[k - 1] + 1150 <= hi
                and answer(a, k) > 150
            ):
                own.append((round(distance(prefix[c, k], prefix[i, k]), 12), i))
        solo = [future(i, k) for _, i in sorted(own)[:21]]
        refs = []
        for key, (group, lapse, _, _) in cases.items():
            if group == g:
                continue
            x, r, h, s = key
            z = (
                (log(lag) - log(lapse)) ** 2
                + distance(prefix[c, k], prefix[x, r])
                + distance(prefix[b, j], prefix[h, s])
            )
            refs.append((round(z, 12), key))
        use = [x for _, x in sorted(refs)[:21]]
        values = [future(x, r) for x, r, _, _ in use]
        features = [predicted(x, g) for x in use]
        q = predicted(ids, g)
        base = brier(target, values, [1 / len(use)] * len(use))
        for field in ("X", "H", "D", "own"):
            r = rows.pop((c, k, field))
            equal(base[0], r["baseline"])
            equal(q["D"], r["D"])
            if field == "own":
                half = full = brier(target, solo, [1 / len(solo)] * len(solo))
            else:
                x = [u[field] for u in features]
                half, full = [brier(target, values, kernel(x, q[field], a)) for a in (0.5, 1)]
            for i, key in enumerate(("gain", "first", "second", "third", "fourth")):
                equal(base[i] - half[i], r[key])
            equal(full[0], r["full"])
            gains[field, g].append(Decimal(str(base[0] - half[0])))
    if rows:
        raise ValueError("extra cases")
    for r in load(out / "suffix.tsv"):
        if (r["panel"], r["edit"], r["subset"], r["target"]) == ("inside", "0", "all", "later"):
            means = [mean(v) for (key, _), v in gains.items() if key == r["method"]]
            equal(mean(means), r["mean"])
    print(len(cases), "interior queries with independently integrated probability scores.")


if __name__ == "__main__":
    verify(*map(Path, sys.argv[1:]))
