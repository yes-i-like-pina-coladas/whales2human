"""Independent 69 ms enumeration, exhaustive nearest neighbors and quadratic optimizer.

Reuses the standard-library Decimal source reader from the 150 ms audit.
Run Python -S here so it sees verify_inside.py but not third-party packages.
"""

from collections import Counter, defaultdict
from decimal import Decimal
from itertools import product
from math import fsum, log
from pathlib import Path
from statistics import mean
import sys

from verify_inside import inputs, load, histories, distance, equal


def decisions(meta, by):
    for ids in by.values():
        events = defaultdict(list)
        for i in ids:
            for j, t in enumerate(meta[i][0], 1):
                events[t].append((i, j))
        latest = []
        for t, marks in sorted(events.items()):
            if len(marks) == len(latest) == 1:
                c, k = marks[0]
                b, j = latest[0]
                x, f, g, lo, hi = meta[c]
                y, a, *_ = meta[b]
                if (
                    f == "1.0"
                    and a == "0.0"
                    and 2 <= k <= 4
                    and 2 <= j <= 5
                    and 35 <= t - y[j - 1] <= 400
                    and min(x[0], y[0]) >= lo
                    and t + 550 <= hi
                    and (len(x) == k or x[k] > t + 69)
                    and (len(y) == j or y[j] > t + 35)
                ):
                    d = x[k] - t if len(x) > k else Decimal(550)
                    yield (
                        (c, k, b, j),
                        (
                            g,
                            log(t - y[j - 1]),
                            int(len(y) > j and y[j] <= t + 69),
                            min(Decimal(550), max(Decimal(205), d)),
                        ),
                    )
            other = [(i, j) for i, j in marks if meta[i][1] != "1.0"]
            if other:
                latest = other


def optimize(items):
    counts = Counter(g for g, y, m, e in items)

    def weighted():
        for g, y, m, e in items:
            yield y, m, e, 1 / (len(counts) * counts[g])

    def value(theta):
        return fsum(
            w * ((y - m) ** 2 - (y - min(550, max(205, m + theta * e))) ** 2)
            for y, m, e, w in weighted()
        )

    points = {-100, 100, 0}
    for _, m, e, _ in weighted():
        if e:
            points.update((z - m) / e for z in (205, 550) if abs((z - m) / e) < 100)
    grid = sorted(points)
    for left, right in zip(grid, grid[1:]):
        interior = [
            (y, m, e, w) for y, m, e, w in weighted() if 205 < m + e * (left + right) / 2 < 550
        ]
        den = fsum(w * e * e for _, m, e, w in interior)
        if den:
            theta = fsum(w * e * (y - m) for y, m, e, w in interior) / den
            if left < theta < right:
                points.add(theta)
    return max((value(t), t) for t in points)


def run(root, mask, out):
    meta, by = inputs(root, mask)
    for i, (a, *rest) in meta.items():
        meta[i] = ([a[0]] + [y for x, y in zip(a, a[1:]) if y - x >= Decimal("0.008")], *rest)
    cases = dict(decisions(meta, by))
    report = {
        (int(r["C"]), int(r["k"]), int(r["B"]), int(r["j"])): r
        for r in load(out / "early_cases.tsv")
    }
    assert report.keys() == cases.keys()
    prior = histories(meta)
    gains = defaultdict(list)
    items = []
    for ids, (g, lag, E, y) in cases.items():
        c, k, b, j = ids
        choices = []
        for ref, (h, q, _, _) in cases.items():
            if g == h:
                continue
            u, v, r, s = ref
            d = (
                distance(prior[c, k], prior[u, v])
                + distance(prior[b, j], prior[r, s])
                + (lag - q) ** 2
            )
            choices.append((round(d, 12), ref))
        pool = [cases[i] for d, i in sorted(choices)[:41]]
        m = mean(i[-1] for i in pool)
        p = Decimal(sum(i[2] for i in pool)) / len(pool)
        z = max(Decimal(205), min(Decimal(550), m + 20 * (E - p)))
        gain = (y - m) ** 2 - (y - z) ** 2
        gains[g].append(round(gain, 6))
        items.append((g, float(y), float(m), float(E - p)))
        row = report[ids]
        assert row["group"] == g
        for key, value in dict(
            E=E, observed=y, base=m, predicted_E=p, update=z, saving=gain
        ).items():
            equal(value, row[key])
    table = next(
        r
        for r in load(out / "early_scores.tsv")
        if (r["panel"], r["goal"], r["amount"], r["clear"]) == ("main", "primary", "20", "0")
    )
    groups = [mean(a) for a in gains.values()]
    n = sum(
        abs(sum(v * s for v, s in zip(groups, order))) >= abs(sum(groups))
        for order in product((-1, 1), repeat=len(groups))
    )
    best, weight = optimize(items)
    for key, value in dict(
        tail=n / (2 ** len(groups)),
        mean=mean(groups),
        pooled=mean(v for a in gains.values() for v in a),
        weight=weight,
        best=best,
    ).items():
        equal(value, table[key])
    print(f"Verified {len(report)} decisions, predictions, scores, exact tail and optimizer.")


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
