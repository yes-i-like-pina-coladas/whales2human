"""Second implementation from file lines. Only uses Python standard library."""

import csv
from collections import Counter, defaultdict
from decimal import Decimal
from fractions import Fraction as F
import hashlib
from itertools import combinations
from math import log
from pathlib import Path
from statistics import median, mean
import sys


def load(path, digest=None):
    if digest and hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(path.name)
    with path.open(newline="", encoding="utf-8-sig") as file:
        yield from csv.DictReader(file, delimiter="\t" if path.suffix == ".tsv" else ",")


def equal(x, y):
    if abs(float(x) - float(y)) > 5.1e-9:
        raise ValueError(f"{x} disagrees with {y}")


def inputs(root, mask):
    fields = list(
        load(
            root / "S19A/dswp-2014-2016-retagged-maor-2025.csv",
            "17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856",
        )
    )
    linked = {"091a": "090", "100b": "097", "134a": "133"}
    bounds = {
        d["tag"][-4:]: (Decimal(d["on_whale_s"]) * 1000, Decimal(d["off_whale_s"]) * 1000)
        for d in load(mask, "a0b497060102af95b64392ffe0b38e2e4267d6804df58b6800853fcb45f6a4ee")
    }
    meta = {}
    by = defaultdict(list)
    for i, r in enumerate(fields, 2):
        tag = r["Tag"][-4:]
        if (
            tag
            not in "061b 078a 085a 090a 091a 097a 100b 103a 106a 114b 115b 119a 133a 134a".split()
        ):
            continue
        a = [Decimal(r["TsTo"]) * 1000]
        for j in range(1, min(41, int(Decimal(r["nClicks"])))):
            gap = Decimal(r[f"ICI{j}"] or 0) * 1000
            if gap <= 0:
                break
            a.append(a[-1] + gap)
        meta[i] = (a, r["Focal"], linked.get(tag, tag[:3]), *bounds[tag])
        by[tag, r["REC"], r["Bout"]].append(i)
    return meta, by


def answer(a, k):
    return min(a[k] - a[k - 1], 550) if len(a) > k else 550


def choose(meta, by):
    for seq in by.values():
        events = defaultdict(list)
        for i in seq:
            for j, t in enumerate(meta[i][0], 1):
                events[t].append((i, j))
        prev = []
        for t, marks in sorted(events.items()):
            if len(marks) == 1 and len(prev) == 1:
                c, k = marks[0]
                b, j = prev[0]
                a, f, g, left, right = meta[c]
                p, z, _, _, _ = meta[b]
                if (
                    f == "1.0"
                    and z == "0.0"
                    and 2 <= k <= 4
                    and 2 <= j <= 5
                    and j < len(p)
                    and 35 < p[j] - t <= 150
                    and 35 <= t - p[j - 1] <= 400
                    and min(a[0], p[0]) >= left
                    and right - t >= 550
                    and answer(a, k) > 150
                ):
                    yield (c, k, b, j), (g, t - p[j - 1], p[j] - t, Decimal(answer(a, k)))
            y = [(i, j) for i, j in marks if meta[i][1] != "1.0"]
            if y:
                prev = y


def histories(meta):
    v = {}
    for i, (a, *_) in meta.items():
        gaps = [log(y - x) for x, y in zip(a, a[1:])]
        for j in range(2, min(len(a), 5) + 1):
            v[i, j] = tuple(reversed(gaps[: j - 1]))
    return v


def distance(p, q):
    return sum((x - y) ** 2 for x, y in zip(p, q)) + abs(len(p) - len(q))


def separate(meta, prior, ids, case):
    c, k, b, j = ids
    g, lag, *_ = case
    cs, bs = [], []
    for i, (a, f, z, left, right) in meta.items():
        if z == g or a[0] < left:
            continue
        if f == "1.0" and len(a) >= k and a[k - 1] + 550 <= right and answer(a, k) > 150:
            cs.append((round(distance(prior[i, k], prior[c, k]), 12), i, Decimal(answer(a, k))))
        if (
            f == "0.0"
            and len(a) > j
            and a[j - 1] + lag + 150 <= right
            and 35 < a[j] - a[j - 1] - lag <= 150
        ):
            bs.append((round(distance(prior[i, j], prior[b, j]), 12), i, a[j] - a[j - 1] - lag))
    sets = [sorted(rows)[:21] for rows in (cs, bs)]
    return (*(median(x[-1] for x in seq) for seq in sets), *map(len, sets))


def shared(cases, prior, ids, case):
    c, k, b, j = ids
    g, lag, *_ = case
    choices = []
    for (x, r, y, s), (group, delay, entry, result) in cases.items():
        if group == g:
            continue
        dist = (
            distance(prior[c, k], prior[x, r])
            + distance(prior[b, j], prior[y, s])
            + (log(delay) - log(lag)) ** 2
        )
        choices.append((round(dist, 12), x, r, y, s, result, entry))
    top = sorted(choices)[:21]
    return median(z[-2] for z in top), median(z[-1] for z in top), len(top), len(top)


def err(x, y):
    return abs(max(150, min(x, 550)) - y)


def score(rows, subset):
    return next(s for s in rows if all(s[k] == str(v) for k, v in subset.items()))


def vertices(eq):
    # Intersect prediction boundaries as lines b = slope*a + intercept and
    # a separate set of vertical lines, independently of the integer solver.
    vertical = {F(0), F(1)}
    graphs = {(F(0), F(0)), (F(0), F(1))}
    for _, m, r, d, y in eq:
        for knot in (150, 550, y):
            if d:
                graphs.add((-r / d, (knot - m) / d))
            elif r and 0 <= (knot - m) / r <= 1:
                vertical.add((knot - m) / r)
    for x in vertical:
        for slope, b in graphs:
            y = slope * x + b
            if 0 <= y <= 1:
                yield x, y
    for (s, b), (t, c) in combinations(graphs, 2):
        if s != t:
            x = (c - b) / (s - t)
            if 0 <= x <= 1 and 0 <= s * x + b <= 1:
                yield x, s * x + b


def two_steps(eq):
    weights = Counter(g for g, *_ in eq)

    # Within each date divide by its own number of cases. No estimates are rounded.
    def loss(a, b):
        return sum(err(m + r * a + d * b, y) / weights[g] for g, m, r, d, y in eq) / len(weights)

    points = set(vertices(eq))
    all_errors = [(loss(a, b), b, a) for a, b in points]
    win = min(all_errors)
    prior = min(v for v in all_errors if v[1] == 0)
    return dict(
        known_error=prior[0],
        known_weight=prior[2],
        best_error=win[0],
        a=win[2],
        b=win[1],
        gain=prior[0] - win[0],
        vertices=len(points),
    )


def verify(root, mask, out):
    meta, seq = inputs(root, mask)
    cases = dict(choose(meta, seq))
    prior = histories(meta)
    details = {
        (r["method"], *(int(r[k]) for k in ("C", "k", "B", "j"))): r
        for r in load(out / "inside_cases.tsv")
        if r["source"] == "primary"
    }
    equal(len(details), len(cases) * 2)
    models = defaultdict(list)
    confidence = defaultdict(lambda: defaultdict(list))
    for ids, v in cases.items():
        g, lapse, x, y = v
        m, h, nc, nb = separate(meta, prior, ids, v)
        p, q, nr, ns = shared(cases, prior, ids, v)
        for name, f, t, u, z in [("separate", m, h, nc, nb), ("joint", p, q, nr, ns)]:
            row = details.pop((name, *ids))
            n = max(150, min(550, f + (x - t) / 2))
            if row["group"] != g:
                raise ValueError(ids)
            for k, val in dict(
                L=lapse, X=x, Y=y, H=t, M=f, update=n, gain=err(f, y) - err(n, y), nb=z, nc=u
            ).items():
                equal(row[k], val)
            confidence[name][g].append(F(err(f, y) - err(n, y)))
        for name, a, b in [("separate", m, h - q), ("joint", p, h - q), ("mix", m, p - m)]:
            models[name].append((g, F(a), F(b), F(x - h), F(y)))
    if details:
        raise ValueError("extra cases")
    for name, gains in confidence.items():
        r = score(
            load(out / "inside_scores.tsv"),
            dict(source="primary", method=name, floor=150, subset="all"),
        )
        equal(mean(mean(v) for v in gains.values()), r["mean"])
    print("Reproduced", len(cases), "decisions and both reference forecasts.", flush=True)
    for family, eq in models.items():
        target = score(
            load(out / "components_limits.tsv"), dict(source="primary", start=family, floor=150)
        )
        for key, v in two_steps(eq).items():
            equal(v, target[key])
        print("Checked exact extrema for", family, flush=True)


if __name__ == "__main__":
    verify(*map(Path, sys.argv[1:]))
