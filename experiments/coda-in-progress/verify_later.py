"""Independent check by integrating count steps at every observed change point."""

from collections import defaultdict
import csv
from decimal import Decimal as D
from itertools import combinations
from pathlib import Path
from statistics import mean
import sys


def load(file):
    with open(file, newline="", encoding="utf-8-sig") as src:
        return list(csv.DictReader(src, delimiter="\t" if file.suffix == ".tsv" else ","))


def equal(val, stated):
    if val is None:
        assert not stated
    else:
        assert abs(D(stated) - val) <= D("5.01e-9"), (val, stated)


def integral(x, y, a=100, b=1000, signed=False):
    edges = sorted({a, b}.union(t for t in x + y if a < t < b))
    acc = D(0)
    for left, right in zip(edges, edges[1:]):
        n = sum(t <= left for t in y) - sum(t <= left for t in x)
        acc += (n if signed else abs(n)) * (right - left)
    return acc


def excess(paths, fn):
    if len(paths) < 3:
        return None
    d1 = mean(fn(paths[0], x) for x in paths[1:])
    d2 = mean(fn(x, y) for x, y in combinations(paths[1:], 2))
    return d1 - d2


def check(root, results):
    data = load(root / "S19A/dswp-2014-2016-retagged-maor-2025.csv")
    times = {}
    for i, r in enumerate(data, 2):
        t = [D(r["TsTo"]) * 1000]
        for j in range(1, min(41, int(D(r["nClicks"])))):
            v = D(r["ICI" + str(j)] or 0)
            if v <= 0:
                break
            t.append(t[-1] + 1000 * v)
        times[i] = t
    history = {r["C"]: r["controls"] for r in load(results / "prior_matching.tsv")}
    cases = {(r["panel"], r["recipient"]): r["controls"] for r in load(results / "cases.tsv")}
    totals = defaultdict(lambda: defaultdict(list))
    for row in load(results / "later_cases.tsv"):
        c, b, k = int(row["C"]), int(row["B"]), int(row["k"])
        label = row["panel"]
        if label == "may":
            continue
        if label == "history":
            ids = history[str(c)]
        else:
            ids = cases["opening" if label == "k1" else "wearer", str(c)]
        group = [times[c]] + [times[int(x)] for x in ids.split(",")]
        assert len(group) == int(row["n"]) + 1
        u = times[b][0] - times[c][k - 1]
        paths = [[z - seq[k - 1] - u for z in seq[k:]] for seq in group]
        assert all(t > 0 for path in paths for t in path)
        delta = excess(paths, integral)
        equal(delta, row["excess"])
        equal(excess(paths, lambda x, y: integral(x, y, 0, 100)), row["initial"])
        equal(mean(integral(paths[0], v, signed=True) for v in paths[1:]), row["delay_area"])
        if delta is not None:
            number = row["tag"][:3]
            key = {"091": "090", "100": "097", "134": "133"}.get(number, number)
            totals[label][key].append(delta)
    for row in load(results / "later.tsv"):
        name = row["panel"]
        if name in totals and row["measure"] == "excess":
            sets = [mean(v) for v in totals[name].values()]
            equal(mean(sets), row["mean"])
            print(
                name,
                sum(len(v) for v in totals[name].values()),
                "sets,",
                sum(s < 0 for s in sets),
                "negative,",
                sum(s == 0 for s in sets),
                "tied,",
                len(sets),
                "groups",
            )


if __name__ == "__main__":
    check(*map(Path, sys.argv[1:]))
