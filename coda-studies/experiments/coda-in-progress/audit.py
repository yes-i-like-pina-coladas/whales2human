"""Independent standard-library replay. Does not import the experiment."""

import csv
import hashlib
from collections import defaultdict, Counter
from decimal import Decimal
from fractions import Fraction as F
import itertools
from pathlib import Path
from statistics import mean
import sys


def load(path, digest=None):
    if digest and hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"{path.name} checksum failed")
    with path.open(newline="", encoding="utf-8-sig") as src:
        return list(csv.DictReader(src, delimiter="\t" if path.suffix == ".tsv" else ","))


def read(root, mask):
    table = load(
        root / "S19A/dswp-2014-2016-retagged-maor-2025.csv",
        "17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856",
    )
    windows = load(mask, "a0b497060102af95b64392ffe0b38e2e4267d6804df58b6800853fcb45f6a4ee")
    on = {x["tag"][-4:]: Decimal(x["on_whale_s"]) * 1000 for x in windows}
    off = {x["tag"][-4:]: Decimal(x["off_whale_s"]) * 1000 - 400 for x in windows}
    scenes = defaultdict(list)
    for i, r in enumerate(table, 2):
        tag = r["Tag"].removeprefix("sw")
        if (
            tag
            not in "106a 114b 119a 061b 078a 085a 090a 091a 097a 100b 103a 115b 133a 134a".split()
        ):
            continue
        times = [Decimal(r["TsTo"]) * 1000]
        for j in range(1, 1 + min(int(float(r["nClicks"])) - 1, 40)):
            v = Decimal(r["ICI" + str(j)] or "0")
            if v <= 0:
                break
            times.append(times[-1] + v * 1000)
        scenes[tag, r["REC"], r["Bout"]].append((i, times, r["Whale"], r["Focal"]))
    return scenes, on, off


def ratio(a, x, k):
    rs = [F(a[j] - a[j - 1]) / F(x[j] - x[j - 1]) for j in range(1, k)]
    return max([F(1)] + rs + [1 / r for r in rs])


def score(t, k, u):
    if k >= len(t):
        return F(300)
    return F(min(300, max(0, t[k] - t[k - 1] - u - 100)))


def scan(scenes, on, off):
    for (tag, _, _), seq in scenes.items():
        starts = Counter(v[0] for _, v, _, _ in seq)
        for i, t, r, f in seq:
            if not f or starts[t[0]] != 1 or t[0] < on[tag]:
                continue
            opts = [
                (v[0], j, s, h) for j, v, s, h in seq if t[0] < v[0] <= min(off[tag], t[0] + 2000)
            ]
            if not opts:
                continue
            d, b, other, fb = min(opts)
            if not fb or starts[d] != 1 or other == r:
                continue
            k = sum(val <= d for val in t)
            u = d - t[k - 1]
            if k > 4 or not 35 <= u <= 350:
                continue
            elig = []
            for j, x, rj, fj in seq:
                if i == j or (rj, fj) != (r, f) or len(x) < k or x[0] < on[tag]:
                    continue
                cutoff = x[k - 1] + u
                if cutoff > off[tag] or cutoff - x[0] > 2000:
                    continue
                dist = ratio(t, x, k)
                if dist > F(6, 5):
                    continue
                if any(x[0] <= v[0] <= cutoff for q, v, _, _ in seq if q != j):
                    continue
                elig.append((dist, abs(t[0] - x[0]), j, x))
            for name in ("opening_all", "opening") if k == 1 else ("all", "wearer", "unfair"):
                if "all" not in name and (float(f) != 1 or float(fb) != 0):
                    continue
                chosen = [
                    (j, x)
                    for _, _, j, x in sorted(elig)
                    if name == "unfair" or len(x) == k or x[k] - x[k - 1] > u
                ][:5]
                a = score(t, k, u)
                diff = a - mean(score(x, k, u) for _, x in chosen) if chosen else None
                yield name, tag, i, b, k, u, ",".join(str(j) for j, _ in chosen), a, diff


def equal(val, printed):
    if abs(float(val) - float(printed)) > 5.1e-9:
        raise ArithmeticError((val, printed))


def check(raw, out):
    expected = {(x["panel"], int(x["recipient"])): x for x in load(out / "cases.tsv")}
    totals = defaultdict(lambda: defaultdict(list))
    counts = Counter()
    for name, tag, i, b, k, u, ids, a, diff in scan(*raw):
        row = expected.pop((name, i))
        counts[name] += 1
        assert (tag, b, k, ids) == (row["tag"], int(row["entry"]), int(row["k"]), row["controls"])
        equal(u, row["elapsed_ms"])
        equal(a, row["measure"])
        if diff is None:
            assert not row["difference"]
            continue
        equal(diff, row["difference"])
        g = {"100b": "097", "091a": "090", "134a": "133"}.get(tag, tag[:3])
        totals[name][g].append(diff)
    if expected:
        raise ValueError(list(expected)[:3])
    print("Exposure listings", sum(counts.values()), "across panels including repeats")
    for result in load(out / "pending.tsv"):
        name = result["panel"]
        if name not in counts:
            continue
        groups = totals[name]
        d = list(map(mean, groups.values()))
        n = sum(map(len, groups.values()))
        assert n == int(result["cases"]) and len(d) == int(result["groups"])
        equal(mean(d), result["mean"])
        equal(mean(itertools.chain(*groups.values())), result["pooled"])
        signs = itertools.product((-1, 1), repeat=len(d))
        tail = sum(abs(sum(v * s for v, s in zip(d, t))) >= abs(sum(d)) for t in signs) / 2 ** len(
            d
        )
        equal(tail, result["tail"])
        omitted = [mean(d[:i] + d[i + 1 :]) for i in range(len(d))]
        equal(min(omitted), result["omit_min"])
        equal(max(omitted), result["omit_max"])
        print(name, f"{n}/{counts[name]}", len(d), f"{float(mean(d)):+.6f} ms", f"tail {tail:.6f}")


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("use Python without -O")
    raw = read(Path(sys.argv[1]), Path(sys.argv[2]))
    check(raw, Path(sys.argv[3]))
