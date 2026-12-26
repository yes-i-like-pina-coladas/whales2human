"""Independent enumeration, pressure and timing arithmetic, then simulated returns."""

from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path
import random
from statistics import median
import sys

from scipy.io import loadmat

from audit import read, scan
from verify_inside import inputs, choose, load, equal
from verify_joint import inputs as triple_data
from verify_news import make
from check_geometry import plus, dist, norm, arrival, random_vector


def decisions(root, mask, meta, by):
    raw = read(root, mask)
    for name, tag, c, b, k, _, ids, _, _ in scan(*raw):
        if ids and name in ("wearer", "opening"):
            yield "entry" if name == "wearer" else "single", c, k, b, 1
    for (c, k, b, j), _ in choose(meta, by):
        yield "interior", c, k, b, j + 1
    for (_, b, c, *_), m in make(raw, "wearer"):
        if m and len(meta[b][0]) > 1 and meta[b][0][1] <= meta[c][0][0] + 200:
            yield "opening", c, 1, b, 2
    for (a, b, c), (v, w, x), _ in triple_data(root, mask):
        if min(len(v), len(w)) < 2:
            continue
        for k, (u, t) in enumerate(zip(x, x[1:]), 1):
            if u < min(v[1], w[1]) and t > max(v[1], w[1]):
                for h in (a, b):
                    yield "triple", c, k, h, 2


def echo(tracks, tag, t):
    v, f = tracks[tag]
    if t < 1000 or tag == "091a" and t >= 6432000:
        return None
    n = int(t * f / 1000)
    if t * f > len(v) * 1000:
        return None
    z = [
        float(v[h])
        for h in range(max(n - 15, 0), min(n + 1, len(v)))
        if (t - 1000) * f <= h * 1000 < t * f and -5 <= v[h] <= 1300
    ]
    if len(z) >= 5:
        return (max(median(z), 0) + 20) * 2 / 1435


def check_limits(row, g, h, slack, later):
    def inflate(ms):
        return float(ms) / 999.9 + 0.015

    a = inflate(g) + slack
    first = (a * (1450 + 15) + 20) / (1450 - 15)
    vals = dict(before=float(g), first=1000 * first)
    if h is not None:
        b = inflate(h) + later + 20 / 1435
        t = inflate(g + h) + slack + 10 / 1450
        limit = min(t / 2, b, first)
        vals.update(after=float(h), second=b * 1000, total=t * 1000, limit=limit * 1000)
    else:
        vals.update(after=None, second=None, total=None, limit=None)
        limit = first
    for i in (0, 50, 100):
        r = i / 1000
        value = None
        if limit >= r:
            m = 1560 if a >= r else 1450
            value = 20 + (m * (a - r) + 15 * (a + r)) / 2
            if h is not None:
                m = 1560 if t >= 2 * r else 1450
                value = min(value, 20 + (m * (t - 2 * r) + 15 * t) / 2)
        vals[f"distance_{i}"] = value
    for key, v in vals.items():
        if v is None:
            assert not row[key]
        else:
            equal(v, row[key])


def run(root, mask, out):
    meta, by = inputs(root, mask)
    tags = {i: k for (k, *_), seq in by.items() for i in seq}
    tracks = {}
    for path in (root / "S06").glob("*prh*.mat"):
        tag = path.name[5:9]
        if tag in tags.values():
            data = loadmat(path, variable_names=["p", "fs"])
            tracks[tag] = data["p"].ravel(), Decimal(str(data["fs"].item()))
    near = set()
    activity = defaultdict(list)
    for i, (a, *_) in meta.items():
        activity[tags[i]].extend((u, i) for u in a)
    for v in activity.values():
        v.sort()
        for p, (u, i) in enumerate(v):
            j = p + 1
            while j < len(v) and v[j][0] <= u + 10:
                if i != v[j][1]:
                    near.update([i, v[j][1]])
                j += 1
    rows = list(load(out / "feedback.tsv"))
    reported = {
        (r["panel"], int(r["C"]), int(r["k"]), int(r["B"]), int(r["j"]), r["model"]): r
        for r in rows
    }
    assert len(rows) == len(reported)
    counts = Counter()
    for name, c, k, b, j in decisions(root, mask, meta, by):
        a = meta[c][0]
        u, v = a[k - 1], meta[b][0][j - 1]
        g = v - u
        h = a[k] - v if k < len(a) and a[k] <= meta[c][-1] else None
        tag = tags[c]
        for mode in ("direct", "surface"):
            x = y = 0
            if mode == "surface":
                x = echo(tracks, tag, u)
                if h is not None:
                    y = echo(tracks, tag, v)
                if x is None or y is None:
                    continue
            row = reported.pop((name, c, k, b, j, mode))
            assert row["tag"] == tag and int(row["clear"]) == int(c not in near and b not in near)
            check_limits(row, g, h, x, y)
            counts[mode] += 1
    assert not reported
    print("All loop records and bounds reproduced", dict(counts))


def simulated(n=10000):
    from feedback import loop

    rng = random.Random(251225788)
    total = 0
    direct = 0
    for _ in range(n):

        def vec(radius):
            return random_vector(rng, radius * rng.choice([1, rng.random()]))

        c = rng.uniform(1450, 1560)
        speed, other = vec(15), vec(15)
        ear = vec(20)
        tag = vec(9.8)
        # Keep both the ear-to-tag and ear-to-emitter offsets in range.
        while dist(tag, ear) > 20:
            ear = vec(20)
        x = random_vector(rng, 10 ** rng.uniform(-1, 3))
        w, z = [rng.choice([0, 0.05, 0.1, rng.random()]) for _ in range(2)]
        transfer = norm(x) / c
        # The intervening caller is at x when it hears C. It continues moving.
        source = plus(plus(x, other, w), vec(20))
        tx = transfer + w
        heard = arrival(source, tx, speed, ear, c)
        when = heard + z
        marks = (
            arrival((0, 0, 0), 0, speed, tag, c),
            arrival(source, tx, speed, tag, c),
            arrival(plus((0, 0, 0), speed, when), when, speed, tag, c),
        )
        assert (
            norm(plus(tag, speed, marks[0])) <= 10 and norm(plus(tag, speed, marks[2] - when)) <= 10
        )
        rate = rng.choice([0.9999, 1.0001])
        errors = [rng.choice([-7.5, 7.5, rng.uniform(-7.5, 7.5)]) for _ in range(3)]
        for mode in (False, True):
            extras = [rng.uniform(0, 200) if mode else 0 for _ in marks]
            a, b, d = [
                (1000 * t + e + q) * rate for t, e, q in zip(marks, errors, extras, strict=True)
            ]
            if not a < b < d:
                continue
            row = loop(b - a, d - b, extras[0], extras[1])
            assert row["first"] + 1e-7 >= 1000 * w and row["second"] + 1e-7 >= 1000 * z
            assert row["total"] + 1e-7 >= 1000 * when
            assert row["limit"] + 1e-7 >= 1000 * min(w, z)
            for latency in (0, 50, 100):
                if latency <= 1000 * min(w, z):
                    assert row[f"distance_{latency}"] + 1e-7 >= norm(x)
                    total += 1
            direct += int(not mode)
    print(f"{n} moving geometries, {direct} ordered direct triples and {total} range checks")


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
    simulated()
