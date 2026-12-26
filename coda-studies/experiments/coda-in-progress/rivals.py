"""Timing and assignment rivals on a single, selected day."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from itertools import product
from pathlib import Path
import random
from statistics import mean

import numpy as np

from archive import sheets, scene_set
from news import gap
from pending import TAGS, MS, read, panel, scenes, wear, wait, area, difference, write
from replay import move

SCALE = 60 * MS


def file_distribution(pairs, unique):
    rows = [(p.c, *p.controls) for p in pairs]
    scores = []
    for p, r in zip(pairs, rows, strict=True):
        values = [area(wait(c, p.k, p.u)) for c in r]
        scores.append(
            {c.line: v * 60 - (sum(values) - v) * (60 // (len(r) - 1)) for c, v in zip(r, values)}
        )
    result = Counter()
    for chosen in product(*scores):
        if unique and len(set(chosen)) != len(chosen):
            continue
        v = [s[c] for s, c in zip(scores, chosen)]
        result[sum(v), sum(x > 0 for x in v), sum(x < 0 for x in v)] += 1
    return result


def multiply(x, y):
    result = Counter()
    for (a, b, c), i in x.items():
        for (u, v, w), j in y.items():
            result[a + u, b + v, c + w] += i * j
    return result


def exact(pairs, unique):
    by = defaultdict(list)
    for p in pairs:
        by[p.c.tag].append(p)
    sets = [file_distribution(seq, unique) for seq in by.values()]
    while len(sets) > 1:
        sets.sort(key=len)
        sets.append(multiply(sets.pop(0), sets.pop(0)))
    hist = sets[0]
    original = sum(map(difference, pairs))
    n = sum(hist.values())

    def total(fn):
        return sum(m for (s, p, q), m in hist.items() if fn(s, p, q))

    return dict(
        unique=int(unique),
        assignments=n,
        mean_at_least=total(lambda s, p, q: s >= original),
        seven=total(lambda s, p, q: p >= 7 and q == 0),
        none_lower=total(lambda s, p, q: q == 0),
        joint=total(lambda s, p, q: p >= 7 and q == 0 and s >= original),
        distinct_scores=len(hist),
    )


def task(args, by, mask):
    i, width = args
    rng = random.Random(25122598 + i)
    moved = {}
    for s, seq in sorted(by.items()):
        stop = mask[s[0]][1]
        delta = rng.randrange(-width * MS, width * MS + 1)
        moved[s] = [x if x.focal else move(x, (x.start + delta) % stop - x.start) for x in seq]
    v = [difference(p) for p in panel(moved, mask) if p.controls]
    return len(v), sum(z > 0 for z in v), sum(z < 0 for z in v), sum(v)


def local(pool, by, mask, obs, width, n):
    trials = list(
        pool.map(partial(task, by=by, mask=mask), ((i, width) for i in range(n)), chunksize=100)
    )
    for k in (1, len(obs)):
        cases = [(m, p, q, z) for m, p, q, z in trials if m >= k]
        target = sum(obs)
        higher = [(m, p, q, z) for m, p, q, z in cases if z * len(obs) >= target * m]
        qs = [z / m / SCALE for m, p, q, z in cases]
        lo, med, hi = np.quantile(qs, [0.025, 0.5, 0.975]) if qs else (None, None, None)
        yield dict(
            width_ms=width,
            min_n=k,
            worlds=n,
            scored=len(cases),
            cases=mean(x[0] for x in trials),
            low=lo,
            median=med,
            high=hi,
            as_high=len(higher),
            signs=sum(p >= 7 and q == 0 for m, p, q, z in cases),
            none_lower=sum(q == 0 for m, p, q, z in cases),
            joint=sum(p >= 7 and q == 0 for m, p, q, z in higher),
        )


def contrast(p, fn):
    a = fn(p.c, p.k)
    return 60 * a - (60 // len(p.controls)) * sum(fn(c, p.k) for c in p.controls)


def before(x, k):
    return x.marks[k - 1] - x.marks[k - 2]


def after(x, k):
    w = wait(x, k, 0)
    return min(w, 600 * MS) if w is not None else 600 * MS


def inspect_sets(label, ps):
    measures = {
        "first": [contrast(p, lambda x, k: gap(x)) for p in ps],
        "last": [contrast(p, before) for p in ps],
        "trend": [contrast(p, lambda x, k: before(x, k) - gap(x)) for p in ps],
        "next_minus_last": [contrast(p, lambda x, k: after(x, k) - before(x, k)) for p in ps],
    }
    for start in [0, 35, 50, 100, 150, 200]:
        measures[str(start) + "_400"] = [difference(p, lambda r: area(r, start, 400)) for p in ps]
    earlier = []
    for p in ps:
        xs = [z for z in p.controls if z.start < p.c.start]
        if xs:
            z = min(
                xs,
                key=lambda z: (
                    max(gap(p.c), gap(z)) / min(gap(p.c), gap(z)),
                    p.c.start - z.start,
                    z.line,
                ),
            )
            earlier.append(difference(p._replace(controls=(z,))))
    measures["earlier_one"] = earlier
    for name, values in measures.items():
        yield dict(
            panel=label,
            measure=name,
            n=len(values),
            mean=mean(values) / SCALE if values else None,
            positive=sum(x > 0 for x in values),
            negative=sum(x < 0 for x in values),
            zero=values.count(0),
        )


def main(root, out, workers, n):
    may = {i["name"]: (seq, span) for i, seq, span in sheets(root, "S04") if i["panel"] == "core"}
    by, mask = scene_set(may, False)
    pairs = [p for p in panel(by, mask) if p.controls]
    reverse = [p for p in panel(by, mask, anonymous=True) if p.controls and not p.c.focal]
    entries = [p for p in panel(scenes(read(root)[0]), wear()) if p.controls]
    obs = list(map(difference, pairs))
    write(out, "assignments", [exact(pairs, unique) for unique in (True, False)])
    changes = list(inspect_sets("May", pairs))
    for tag in ("140", "143"):
        changes.extend(
            inspect_sets("reverse_" + tag, [p for p in reverse if p.c.tag.startswith("sw" + tag)])
        )
    for tag in TAGS:
        changes.extend(inspect_sets(tag, [p for p in entries if p.c.tag == tag]))
    write(out, "signs", changes)
    rows = []
    with ProcessPoolExecutor(workers) as pool:
        for w in (200, 1000, 2000, 5000):
            rows.extend(local(pool, by, mask, obs, w, n))
            print(w, rows[-2]["as_high"], rows[-2]["signs"], flush=True)
    write(out, "local", rows)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    cmd.add_argument("--workers", type=int, default=3)
    cmd.add_argument("--worlds", type=int, default=9999)
    args = cmd.parse_args()
    main(args.data, args.out, args.workers, args.worlds)
