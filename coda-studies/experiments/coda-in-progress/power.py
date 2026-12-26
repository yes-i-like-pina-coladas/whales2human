"""Artificial scenes only. See power-plan.md. No study data required."""

import argparse
from collections import Counter
import concurrent.futures as cf
from itertools import accumulate
from math import sqrt
from pathlib import Path
import random

from pending import Call, MS, collect, panel, summary, write

SCENARIOS = dict(
    standard=[4] * 11,
    few=[4] * 6,
    dominant=[20] + [1] * 10,
    small=[1] * 10,
    expanded=[8] * 14,
    noisy=[4] * 11,
)
DELAY = (0, 10, 20, 40, 80)


def make_world(seed, scenario):
    sizes = SCENARIOS[scenario]
    loss, jitter = (0.25, 10) if scenario == "noisy" else (0.05, 2)
    rng = random.Random(25122500 + seed)

    def noise():
        return round(rng.uniform(-jitter, jitter))

    effects = [rng.gauss(0, 12) for _ in range(4)]
    scenes = {}
    changed = {}
    masks = {d: (0, 1_000_000 * MS) for d in range(len(sizes))}
    for d, length in enumerate(sizes):
        base = 230 + effects[d % 4] + rng.gauss(0, 12)
        for j in range(length):
            m = max(120, base + rng.gauss(0, 40))
            scene = d, j
            rows = scenes[scene] = []
            for i in range(10):
                line = 1000 * d + 20 * j + 2 * i
                start = 50000 * j + 10000 + 4000 * i
                short = rng.random() < 0.25
                gaps = [
                    max(60, round(rng.gauss(m, 18) * (0.6 if short and h >= 2 else 1)))
                    for h in range(4)
                ]
                stop = rng.random()
                n = 3 if stop < 0.05 else 4 if stop < 0.10 else 5
                t = list(accumulate(gaps, initial=start))[:n]
                enter = None
                if rng.random() < 0.25:
                    k = rng.choices((2, 3, 4), (0.5, 0.3, 0.2))[0]
                    if k <= n:
                        enter = t[k - 1] + round(rng.uniform(35, 250))
                keepc, keepb = rng.random() >= loss, rng.random() >= loss
                marks = tuple((a + noise()) * MS for a in t)
                err = [noise() for _ in range(3)]
                if keepc:
                    rows.append(Call(line, scene, 1, True, marks))
                    if enter is not None:
                        step = next((h for h, a in enumerate(t) if a > enter), len(t))
                        if step < len(t) and t[step] - enter >= 100:
                            changed[line] = step
                if keepb and enter is not None:
                    b = tuple((enter + h * 200 + e) * MS for h, e in enumerate(err))
                    rows.append(Call(line + 1, scene, 2, False, b))
    return scenes, changed, masks


def plant(scenes, changed, ms):
    if not ms:
        return scenes

    def move(c):
        k = changed.get(c.line)
        if k is None:
            return c
        t = c.marks
        return c._replace(marks=t[:k] + tuple(a + ms * MS for a in t[k:]))

    return {s: [move(c) for c in rows] for s, rows in scenes.items()}


def simulate(args):
    scenario, seed = args
    scenes, changed, masks = make_world(seed, scenario)
    groups = {d: d for d in masks}
    out = []
    for ms in DELAY:
        by = plant(scenes, changed, ms)
        selected = [p for p in panel(by, masks) if p.controls]
        s = summary(collect(selected, groups))
        moved = sum(changed.get(p.c.line) == p.k for p in selected)
        out.append((s["verdict"], s["cases"], s["groups"], s["mean"], moved))
    return out


def wilson(p, n, z=1.959963984540054):
    center = (p + z * z / (2 * n)) / (1 + z * z / n)
    half = z * sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return center - half, center + half


def process(scenario, n, pool):
    runs = list(pool.map(simulate, ((scenario, i) for i in range(n)), chunksize=12))
    for ms, col in zip(DELAY, zip(*runs), strict=True):
        counts = Counter(r[0] for r in col)
        low, high = wilson(counts["lead"] / n, n)
        scored = [r for r in col if r[3] is not None]
        yield dict(
            scenario=scenario,
            added_ms=ms,
            worlds=n,
            errors=0,
            unscored=n - len(scored),
            unsupported=counts["unsupported"],
            cases=sum(r[1] for r in col) / n,
            groups=sum(r[2] for r in col) / n,
            moved_ms=sum(ms * r[4] / r[1] for r in scored) / len(scored),
            mean=sum(r[3] for r in scored) / len(scored),
            leads=counts["lead"],
            rate_low=low,
            rate_high=high,
            fails=counts["fails"],
            unclear=counts["inconclusive"],
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--worlds", type=int, default=1000)
    args = parser.parse_args()
    res = []
    with cf.ProcessPoolExecutor(args.workers) as pool:
        for scenario in SCENARIOS:
            batch = list(process(scenario, args.worlds, pool))
            print(scenario, "leads", [r["leads"] for r in batch], flush=True)
            res.extend(batch)
    write(args.out, "power", res)


if __name__ == "__main__":
    main()
