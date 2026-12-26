"""Replay actual schedules against displaced arrivals and inject known responses."""

import argparse
from collections import defaultdict, Counter
import concurrent.futures as cf
from functools import partial
from pathlib import Path
import random

import numpy as np

from pending import GROUP, S, MS, collect, panel, read, scenes, summary, wait, wear, write
from power import wilson

METHODS = ("reference", "unfair", "delay20", "delay40", "delay80", "break", "min3", "one_in_five")
EXTRA = ("after", "after_min3")


def move(x, dt):
    return x._replace(marks=tuple(t + dt for t in x.marks))


def displace(seq, generator):
    a = min(x.start for x in seq)
    duration = max(x.start for x in seq) + 2 * S - a
    offset = generator.randrange(1, duration)
    return [
        x if x.focal is True else move(x, (x.start - a + offset) % duration + a - x.start)
        for x in seq
    ]


def shift_world(by, i):
    generator = random.Random(25122581 + i)
    return {scene: displace(seq, generator) for scene, seq in by.items()}


def alter(pairs, method, i):
    """Only post-entry C marks change. A synthetic annotation rule may delete a row."""
    changes = {}
    rng = random.Random(25122591 + i)
    for p in pairs:
        t = p.c.marks
        k = p.k
        if method in EXTRA:
            while k < len(t) and t[k] - p.b.start < 100 * MS:
                k += 1
        if k >= len(t) or t[k] - p.b.start < 100 * MS:
            continue
        if method == "one_in_five" and rng.random() >= 0.2:
            continue
        if method.startswith("delay"):
            ms = int(method[5:])
            t = t[:k] + tuple(a + ms * MS for a in t[k:])
        else:
            t = t[:k]
        x = p.c._replace(marks=t)
        if len(t) < 3 and method in ("min3", "after_min3", "one_in_five"):
            x = None
        changes[p.c.line] = x
    return changes


def rebuild(by, changes):
    return {
        s: [
            changes.get(x.line, x)
            for x in seq
            if x.line not in changes or changes[x.line] is not None
        ]
        for s, seq in by.items()
    }


def whole(p):
    def total(x):
        r = wait(x, p.k, 0)
        return min(500 * MS, r) if r is not None else 500 * MS

    return 60 * total(p.c) - (60 // len(p.controls)) * sum(map(total, p.controls))


def measure(raw, changed, method, omit):
    selected = [p for p in raw if p.controls and p.c.tag != omit]
    s = summary(collect(selected))
    gaps = defaultdict(list)
    for p in selected:
        gaps[GROUP[p.c.tag]].append(whole(p))
    return dict(
        method=method,
        omit=omit or "",
        edits=len(changed),
        lost=sum(v is None for v in changed.values()),
        edited_cases=sum(p.c.line in changed for p in selected),
        whole=summary(gaps)["mean"],
        **s,
    )


def run_world(i, by, mask):
    if i >= 0:
        by = shift_world(by, i)
    original = list(panel(by, mask))
    out = []
    tag = {x.line: x.tag for seq in by.values() for x in seq}
    for method in METHODS if i >= 0 else METHODS + EXTRA:
        changes = {}
        if method == "reference":
            raw = original
        elif method == "unfair":
            raw = list(panel(by, mask, at_risk=False))
        else:
            changes = alter(original, method, i)
            raw = list(panel(rebuild(by, changes), mask))
        for omit in (None, "061b"):
            current = (
                changes if omit is None else {k: x for k, x in changes.items() if tag[k] != omit}
            )
            out.append(measure(raw, current, method, omit))
    return out


def describe(rows, obs):
    for col, one in zip(zip(*rows), obs, strict=False):
        if not all((r["method"], r["omit"]) == (one["method"], one["omit"]) for r in col):
            raise ValueError("unexpected row order")
        n = len(col)
        counts = Counter(x["verdict"] for x in col)
        low, high = wilson(counts["lead"] / n, n)
        result = dict(
            method=one["method"],
            omit=one["omit"],
            worlds=n,
            errors=0,
            leads=counts["lead"],
            low=low,
            high=high,
            fails=counts["fails"],
            unsupported=counts["unsupported"],
            unclear=counts["inconclusive"],
        )
        for key in ("edits", "lost", "edited_cases", "cases", "groups"):
            result[key] = float(np.mean([x[key] for x in col]))
        for metric in ("mean", "whole"):
            values = np.array([r[metric] for r in col if r[metric] is not None])
            low, med, high = np.quantile(values, [0.025, 0.5, 0.975])
            z = one[metric]
            tail = (1 + int(np.sum(abs(values - med) >= abs(z - med)))) / (len(values) + 1)
            for k, v in zip(
                ("n", "observed", "lo", "median", "hi", "tail"),
                (len(values), z, low, med, high, tail),
                strict=True,
            ):
                result[metric + "_" + k] = v
        yield result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--worlds", type=int, default=999)
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    by = scenes(read(args.data)[0])
    worker = partial(run_world, by=by, mask=wear())
    observed = worker(-1)
    write(args.out, "interventions", observed)
    with cf.ProcessPoolExecutor(args.workers) as pool:
        rows = list(pool.map(worker, range(args.worlds), chunksize=12))
    result = list(describe(rows, observed))
    for row in result[::2]:
        print(row["method"], row["leads"], round(row["mean_median"], 4))
    write(args.out, "shifts", result)


if __name__ == "__main__":
    main()
