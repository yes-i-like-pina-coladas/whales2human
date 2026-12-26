"""Rebuild pre-return opportunities and neighbors for each displaced schedule."""

from argparse import ArgumentParser
from collections import Counter
import concurrent.futures as cf
from functools import partial
from pathlib import Path
from statistics import median

from early import cases, selection, forecast, result, gate, BEFORE
from extension_shifts import local
from flags import contact
from pending import read, scenes, wear, write
from replay import shift_world
from tiny import alter


def evaluate(by, masks):
    windows = cases(by, masks)
    pairs = selection(windows, windows)
    near = contact([x for r in by.values() for x in r], 10)[0]
    trials = [forecast(w, xs) for w, xs in pairs]
    main = result(trials)
    pre = result([forecast(w, xs, BEFORE) for w, xs in pairs])
    clean = result([x for x in trials if x.w.c.line not in near and x.w.b.line not in near])
    return dict(
        cases=main["cases"],
        arrivals=main["present"],
        gain=main["mean"],
        pooled=main["pooled"],
        before=pre["mean"],
        clear=clean["mean"],
        gate=gate(main, pre, clean),
    )


def shift(i, by, masks):
    return [
        dict(method=method, world=i, **evaluate(world(by, i), masks))
        for method, world in (("local", local), ("scene", shift_world))
    ]


def run(root, out, worlds, workers):
    masks = wear()
    by = scenes(alter(x, "first") for x in read(root)[0])
    actual = evaluate(by, masks)
    with cf.ProcessPoolExecutor(max_workers=workers) as p:
        records = [
            r
            for pair in p.map(partial(shift, by=by, masks=masks), range(worlds), chunksize=2)
            for r in pair
        ]
    write(out, "early_worlds", records)
    stats = []
    for mode in ("local", "scene"):
        rows = [r for r in records if r["method"] == mode]
        reasons = Counter(r["gate"] for r in rows)
        for key in ("cases", "arrivals", "gain", "pooled", "before", "clear"):
            vals = sorted(r[key] for r in rows if r[key] is not None)
            n = len(vals)
            stats.append(
                dict(
                    method=mode,
                    score=key,
                    worlds=worlds,
                    scored=n,
                    observed=actual[key],
                    lower=vals[n // 40],
                    median=median(vals),
                    upper=vals[-1 - n // 40],
                    ge=sum(v >= actual[key] for v in vals),
                    passes=reasons["passes"],
                )
            )
    write(out, "early_shifts", stats)


if __name__ == "__main__":
    cmd = ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    cmd.add_argument("--worlds", type=int, default=199)
    cmd.add_argument("--workers", type=int, default=3)
    args = cmd.parse_args()
    run(args.data, args.out, args.worlds, args.workers)
