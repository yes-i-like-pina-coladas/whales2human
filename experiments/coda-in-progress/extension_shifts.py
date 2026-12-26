"""Schedule checks with recorded and injected sixth marks."""

import argparse
from collections import defaultdict
import concurrent.futures as cf
from functools import partial
from pathlib import Path
import random
from statistics import median

from extension import collect, valid, effect
from pending import MS, read, scenes, wear, write
from replay import move, shift_world
from tiny import alter


def local(by, i):
    rng = random.Random(25122581 + i)
    displaced = {}
    for key, rows in by.items():
        delta = rng.randint(-200 * MS, 200 * MS)
        displaced[key] = [x if x.focal is True else move(x, delta) for x in rows]
    return displaced


def evaluate(by, masks, i):
    entry, fifth = collect(by, masks)
    arms = {
        "entry": [p for p in entry if valid(p, masks, "entry")],
        "fifth": [p for p in fifth if valid(p, masks, "fifth")],
    }
    rng = random.Random(25122591 + i)
    extend = [p.c.line for p in fifth if len(p.c.marks) == 5]
    some = {j for j in extend if rng.random() < 0.2}
    comparisons = {}
    # A sixth click cannot affect risk at clicks 2-4 or 5. Controls and
    # order of starts stay fixed. Test this shortcut by full regeneration.
    for name, insert in [("none", set()), ("all", set(extend)), ("some", some)]:
        check = {}
        for arm, pairs in arms.items():
            r = effect(pairs, arm, insert=insert)
            check[arm] = (r["mean"], r["cases"], r["verdict"] == "passes")
        if i < 3 and insert:
            alt = {
                key: [
                    x
                    if x.line not in insert
                    else x._replace(marks=(*x.marks, x.marks[-1] + 150 * MS))
                    for x in rows
                ]
                for key, rows in by.items()
            }
            for arm, pairs in zip(arms, collect(alt, masks), strict=True):
                complete = [p for p in pairs if valid(p, masks, arm)]
                r = effect(complete, arm)
                assert check[arm] == (r["mean"], r["cases"], r["verdict"] == "passes")
        comparisons[name] = (len(insert), check)
    return comparisons


def simulate(i, by, masks):
    return {
        method: evaluate(world(by, i), masks, i)
        for method, world in (("scene", shift_world), ("local", local))
    }


def run(root, out, worlds, workers):
    masks = wear()
    by = scenes(alter(x, "first") for x in read(root)[0])
    actual = evaluate(by, masks, 0)["none"][1]
    pool = defaultdict(list)
    with cf.ProcessPoolExecutor(max_workers=workers) as p:
        for res in p.map(partial(simulate, by=by, masks=masks), range(worlds), chunksize=12):
            for mode, groups in res.items():
                for change, (n, stats) in groups.items():
                    both = all(z[2] for z in stats.values())
                    for arm, (value, cases, yes) in stats.items():
                        pool[mode, change, arm].append((n, cases, value, yes, both))
    rows = []
    for (mode, change, arm), values in pool.items():
        xs = sorted(v for n, c, v, y, z in values if v is not None)
        n = len(xs)
        boundary = actual[arm][0]
        rows.append(
            dict(
                mode=mode,
                insert=change,
                at=arm,
                worlds=worlds,
                valid=n,
                observed=boundary,
                inserted=median(a[0] for a in values),
                cases=median(a[1] for a in values),
                p025=xs[round(0.025 * (n - 1))],
                center=median(xs),
                p975=xs[round(0.975 * (n - 1))],
                upper=(1 + sum(x >= boundary for x in xs)) / (n + 1),
                leads=sum(int(a[3]) for a in values),
                joint=sum(int(a[4]) for a in values),
            )
        )
    write(out, "extension_shifts", rows)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    cmd.add_argument("--worlds", type=int, default=999)
    cmd.add_argument("--workers", type=int, default=3)
    args = cmd.parse_args()
    run(args.data, args.out, args.worlds, args.workers)
