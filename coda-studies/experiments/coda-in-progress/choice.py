"""Post-score tests of ordinary rhythm choices and onset timing in May."""

import argparse
import concurrent.futures as cf
from functools import partial
from pathlib import Path
import random
from statistics import mean

import numpy as np

from archive import sheets, birth, chain, scene_set
from context import setting
from clock import lead
from news import gap
from pending import GROUP, S, MS, panel, controls, wait, difference, area, read, scenes, wear, write
from replay import move
from score import compare


def long(x):
    return int(10 * (x.marks[2] - x.marks[1]) >= 7 * gap(x)) if len(x.marks) >= 3 else None


def candidate(x):
    return len(x.marks) >= 2 and 300 * MS <= gap(x) <= 600 * MS


def twin(p, x):
    return candidate(x) and 5 * p.u <= 2 * gap(x)


def prior(seq, x):
    choices = [
        c
        for c in seq
        if c.role == x.role
        and c.focal == x.focal
        and c.start >= x.start - 60 * S
        and len(c.marks) > 2
        and c.marks[2] < x.start
        and candidate(c)
    ]
    return long(max(choices, key=lambda c: (c.start, -c.line))) if choices else None


def spare(p, x):
    return lead(p.u, gap(x) / 2)[0] >= 50


def stages(name, by, mask, groups, tagged, **opts):
    matched = [p for p in panel(by, mask, ks=(2,), **opts) if p.controls and twin(p, p.c)]
    for condition in ["all", "prior", "time50"] if tagged else ["all", "prior"]:

        def available(p, x):
            return twin(p, x) and (condition != "time50" or spare(p, x))

        stat = {}
        pool = []
        for p in matched:
            if not available(p, p.c):
                continue
            seq = by[p.c.scene]
            chosen = [x for x in p.controls if available(p, x)]
            if condition == "prior":
                same = [
                    x for x in chosen if x.start < p.c.start and prior(seq, x) == prior(seq, p.c)
                ]
                chosen = sorted(same, key=lambda x: (-x.start, x.line))[:1]
            if not chosen:
                continue
            stat[p.c.line] = len(chosen)
            known = [x for x in chosen if long(x) is not None]
            if known and long(p.c) is not None:
                pool.append(p._replace(controls=tuple(known)))
        # The binary outcome is indexed by row rather than by a waiting time.
        sets = {}
        for p in pool:
            g = groups[p.c.tag]
            sets.setdefault(g, []).append((long(p.c), mean(long(x) for x in p.controls)))
        if sets:
            a, b = [mean(mean(x[j] for x in v) for v in sets.values()) for j in (0, 1)]
        else:
            a = b = None
        ds = [mean(u - v for u, v in row) for row in sets.values()]
        leave = [mean(ds[:j] + ds[j + 1 :]) * 100 for j in range(len(ds))] if len(ds) > 1 else []
        yield dict(
            panel=name,
            condition=condition,
            candidates=len(matched),
            eligible=len(stat),
            scored=len(pool),
            groups=len(sets),
            long=sum(long(p.c) for p in pool),
            both_controls=sum(len({long(x) for x in p.controls}) > 1 for p in pool),
            both_in_set=sum(any(long(x) != long(p.c) for x in p.controls) for p in pool),
            entry=a,
            control=b,
            delta_points=100 * (a - b) if pool else None,
            omit_min=min(leave) if leave else None,
            omit_max=max(leave) if leave else None,
        )


def facts(p):
    def bounds(index, mark):
        if len(p.b.marks) <= index or mark is None:
            return None, None
        return lead(p.b.marks[index], mark)

    q = p.c.marks[1] + gap(p.c) / 2
    t = p.c.marks[2] if len(p.c.marks) > 2 else None
    status = long(p.c)

    def delta(x):
        return (area(wait(p.c, p.k, p.u)) - area(wait(x, p.k, p.u))) / MS

    others = [x for x in p.controls if long(x) != status and long(x) is not None]
    rest = [x for x in p.controls if x not in others]
    n = len(p.controls)
    row = dict(
        file=p.c.tag,
        C=p.c.line,
        B=p.b.line,
        kind=status,
        controls=n,
        opposite=len(others),
        delta=difference(p) / (60 * MS),
        opposite_ms=sum(map(delta, others)) / n,
        other_ms=sum(map(delta, rest)) / n,
    )
    for k in range(2):
        for label, target in (("fast", q), ("actual", t)):
            lo, hi = bounds(k, target)
            row[f"B{k + 1}_{label}_lo"] = lo
            row[f"B{k + 1}_{label}_hi"] = hi
    return row


def variants(pairs, by, mask, group):
    yield compare("base", pairs, groups=group)
    for key in ["one", "earlier", "first_5pc", "activity", "same_outcome"]:
        selected = []
        for p in pairs:
            seq = sorted(by[p.c.scene], key=lambda x: (x.start, x.line))
            opts = controls(p, seq, mask[p.c.tag])
            if key == "one":
                opts = opts[:1]
            if key == "earlier":
                opts = [x for x in opts if x.start < p.c.start]
            if key == "first_5pc":
                opts = [x for x in opts if 20 * max(gap(x), gap(p.c)) <= 21 * min(gap(x), gap(p.c))]
            if key == "activity":
                a, b, _ = setting(seq, p.c)
                opts = [
                    x
                    for x in opts
                    if abs(setting(seq, x)[0] - a) <= 1 and abs(setting(seq, x)[1] - b) <= 1
                ]
            if key == "same_outcome":
                if p.k != 2 or long(p.c) is None:
                    continue
                opts = [x for x in p.controls if long(x) == long(p.c)]
            if opts:
                selected.append(p._replace(controls=tuple(opts[:5])))
        yield compare(key, selected, groups=group)
    for t in sorted({p.c.tag for p in pairs}):
        yield compare("omit_" + t, [p for p in pairs if p.c.tag != t], groups=group)
    for line in sorted({p.c.line for p in pairs}):
        yield compare("omit_" + str(line), [p for p in pairs if p.c.line != line], groups=group)
    for k in (2, 3, 4):
        yield compare("k" + str(k), [p for p in pairs if p.k == k], groups=group)
    yield compare("omit_both", [p for p in pairs if p.c.line not in (70018, 110062)], groups=group)


def test_draw(i, by, mask):
    rng = random.Random(25122597 + i)
    moved = {}
    for s, seq in sorted(by.items()):
        width = mask[s[0]][1]
        delta = rng.randrange(1, width)
        moved[s] = [x if x.focal else move(x, (x.start + delta) % width - x.start) for x in seq]
    vals = [difference(p) for p in panel(moved, mask) if p.controls]
    return (
        len(vals),
        sum(v > 0 for v in vals),
        sum(v < 0 for v in vals),
        mean(vals) / (60 * MS) if vals else None,
    )


def shift(by, mask, workers, n):
    obs = [difference(p) for p in panel(by, mask) if p.controls]
    with cf.ProcessPoolExecutor(workers) as pool:
        x = list(pool.map(partial(test_draw, by=by, mask=mask), range(n), chunksize=100))
    target = mean(obs) / (60 * MS)
    for restriction in ("all", "same_or_more"):
        subset = [
            v
            for count, pos, neg, v in x
            if v is not None and (restriction == "all" or count >= len(obs))
        ]
        signs = sum(
            neg == 0
            and pos >= sum(v > 0 for v in obs)
            and (restriction == "all" or count >= len(obs))
            for count, pos, neg, v in x
        )
        lo, med, hi = np.quantile(subset, [0.025, 0.50, 0.975]) if subset else (None, None, None)
        yield dict(
            panel=restriction,
            worlds=n,
            scored=len(subset),
            no_cases=sum(not v[0] for v in x),
            observed=target,
            n=len(obs),
            wins=sum(v > 0 for v in obs),
            loss=sum(v < 0 for v in obs),
            low=lo,
            median=med,
            high=hi,
            as_high=sum(v >= target for v in subset),
            signs=signs,
        )


def run(root, out, n, jobs):
    dswp = scenes(read(root)[0])
    may = {i["name"]: (seq, span) for i, seq, span in sheets(root, "S04") if i["panel"] == "core"}
    remote = {
        i["name"]: (seq, span) for i, seq, span in sheets(root, "Remote") if i["panel"] == "remote"
    }
    natal = birth(root)
    by, mask = scene_set(may, False)
    merged = dict.fromkeys(may, "may")
    pairs = [p for p in panel(by, mask) if p.controls]
    write(out, "may_variants", variants(pairs, by, mask, merged))
    write(out, "may_choices", (facts(p) for p in pairs if p.k == 2))
    results = []
    for name, rows, win, groups, tagged, opts in (
        ("wearer", dswp, wear(), GROUP, True, {}),
        ("all", dswp, wear(), GROUP, False, dict(anonymous=True)),
        ("may", by, mask, merged, True, {}),
        ("may_both", by, mask, merged, False, dict(anonymous=True)),
        (
            "remote",
            *scene_set(remote, True),
            chain(remote),
            False,
            dict(anonymous=True, unassigned=True),
        ),
        (
            "birth",
            *scene_set(natal, False),
            dict.fromkeys(natal, "birth"),
            False,
            dict(anonymous=True),
        ),
    ):
        results.extend(stages(name, rows, win, groups, tagged, **opts))
    write(out, "choices", results)
    write(out, "may_shifts", shift(by, mask, jobs, n))


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    cmd.add_argument("--worlds", type=int, default=9999)
    cmd.add_argument("--workers", type=int, default=3)
    args = cmd.parse_args()
    run(args.data, args.out, args.worlds, args.workers)
