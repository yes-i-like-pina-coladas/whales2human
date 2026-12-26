"""What does timing add once an intervening click is known?"""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from statistics import mean

from archive import sheets, scene_set
from clock import lead, span
from context import pressure, flag_table, similar_gaps, reblock
from inside import Library, flow, clip
from news import U, hindsight
from pending import MS, S, TAGS, GROUP, read, scenes, summary, wear, write

FLOORS = (150, 186, 236, 286, 386)


def losses(v, floor=150):
    lo = floor * U
    a = clip(v.m + v.innovation // 2)
    b = clip(v.m - v.innovation // 2)
    top = clip(v.m + v.innovation)
    y = max(lo, v.y)
    oracle = max(min(v.m, top), min(max(v.m, top), y))
    return tuple(abs(max(lo, x) - y) for x in (v.m, a, b, v.direct, v.last, oracle))


def assess(sample, floor=150):
    by = defaultdict(list)
    gains = defaultdict(list)
    for e in sample:
        errors = losses(e.v, floor)
        by[e.v.group].append(errors)
        gains[e.v.group].append(60 * (errors[0] - errors[1]))
    ans = summary(gains, U, 1)
    result = {
        k: None
        for k in (
            "own",
            "update",
            "reverse",
            "whole_gap",
            "last",
            "oracle_gain",
            "best_gain",
            "weight",
        )
    }
    if sample:
        for i, k in enumerate(("own", "update", "reverse", "whole_gap", "last", "oracle_gain")):
            result[k] = mean(mean(x[i] for x in group) for group in by.values()) / U
        result["oracle_gain"] = result["own"] - result["oracle_gain"]
        result["best_gain"], result["weight"] = hindsight([e.v for e in sample], floor)
        if ans["verdict"] == "lead" and result["update"] >= min(
            result[k] for k in ("reverse", "whole_gap", "last")
        ):
            ans["verdict"] = "inconclusive"
    return dict(
        **ans,
        **result,
        pending=sum(e.v.y > floor * U for e in sample),
        absent=sum(e.w.k >= len(e.w.c.marks) for e in sample),
        Crows=len({e.w.c.line for e in sample}),
        Brows=len({e.w.b.line for e in sample}),
        distinct_B_marks=len({(e.w.b.line, e.w.j) for e in sample}),
    )


def screens(sample, flags):
    def first(key):
        used = set()
        for e in sorted(sample, key=lambda x: (x.w.t, x.w.c.line)):
            i = key(e.w)
            if i not in used:
                used.add(i)
                yield e

    shared = flags["ms2"] | flags["review"]

    def joint(w):
        return (
            (not shared.isdisjoint([w.b.line, w.c.line]))
            or (not flags["old"].isdisjoint([w.b.line, w.c.line]))
            or (abs(w.b.start - w.c.start) <= 2 * S and similar_gaps(w.b, w.c, 10))
        )

    yield "first_C", list(first(lambda w: w.c.line))
    yield "first_B_mark", list(first(lambda w: (w.b.line, w.j)))
    yield "no_shared", [e for e in sample if shared.isdisjoint([e.w.b.line, e.w.c.line])]
    yield "joint", [e for e in sample if not joint(e.w)]
    yield "earlier", [e for e in sample if e.w.c.tag in TAGS[:7]]
    yield "later", [e for e in sample if e.w.c.tag in TAGS[7:]]
    for key in sorted({e.v.group for e in sample}):
        yield "only_" + key, [e for e in sample if e.v.group == key]
        yield "omit_" + key, [e for e in sample if e.v.group != key]
    for k in (2, 3, 4):
        yield f"k{k}", [e for e in sample if e.w.k == k]
    for j in (2, 3, 4, 5):
        yield f"j{j}", [e for e in sample if e.w.j == j]
    for name, pred in [
        ("B first", lambda w: w.b.start < w.c.start),
        ("C first", lambda w: w.b.start > w.c.start),
        ("together", lambda w: w.b.start == w.c.start),
    ]:
        yield name, [e for e in sample if pred(e.w)]


def rotated(data, equal=True):
    blocks = defaultdict(list)
    for e in data:
        w = e.w
        key = (w.c.scene, w.b.role)
        blocks[key + ((w.k, w.j) if equal else ())].append(e)
    groups = defaultdict(list)
    n = 0
    for block in blocks.values():
        if len(block) < 2:
            continue
        n += 1
        for e in block:
            v = e.v
            ref, update, *_ = losses(v)
            others = mean(
                Fraction(losses(v._replace(innovation=o.v.innovation))[1])
                for o in block
                if o is not e
            )
            groups[v.group].append((ref - update, ref - others, others - update))

    def avg(j):
        return (
            float(mean(mean(x[j] for x in part) for part in groups.values()) / U)
            if groups
            else None
        )

    return dict(
        rule="ordinals" if equal else "role",
        numbers=sum(map(len, groups.values())),
        blocks=n,
        groups=len(groups),
        observed=avg(0),
        reassigned=avg(1),
        difference=avg(2),
    )


def rowmean(data):
    sums = defaultdict(lambda: defaultdict(list))
    for e in data:
        a, b, *_ = losses(e.v)
        sums[e.v.group][e.w.c.line].append(Fraction(a - b, U))
    scores = {g: mean(mean(v) for v in group.values()) for g, group in sums.items()}
    for group, s in sorted(scores.items()):
        yield dict(group=group, rows=len(sums[group]), gain=float(s))
    if scores:
        yield dict(
            group="all", rows=sum(map(len, sums.values())), gain=float(mean(scores.values()))
        )


def timing(w, signals):
    if len(w.c.marks) <= w.k:
        return (None,) * 4
    a, b = w.b.marks[w.j], w.c.marks[w.k]
    return (*lead(a, b), *(span(w.c.tag, a, b, signals) if signals is not None else (None, None)))


def record(e, signals):
    w, nc, nb, v = e
    a, b, *_ = losses(v)
    low, high, lo, hi = timing(w, signals)
    return dict(
        tag=w.c.tag,
        group=v.group,
        C=w.c.line,
        k=w.k,
        B=w.b.line,
        j=w.j,
        L=w.lag / MS,
        X=w.x / MS,
        H=w.x / MS - v.innovation / U,
        Y=v.y / U,
        listed=int(len(w.c.marks) > w.k),
        M=v.m / U,
        update=clip(v.m + v.innovation // 2) / U,
        gain=(a - b) / U,
        nc=nc,
        nb=nb,
        low=low,
        high=high,
        echo_low=lo,
        echo_high=hi,
    )


def clock(data, signals):
    for path, index in [("direct", 0), ("surface", 2)]:
        for r in [0, 50, 100, 150, 200]:
            count = Counter()
            for e in data:
                lwr, hgr = timing(e.w, signals)[index : index + 2]
                key = (
                    "absent"
                    if len(e.w.c.marks) <= e.w.k
                    else "unknown"
                    if lwr is None
                    else "late"
                    if hgr < r
                    else "enough"
                    if lwr >= r
                    else "uncertain"
                )
                count[key] += 1
            yield dict(
                path=path,
                ms=r,
                late=count["late"],
                uncertain=count["uncertain"],
                enough=count["enough"],
                absent=count["absent"],
                unknown=count["unknown"],
            )


def selected(by, masks, label, counts):
    obs = []
    drop = Counter()
    for w in flow(by, masks):
        if isinstance(w, str):
            drop[w] += 1
        else:
            obs.append(w)
    counts.extend(dict(source=label, reason=k, windows=v) for k, v in drop.items())
    counts.append(dict(source=label, reason="eligible", windows=len(obs)))
    return obs


def run(root, out):
    calls, broken = read(root)
    flags, _, meta = flag_table(root, calls, broken)
    signals = pressure(root)
    by = scenes(calls)
    masks = wear()
    counts, stats, details, alignment, weighted = [], [], [], [], []
    windows = selected(by, masks, "primary", counts)
    other, mask = scene_set(
        {r["name"]: (seq, span) for r, seq, span in sheets(root, "S04") if r["panel"] == "core"},
        False,
    )
    may = selected(other, mask, "May", counts)
    refs = Library(by, masks, windows, GROUP)
    units = Library(by, masks, windows, reblock(meta, False))
    for name, library, sample, groups in [
        ("primary", refs, windows, GROUP),
        ("recurrent", units, windows, GROUP),
        ("May", refs, may, {k: "May" for k in mask}),
    ]:
        for shared in (False, True):
            forecasts = library.score(sample, groups, shared)
            method = "joint" if shared else "separate"

            def report(key, pool, floor):
                ans = assess(pool, floor)
                if (name, method, key, floor) != ("primary", "separate", "all", 150):
                    ans["verdict"] = "descriptive"
                stats.append(dict(source=name, method=method, subset=key, floor=floor, **ans))

            for floor in FLOORS:
                report("all", forecasts, floor)
            if name == "primary" and not shared:
                for key, sub in screens(forecasts, flags):
                    report(key, sub, 150)
                write(out, "inside_clock", clock(forecasts, signals))
            if name == "primary":
                alignment.extend(
                    dict(method=method, **rotated(forecasts, eq)) for eq in (True, False)
                )
                weighted.extend(dict(method=method, **x) for x in rowmean(forecasts))
            details.extend(
                dict(source=name, method=method, **record(e, None if name == "May" else signals))
                for e in forecasts
            )
    for name, seq in [
        ("scores", stats),
        ("cases", details),
        ("rotated", alignment),
        ("rows", weighted),
        ("coverage", counts),
    ]:
        write(out, "inside_" + name, seq)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
