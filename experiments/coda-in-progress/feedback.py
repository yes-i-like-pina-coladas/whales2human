"""Could each intervener itself have been a reaction to the preceding click?"""

import argparse
from pathlib import Path
from statistics import median

from clock import extra
from context import pressure, level
from flags import contact
from inside import Window, flow
from joint_time import triples
from news import select, history
from pending import MS, GROUP, read, panel, scenes, wear, write

LATENCIES = (0, 50, 100)
SPEEDS = (1450, 1560)


def decisions(rows, masks):
    for name, ks in [("entry", (2, 3, 4)), ("single", (1,))]:
        for p in panel(rows, masks, ks):
            if p.controls:
                yield name, p.c, p.k, p.b, 1
    for w in flow(rows, masks):
        if isinstance(w, Window):
            yield "interior", w.c, w.k, w.b, w.j + 1
    for o in select(rows, masks, {}):
        if history(o) == "eligible" and o.through:
            yield "opening", o.c, 1, o.b, 2
    for a, b, c in triples(rows, masks):
        if min(len(a.marks), len(b.marks)) < 2:
            continue
        for k, (u, v) in enumerate(zip(c.marks, c.marks[1:]), 1):
            if all(u < x.marks[1] < v for x in (a, b)):
                for q in (a, b):
                    yield "triple", c, k, q, 2


def delay(d):
    return max(d / 0.9999, d / 1.0001) + 15


def out_time(d):
    return max((c * d + 15 * abs(d) + 20000) / (c - 15) for c in SPEEDS)


def distance(g, t, r):
    a = max(c * g + 15 * abs(g) + 40000 - (c - 15) * r for c in SPEEDS)
    if t is not None:
        b = max((c + 15) * t + 40000 - 2 * c * r for c in SPEEDS)
        a = min(a, b)
    return a / 2000


def loop(before, after, start_extra=0.0, cue_extra=0.0):
    g = delay(before) + start_extra
    forward = out_time(g)
    total = second = ceiling = None
    if after is not None:
        total = delay(before + after) + start_extra + 10 / 1.45
        second = delay(after) + cue_extra + 20 / 1.435
        ceiling = min(forward, second, total / 2)
    result = dict(
        before=before, after=after, first=forward, second=second, total=total, limit=ceiling
    )
    for r in LATENCIES:
        ok = (forward if ceiling is None else ceiling) >= r
        result[f"distance_{r}"] = max(0, distance(g, total, r)) if ok else None
    return result


def examples(rows, masks, near, signals):
    for name, c, k, b, j in decisions(rows, masks):
        v = c.marks[k - 1]
        z = b.marks[j - 1]
        a = (z - v) / MS
        h = (c.marks[k] - z) / MS if len(c.marks) > k and c.marks[k] <= masks[c.tag][1] else None
        assert a > 0
        base = dict(
            panel=name,
            tag=c.tag,
            C=c.line,
            k=k,
            B=b.line,
            j=j,
            clear=int(c.line not in near and b.line not in near),
        )
        yield dict(**base, model="direct", **loop(a, h))
        p, q = level(signals, c.tag, v), level(signals, c.tag, z)
        if p is not None and (h is None or q is not None):
            yield dict(
                **base, model="surface", **loop(a, h, extra(p), extra(q) if q is not None else 0)
            )


def stats(rows):
    for name in sorted({r["panel"] for r in rows}):
        for model in ("direct", "surface"):
            for screen in (0, 1):
                group = [
                    r
                    for r in rows
                    if r["panel"] == name and r["model"] == model and r["clear"] >= screen
                ]
                later = [r for r in group if r["after"] is not None]
                for r in LATENCIES:
                    eligible = [x[f"distance_{r}"] for x in later if x["limit"] >= r]
                    yield dict(
                        panel=name,
                        model=model,
                        clear=screen,
                        latency=r,
                        windows=len(group),
                        groups=len({GROUP[x["tag"]] for x in group}),
                        returned=len(later),
                        out_too_fast=sum(x["first"] < r for x in group),
                        back_too_fast=sum(x["second"] < r for x in later),
                        loop_too_fast=len(later) - len(eligible),
                        allowed=len(eligible),
                        one_way=sum(x["second"] >= r > x["first"] for x in later),
                        median_max=median(eligible) if eligible else None,
                        **{f"within_{d}": sum(z <= d for z in eligible) for d in (10, 25, 50, 100)},
                    )


def run(root, out):
    calls = read(root)[0]
    table = list(examples(scenes(calls), wear(), contact(calls, 10)[0], pressure(root)))
    write(out, "feedback", table)
    write(out, "feedback_summary", stats(table))
    print("Maximum processing time at 69 ms", out_time(delay(69)))


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
