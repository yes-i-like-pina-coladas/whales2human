"""Observed scores for the original risk-set comparison."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean

from pending import (
    DATES,
    GROUP,
    MS,
    TAGS,
    area,
    collect,
    difference,
    panel,
    read,
    scenes,
    summary,
    wait,
    wear,
    write,
)

PANELS = {
    "wearer": {},
    "unfair": {"at_risk": False},
    "all": {"anonymous": True},
    "opening": {"ks": (1,)},
    "opening_all": {"ks": (1,), "anonymous": True},
}
WINDOWS = [
    ("ms_100_400", area, MS),
    ("ms_0_35", lambda r: area(r, 0, 35), MS),
    ("ms_0_100", lambda r: area(r, 0, 100), MS),
    ("unlisted", lambda r: int(r is None), 1),
]
for h in range(50, 401, 50):
    WINDOWS.append((f"pending_{h}", lambda r, h=h: int(r is None or r > h * MS), 1))


def arms(pairs, measure=area, div=MS, groups=GROUP):
    """Mean of means. Each exposure has weight one within a group."""
    a, b = defaultdict(list), defaultdict(list)
    for p in pairs:
        g = groups[p.c.tag]
        a[g].append(measure(wait(p.c, p.k, p.u)))
        b[g].append(mean(measure(wait(x, p.k, p.u)) for x in p.controls))
    if not a:
        return None, None
    return mean(map(mean, a.values())) / div, mean(map(mean, b.values())) / div


def compare(name, pairs, measure=area, div=MS, groups=GROUP):
    s = summary(collect(pairs, groups, measure), div)
    a, b = arms(pairs, measure, div, groups)
    return dict(panel=name, entry=a, control=b, **s)


def detail(p, name, broken):
    return dict(
        panel=name,
        tag=p.c.tag,
        group=GROUP[p.c.tag],
        recipient=p.c.line,
        entry=p.b.line,
        k=p.k,
        elapsed_ms=p.u / MS,
        controls=",".join(str(x.line) for x in p.controls),
        broken=",".join(str(x.line) for x in (p.c, p.b, *p.controls) if x.line in broken),
        more=int(len(p.c.marks) > p.k),
        measure=area(wait(p.c, p.k, p.u)) / MS,
        difference=difference(p) / (60 * MS) if p.controls else None,
    )


def dates(name, raw, matched, groups=GROUP, tags=TAGS):
    for t in tags:
        e = [p for p in raw if p.c.tag == t]
        x = [p for p in matched if p.c.tag == t]
        a, b = arms(x, groups=groups)
        yield dict(
            panel=name,
            tag=t,
            date=DATES.get(t),
            group=groups[t],
            eligible=len(e),
            matched=len(x),
            scenes=len({p.c.scene for p in x}),
            entry_rows=len({p.b.line for p in x}),
            no_next=sum(len(p.c.marks) == p.k for p in x),
            alt_rows=len({z.line for p in x for z in p.controls}),
            entry=a,
            control=b,
            delta=a - b if x else None,
        )


def curves(name, matched, groups=GROUP):
    for key, fn, div in WINDOWS:
        s = compare(name, matched, fn, div, groups)
        del s["verdict"]
        yield dict(measure=key, **s)


def run(root, out):
    calls, broken = read(root)
    masks = wear()
    by = scenes(calls)
    logs, decisions, main, day, curve, dropped = [], [], [], [], [], []
    for name, options in PANELS.items():
        log = {}
        raw = list(panel(by, masks, log=log, **options))
        matched = [p for p in raw if p.controls]
        for reason, n in Counter(log.values()).items():
            logs.append(dict(panel=name, reason=reason, count=n))
        logs.append(dict(panel=name, reason="other view", count=len(calls) - len(log)))
        decisions.extend(detail(p, name, broken) for p in raw)
        day.extend(dates(name, raw, matched))
        result = compare(name, matched)
        print(name, len(raw), result)
        main.append(result)
        curve.extend(curves(name, matched))
        if name == "unfair":
            continue
        for g in dict.fromkeys(GROUP.values()):
            x = [p for p in matched if GROUP[p.c.tag] != g]
            dropped.append(dict(omit=g, **compare(name, x)))
        complete = [
            p for p in matched if not any(z.line in broken for z in (p.c, p.b, *p.controls))
        ]
        main.append(compare(name + "_intact", complete))
        for k in sorted({p.k for p in matched}):
            main.append(compare(name + f"_k{k}", [p for p in matched if p.k == k]))
    for file, rows in [
        ("funnel", logs),
        ("cases", decisions),
        ("pending", main),
        ("days", day),
        ("curve", curve),
        ("omit", dropped),
    ]:
        write(out, file, rows)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
