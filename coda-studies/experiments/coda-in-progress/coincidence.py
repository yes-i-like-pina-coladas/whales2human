"""Place both withheld clicks on another tag when possible."""

import argparse
from collections import Counter, defaultdict
from itertools import combinations, product
from pathlib import Path
from statistics import median

from budget import emission, margin
from credit import both
from flags import contact, second
from inside import Window, flow
from pending import MS, S, TAGS, read, scenes, wear, write

SHIFTS = (-10, -5, -2, -1, 0, 1, 2, 5, 10)


def questions(by, masks):
    pairs, opens = both(by, masks)
    for p in pairs:
        yield "entry", Window(p.c, p.k, p.b, 0)
    for o in opens:
        yield "opening", Window(o.c, 1, o.b, 1)
    for w in flow(by, masks):
        if isinstance(w, Window):
            yield "inside", w


def contains(w, masks):
    if w.k >= len(w.c.marks) or w.j >= len(w.b.marks):
        return False
    a, b = masks[w.c.tag]
    return all(a <= v <= b for v in (w.t, w.b.marks[w.j], w.c.marks[w.k]))


def midpoint(seq):
    # Median time in half ticks.
    return (
        int(median([2 * x for x in seq]))
        if len(seq) % 2
        else sum(sorted(seq)[len(seq) // 2 - 1 : len(seq) // 2 + 1])
    )


def matches(x, i, candidates):
    for y in candidates:
        if len(y.marks) != len(x.marks) or len(x.marks) < 3:
            continue
        d = [b - a for j, (a, b) in enumerate(zip(x.marks, y.marks)) if j != i]
        m = midpoint(d)
        if all(abs(2 * t - m) <= 2 * 5 * MS for t in d):
            yield y, m


def partner(w, pool, delta):
    cs = [(x, m) for x, m in matches(w.c, w.k, pool) if abs(m - delta) <= 2 * 500 * MS]
    bs = [(x, m) for x, m in matches(w.b, w.j, pool) if abs(m - delta) <= 2 * 500 * MS]
    for (x, a), (y, b) in product(cs, bs):
        if x.line != y.line and x.scene == y.scene:
            yield Window(x, w.k, y, w.j), a, b


def range_ms(t, e):
    d = t / MS
    a, b = d / 0.9999, d / 1.0001
    lower = min(a, b) - 2 * e
    upper = max(a, b) + 2 * e
    return min(lower * 1435 / 1465, lower * 1465 / 1435), max(
        upper * 1435 / 1465, upper * 1465 / 1435
    )


def least(t, u):
    def possible(e):
        a, b = range_ms(t, e)
        c, d = range_ms(u, e)
        return a <= d and c <= b

    if possible(0):
        return 0.0
    lo, hi = 0.0, 1.0
    while not possible(hi):
        hi *= 2
    for _ in range(45):
        mid = (lo + hi) / 2
        if possible(mid):
            hi = mid
        else:
            lo = mid
    return hi


def strongest(w, v):
    c = list(zip(w.c.marks, v.c.marks, strict=True))
    b = list(zip(w.b.marks, v.b.marks, strict=True))

    def diff(x, y):
        return least(x[0] - y[0], x[1] - y[1])

    own = max(diff(x, y) for row in (c, b) for x, y in combinations(row, 2))
    other = max(diff(x, y) for x, y in product(c, b))
    return dict(cue_eps=diff(c[w.k], b[w.j]), cross_eps=other, within_eps=own)


def timing(w):
    cue = w.b.marks[w.j]
    d = w.c.marks[w.k] - cue
    return (cue - w.t) / MS, d / MS, emission(margin(w.c.marks[w.k], cue), 20)


def describe(w, pair, links, shared, near):
    v, a, b = pair
    dc = (2 * (v.c.marks[w.k] - w.c.marks[w.k]) - a) / (2 * MS)
    db = (2 * (v.b.marks[w.j] - w.b.marks[w.j]) - b) / (2 * MS)
    p, q, f = timing(w)
    x, y, g = timing(v)

    def clean(z):
        return {z.k, z.k + 1}.isdisjoint(near.get(z.c.line, ())) and z.j + 1 not in near.get(
            z.b.line, ()
        )

    return dict(
        other_C=v.c.line,
        other_B=v.b.line,
        map_C=int(v.c.line in links.get(w.c.line, ())),
        map_B=int(v.b.line in links.get(w.b.line, ())),
        focal_C=v.c.focal,
        focal_B=v.b.focal,
        role_agree=int(w.c.role == v.c.role and w.b.role == v.b.role),
        C_error=dc,
        B_error=db,
        both5=int(max(abs(dc), abs(db)) <= 5),
        separate2=int(all(z.line not in shared for z in (w.c, w.b, v.c, v.b))),
        clean10=int(clean(w) and clean(v)),
        first_elapsed=p,
        second_elapsed=x,
        first_wait=q,
        second_wait=y,
        both_between=int(min(p, q, x, y) > 0),
        first_max=f,
        either_max=min(f, g),
        **strongest(w, v),
    )


def investigate(root, out):
    calls, _ = read(root)
    label = {x.line: x for x in calls}
    masks = wear()
    links = second(root)
    shared = contact(calls, 2)[0]
    near = contact(calls, 10)[1]
    pool = defaultdict(list)
    anchors = defaultdict(list)
    for x in calls:
        if x.tag in TAGS:
            for j in sorted(links.get(x.line, ())):
                y = label[j]
                anchors[x.tag, y.tag].append((x.line, y.start - x.start))
        elif x.tag in masks:
            a, b = masks[x.tag]
            if a <= x.start and x.marks[-1] <= b:
                pool[x.tag].append(x)
    results, sites, control = [], [], []
    attempted = Counter()
    decoys = defaultdict(Counter)
    for name, w in questions(scenes(calls), masks):
        info = dict(panel=name, tag=w.c.tag, C=w.c.line, k=w.k, B=w.b.line, cue=w.j + 1)
        used, live, linked, total = 0, 0, 0, 0
        for (src, other), refs in sorted(anchors.items()):
            if src != w.c.tag:
                continue
            used += 1
            related = all(
                any(label[q].tag == other for q in links.get(y.line, ())) for y in (w.c, w.b)
            )
            linked += int(related)
            if not contains(w, masks):
                continue
            residual = [d for line, d in refs if line not in (w.c.line, w.b.line)]
            if len(residual) < 3:
                continue
            live += 1
            center = midpoint(residual)
            for shift in SHIFTS:
                options = list(partner(w, pool[other], center + 2 * S * shift))
                attempted[name, shift] += 1
                decoys[name, shift][len(options)] += 1
                if shift:
                    continue
                total += int(len(options) == 1)
                if len(options) == 1:
                    results.append(
                        dict(**info, other=other, **describe(w, options[0], links, shared, near))
                    )
        sites.append(
            dict(
                **info,
                visible=int(contains(w, masks)),
                published=linked,
                available=used,
                searched=live,
                unique=total,
            )
        )
    for (name, shift), n in sorted(attempted.items()):
        counts = decoys[name, shift]
        control.append(
            dict(
                panel=name,
                offset=shift,
                attempts=n,
                absent=counts[0],
                unique=counts[1],
                multiple=n - counts[0] - counts[1],
            )
        )
    write(out, "coincidence", results)
    write(out, "coincidence_pool", sites)
    write(out, "coincidence_decoys", control)
    checks = []
    for name in sorted({z["panel"] for z in sites}):
        rows = [z for z in results if z["panel"] == name]
        for key, pred in [
            ("all", lambda z: True),
            ("within5", lambda z: z["both5"]),
            ("whole", lambda z: z["both5"] and z["separate2"]),
            ("tested", lambda z: z["both5"] and z["clean10"]),
        ]:
            tests = [z for z in rows if pred(z)]
            counts = Counter(z["tag"] for z in tests)
            stats = dict(
                panel=name,
                rule=key,
                n=len(tests),
                tags=len(counts),
                dates=",".join(f"{k}={v}" for k, v in sorted(counts.items())),
                agree=sum(z["map_C"] and z["map_B"] for z in tests),
                order=sum(z["both_between"] for z in tests),
                within5=sum(z["both5"] for z in tests),
                C1=sum(z["focal_C"] is True for z in tests),
                B1=sum(z["focal_B"] is True for z in tests),
            )
            for r in (0, 50, 100, 150, 200):
                stats["first_lt" + str(r)] = sum(z["first_max"] < r for z in tests)
                stats["new_lt" + str(r)] = sum(z["either_max"] < r <= z["first_max"] for z in tests)
            for loc in ("cue", "cross", "within"):
                for level in (1, 5, 7.5):
                    stats[loc + "_" + str(level)] = sum(z[loc + "_eps"] > level for z in tests)
            checks.append(stats)
    write(out, "coincidence_checks", checks)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    investigate(args.data, args.out)
