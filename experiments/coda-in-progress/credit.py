"""Trace apparently long waits to changes in who gets a near-coincident mark."""

import argparse
from collections import defaultdict
from itertools import product
from pathlib import Path
from statistics import mean

from context import exclusive
from news import forecast, history, select, losses, compare as news_compare
from pending import (
    Call,
    TAGS,
    MS,
    GROUP,
    MAIN,
    MAIN_SHA,
    read,
    records,
    panel,
    scenes,
    ticks,
    difference,
    wear,
    write,
)
from score import compare, dates, detail

S01 = "S01/sperm-whale-dialogues.csv"
S01_SHA = "1856c8bf915cc5ae6f928aaa2036cbbc6ad8840bb6e4f6a96aaeb96953215da2"


def earlier_version(root):
    for line, r in enumerate(records(root / S01, S01_SHA), 2):
        tag = r["REC"][2:6]
        role = int(r["Whale"] or 0)
        t = [ticks(r["TsTo"])]
        for j in range(1, min(29, int(float(r["nClicks"])))):
            v = ticks(r.get("ICI" + str(j)))
            if v <= 0:
                break
            t.append(t[-1] + v)
        yield Call(line, (tag, r["REC"], None), role, role == 1 if role > 0 else None, tuple(t))


def link(c, other):
    matches = sorted(
        (abs(z.start - c.start), z)
        for z in other
        if z.scene[:2] == c.scene[:2] and z.role == c.role and abs(z.start - c.start) <= 5 * MS
    )
    if not matches or (len(matches) > 1 and matches[0][0] == matches[1][0]):
        return None, None
    z = matches[0][1]
    return z.line, len(z.marks) == len(c.marks) and all(
        abs(t - s) <= 5 * MS for t, s in zip(c.marks, z.marks)
    )


def both(by, masks):
    return (
        [p for p in panel(by, masks) if p.controls],
        [o for o in select(by, masks, {}) if history(o) == "eligible"],
    )


def gains(pairs, updates):
    return (
        {p.c.line: (p.c.tag, difference(p) / (60 * MS)) for p in pairs},
        {
            o.c.line: (o.c.tag, (losses(forecast(o))[0] - losses(forecast(o))[1]) / (4 * MS))
            for o in updates
        },
    )


def components(by, ms):
    """Connected components of opposite-status close marks within REC."""
    pool = defaultdict(list)
    for s, seq in by.items():
        for x in seq:
            if x.focal is not None:
                pool[s[:2]].extend((t, x.line, j, x.focal) for j, t in enumerate(x.marks, 1))
    for _, v in sorted(pool.items()):
        v.sort()
        graph = defaultdict(set)
        for i, k in enumerate(v):
            j = i + 1
            while j < len(v) and v[j][0] <= k[0] + ms * MS:
                if v[j][3] != k[3]:
                    graph[v[j]].add(k)
                    graph[k].add(v[j])
                j += 1
        while graph:
            stack = [next(iter(graph))]
            group = set()
            while stack:
                node = stack.pop()
                if node in group:
                    continue
                group.add(node)
                stack.extend(graph.pop(node))
            yield sorted(group)


def changed(by, group, keep):
    removed = defaultdict(set)
    for t, i, _, status in group:
        if status != keep:
            removed[i].add(t)
    for s, seq in by.items():
        if not any(x.line in removed for x in seq):
            continue
        revised = []
        for x in seq:
            if x.line in removed:
                x = x._replace(marks=tuple(t for t in x.marks if t not in removed[x.line]))
            if x.marks:
                revised.append(x)
        yield s, revised


def one_at_a_time(by, masks):
    original = gains(*both(by, masks))
    loc = {x.line: s for s, seq in by.items() for x in seq}
    for width in (1, 2, 10):
        for i, group in enumerate(components(by, width), 1):
            for keep in (True, False):
                changes = dict(changed(by, group, keep))
                gs = gains(*both(changes, masks))
                row = dict(
                    ms=width,
                    id=i,
                    keep="wearer" if keep else "other",
                    marks=",".join(f"{line}.{k}" for _, line, k, _ in group),
                )
                for label, a, b in zip(("entry", "opening"), original, gs, strict=True):
                    combined = {k: v for k, v in a.items() if loc[k] not in changes}
                    combined.update(b)
                    d = defaultdict(list)
                    for tag, val in combined.values():
                        d[GROUP[tag]].append(val)
                    row[label + "_n"] = len(combined)
                    row[label + "_groups"] = len(d)
                    row[label + "_score"] = mean(map(mean, d.values()))
                yield row


def compact(by, old):
    return {s: [x for x in seq if len(x.marks) >= 3 or x == old[x.line]] for s, seq in by.items()}


def limits(options):
    """For each group, possible sum of scores and number of trials depend only on its tags."""
    gc = list(dict.fromkeys(GROUP.values()))
    tag_data = {
        label: {tag: [v for t, v in scores.values() if t == tag] for tag in TAGS}
        for label, scores in options.items()
    }
    for sense in (1, -1):
        pool = {0: (0.0, ())}
        for g in gc:
            tags = [t for t in TAGS if GROUP[t] == g]
            possible = {}
            for choices in product(options, repeat=len(tags)):
                data = [v for t, label in zip(tags, choices) for v in tag_data[label][t]]
                key = int(bool(data))
                value = sense * mean(data) if key else 0
                if key not in possible or value > possible[key][0]:
                    possible[key] = (value, choices)
            nxt = {}
            for n, (total, prefix) in pool.items():
                for step, (v, choices) in possible.items():
                    if n + step not in nxt or total + v > nxt[n + step][0]:
                        nxt[n + step] = (total + v, prefix + choices)
            pool = nxt
        for n, (val, decisions) in sorted(pool.items()):
            if n:
                yield dict(
                    groups=n,
                    limit="high" if sense == 1 else "low",
                    mean=sense * val / n,
                    options="".join(decisions),
                )


def inspect(p, sample, info, original, older):
    c, b = original[p.c.line], original[p.b.line]
    i, ok = link(c, older)
    j, also = link(b, older)

    def ipi(x, k):
        v = info[x.line].get("IPI" + str(k))
        return f"{float(v):.5f}" if v else "NA"

    conflicts = [
        f"{k}.{h}/{(t - s) / MS:+.5f}/{ipi(c, k)}/{ipi(b, h)}"
        for k, s in enumerate(c.marks, 1)
        for h, t in enumerate(b.marks, 1)
        if abs(t - s) <= 10 * MS
    ]
    return dict(
        sample=sample,
        tag=c.tag,
        C=c.line,
        B=b.line,
        k=p.k,
        score=difference(p) / (60 * MS),
        C_removed=",".join(str(k) for k, t in enumerate(c.marks, 1) if t not in p.c.marks),
        B_removed=",".join(str(k) for k, t in enumerate(b.marks, 1) if t not in p.b.marks),
        conflicts=",".join(conflicts),
        S01_C=i,
        C_agrees=ok,
        S01_B=j,
        B_agrees=also,
    )


def run(root, out):
    calls, _ = read(root)
    originals = {x.line: x for x in calls}
    other = list(earlier_version(root))
    info = dict(enumerate(records(root / MAIN, MAIN_SHA), 2))
    by = scenes(calls)
    masks = wear()
    rows, days, ps, ns, examples, bounds = [], [], [], [], [], []
    base = both(by, masks)

    def score(name, p, o, extras=True):
        ps.append(compare(name, p))
        ns.append(news_compare(name, [forecast(q) for q in o]))
        if extras:
            days.extend(dates(name, p, p))
            for q in p:
                old = next((v for v in base[0] if v.c.line == q.c.line), None)
                if old != q:
                    rows.append(
                        dict(
                            **detail(q, name, set()),
                            C_n=len(q.c.marks),
                            B_n=len(q.b.marks),
                            prior_k=old.k if old else None,
                            prior_controls=",".join(str(x.line) for x in old.controls)
                            if old
                            else "",
                            prior_score=difference(old) / (60 * MS) if old else None,
                            prior_more=int(old.k < len(old.c.marks)) if old else None,
                        )
                    )
                if difference(q) > 100 * 60 * MS and name.endswith("_10"):
                    examples.append(inspect(q, name, info, originals, other))

    score("original", *base)
    s01 = both(scenes(other), masks)
    score("S01", *s01, extras=False)
    score("both_dates", *[[q for q in rows if q.c.tag != "103a"] for rows in base], extras=False)
    for width in (1, 2, 10):
        for limit in (False, True):
            options = {"N": gains(*base)}
            for code, keep in (("C", True), ("B", False)):
                alt = exclusive(by, keep, width)
                if limit:
                    alt = compact(alt, originals)
                p, o = both(alt, masks)
                options[code] = gains(p, o)
                score(("three_" if limit else "any_") + code + "_" + str(width), p, o)
            if width != 2:
                for k, metric in enumerate(("entry", "opening")):
                    for row in limits({code: v[k] for code, v in options.items()}):
                        bounds.append(dict(ms=width, min3=int(limit), metric=metric, **row))
    for key, table in (
        ("credit_entry", ps),
        ("credit_news", ns),
        ("credit_days", days),
        ("credit_changes", rows),
        ("credit_bounds", bounds),
        ("credit_examples", examples),
    ):
        write(out, key, table)
    edits = list(one_at_a_time(by, masks))
    write(out, "single", edits)
    for ms in (1, 2, 10):
        v = [x["entry_score"] for x in edits if x["ms"] == ms]
        print(ms, len(v), min(v), max(v))


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
