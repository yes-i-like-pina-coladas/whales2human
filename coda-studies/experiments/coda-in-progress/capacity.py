"""Outer bounds on possible stop and delay fractions under explicit response models."""

from fractions import Fraction as F
from math import ceil
from pathlib import Path
import sys
from typing import NamedTuple

from archive import sheets, scene_set
from context import pressure, level, flag_table
from clock import qualifying
from credit import earlier_version, S01, S01_SHA
from pending import MS, GROUP, read, records, scenes, panel, wear, write
from tiny import alter


class Item(NamedTuple):
    c: int
    k: int
    group: str
    status: str
    lo: F | None
    hi: F | None


def interval(tag, start, end, tracking):
    t = (end - start) * 10000
    a, b = sorted([F(t, 9999 * MS), F(t, 10001 * MS)])
    low = a - 15 - F(30000, 1435)
    high = b + 15 + F(20000, 1435)
    if tracking is not None:
        z, w = level(tracking, tag, start), level(tracking, tag, end)
        if z is None or w is None:
            return None
        low -= F(2000, 1435) * (max(0, F(w)) + 20)
        high += F(2000, 1435) * (max(0, F(z)) + 20)
    return low, high


def observation(p, mask, broken, tracks):
    c, b, k = p.c, p.b, p.k
    group = GROUP.get(c.tag, "May")

    def item(status, lo=None, hi=None):
        return Item(c.line, k, group, status, lo, hi)

    if c.line in broken or b.line in broken:
        return item("broken")
    before = interval(c.tag, b.start, c.marks[k - 1], tracks)
    if before and before[0] >= 0:
        return item("wrong order")
    if len(c.marks) == k:
        return item("no next")
    if c.marks[k] > mask[c.tag][1]:
        return item("wear")
    after = interval(c.tag, b.start, c.marks[k], tracks)
    if before is None or after is None:
        return item("pressure")
    return item("certain" if before[1] < 0 else "order uncertain", *after)


def counts(block, a, b, d, right=False):
    possible = 0
    forced = 0
    groups = set()
    for x in block:
        if x.status == "wrong order":
            continue
        if x.hi is None:
            possible += 1
        elif d is not None and (x.hi > a + d or (not right and x.hi == a + d)):
            possible += 1
        elif x.status == "certain" and (x.lo > b or (not right and x.lo == b)):
            forced += 1
            groups.add(x.group)
    value = F(possible, possible + forced) if possible + forced else None
    return value, possible, forced, len(groups)


def sweep(block, a, b, d):
    knots = {a}
    for x in block:
        if x.lo is None:
            continue
        knots.add(x.lo)
        if d is not None:
            knots.add(x.hi - d)
    points = sorted([(a, False), (b, False)] + [(r, True) for r in knots if a <= r < b])
    values = [(counts(block, r, r, d, right), r, right) for r, right in points]
    return max(values, key=lambda v: -1 if v[0][0] is None else v[0][0])


def each(block):
    for d in (20, 80, 100, 150, 200, None):
        for r in (0, 50, 100, 150, 200):
            yield d, r, r, "fixed", counts(block, r, r, d), r, False
        for a, b in ((0, 200), (50, 150)):
            yield d, a, b, "individual", counts(block, a, b, d), None, False
            yield d, a, b, "common", *sweep(block, a, b, d)


def need(p, f, target, add):
    if not p + f and not add:
        return None
    # Threshold (p+x)/(p+f+x) for additions or (p+x)/(p+f) for errors.
    return max(int(not p + f), ceil(((p + f) * target - p) / ((1 - target) if add else 1)))


def sensitivity(block):
    groups = sorted({x.group for x in block})
    for omit in ["", *groups]:
        seq = [x for x in block if x.group != omit]
        v, p, f, n = counts(seq, 100, 100, None)
        extra = {}
        for i in [10, 25, 50]:
            for typ in ("lost", "wrong"):
                extra[typ + str(i)] = need(p, f, F(i, 100), typ == "lost") if seq else None
        yield dict(
            omit=omit,
            n=len(seq),
            possible=p,
            forced=f,
            groups=n,
            upper=float(v) if v is not None else None,
            **extra,
        )


def remove(by):
    for key, seq in by.items():
        marks = sorted((v, x.line) for x in seq for v in x.marks)
        drop = set()
        for i, (t, j) in enumerate(marks):
            h = i + 1
            while h < len(marks) and marks[h][0] <= t + 10 * MS:
                if marks[h][1] != j:
                    drop.update([marks[h], (t, j)])
                h += 1
        revised = []
        for x in seq:
            if x.focal:
                x = x._replace(marks=tuple(v for v in x.marks if (v, x.line) not in drop))
            if x.marks:
                revised.append(x)
        yield key, revised


def blocks(root):
    calls, broken = read(root)
    masks = wear()
    by = scenes(calls)
    flags, ipi, _ = flag_table(root, calls, broken)
    full = list(panel(by, masks, ks=range(2, 42)))
    for path, tracks in (("direct", None), ("surface", pressure(root))):
        entries = {p.c.line: observation(p, masks, broken, tracks) for p in full}
        core = [p for p in full if p.k <= 4]
        matched = [p for p in core if p.controls]
        for scope, pool in [("eligible", core), ("matched", matched)]:
            yield "S19A", path, scope, [entries[p.c.line] for p in pool]
        yield "S19A", path, "extended", [entries[p.c.line] for p in full if p.k >= 3]
        screened = [(p, qualifying(p, flags, ipi)) for p in matched]
        for i, name in enumerate(("joint", "joint_ipi"), 1):
            yield (
                "S19A",
                path,
                name,
                [entries[p.c.line] for p, flags_pair in screened if all(flags_pair[:i])],
            )
    old = list(earlier_version(root))
    count = {i: int(float(r["nClicks"])) for i, r in enumerate(records(root / S01, S01_SHA), 2)}
    old_broken = {x.line for x in old if len(x.marks) != count[x.line]}
    may, limits = scene_set(
        {
            f["name"]: (seq, bounds)
            for f, seq, bounds in sheets(root, "S04")
            if f["panel"] == "core"
        },
        False,
    )
    for name, data, mask, flag in (
        ("collapsed", scenes(alter(x, "first") for x in calls), masks, broken),
        ("stress", dict(remove(by)), masks, broken),
        ("S01", scenes(old), masks, old_broken),
        ("May", may, limits, set()),
    ):
        yield (
            name,
            "direct",
            "matched",
            [observation(p, mask, flag, None) for p in panel(data, mask) if p.controls],
        )


def run(root, out):
    ledger, profile, impact = [], [], []
    for name, path, scope, rows in blocks(root):
        header = dict(data=name, path=path, scope=scope)
        for x in rows:
            ledger.append(
                dict(
                    **header,
                    C=x.c,
                    k=x.k,
                    group=x.group,
                    status=x.status,
                    low=None if x.lo is None else float(x.lo),
                    high=None if x.hi is None else float(x.hi),
                )
            )
        panels = (
            [("3+", rows)]
            if scope == "extended"
            else [
                ("2-4", rows),
                ("2", [x for x in rows if x.k == 2]),
                ("3-4", [x for x in rows if x.k > 2]),
            ]
        )
        for k, sub in panels:
            for d, a, b, rule, (v, p, f, n), r, right in each(sub):
                profile.append(
                    dict(
                        **header,
                        k=k,
                        n=len(sub),
                        rule=rule,
                        a=a,
                        b=b,
                        delay="stop" if d is None else d,
                        latency=float(r) if r is not None else None,
                        right=int(right),
                        possible=p,
                        forced=f,
                        groups=n,
                        upper=None if v is None else float(v),
                    )
                )
            impact.extend(dict(**header, k=k, **info) for info in sensitivity(sub))
    write(out, "capacity_cases", ledger)
    write(out, "capacity", profile)
    write(out, "capacity_errors", impact)


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
