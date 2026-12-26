"""Audit clock joins and bound how late two pieces of information could be used."""

import argparse
from collections import Counter, defaultdict
from math import floor, ceil
from pathlib import Path
import numpy as np

from clock import extra
from context import pressure, level
from credit import earlier_version, both
from flags import contact
from joint_time import triples, analyze
from pending import TAGS, MS, S, scenes, wear, read, write


def lookup(row, pool, exact):
    candidates = sorted(
        (abs(z.start - row.start), z)
        for z in pool
        if z.tag == row.tag
        and z.role == row.role
        and (not exact or z.scene[1] == row.scene[1])
        and abs(z.start - row.start) <= 5 * MS
    )
    if not candidates:
        return "absent", None, None
    if len(candidates) > 1 and candidates[0][0] == candidates[1][0]:
        return "tie", None, None
    z = candidates[0][1]
    if len(row.marks) != len(z.marks):
        return "different n", z.line, None
    diff = max(abs(a - b) for a, b in zip(row.marks, z.marks, strict=True))
    return "agree" if diff <= 5 * MS else "different marks", z.line, diff / MS


def alignment(calls, old, roster, masks, results):
    pairs, updates = both(scenes(calls), masks)
    sets = {
        "triple": {x for item in roster for x in item},
        "pending": {x for p in pairs if p.c.tag != "103a" for x in (p.c, p.b, *p.controls)},
        "update": {x for o in updates if o.c.tag != "103a" for x in (o.c, o.b, *o.h_c, *o.h_b)},
    }
    for panel, rows in sets.items():
        for exact in (True, False):
            counts = Counter()
            for row in sorted(rows):
                label, line, dist = lookup(row, old, exact)
                counts[label] += 1
                if panel == "triple":
                    results["clock_links"].append(
                        dict(
                            tag=row.tag,
                            S19A=row.line,
                            exact=int(exact),
                            S01=line,
                            reading=label,
                            worst_ms=dist,
                        )
                    )
            results["clock_overlap"].append(
                dict(
                    panel=panel,
                    exact=int(exact),
                    n=len(rows),
                    **{
                        name.replace(" ", "_"): counts[name]
                        for name in ("absent", "tie", "different n", "different marks", "agree")
                    },
                )
            )


def depth_upper(signals, tag, t, masks, w):
    p, fs = signals[tag]
    assert fs == 20
    a, b = floor(t / S - w), ceil(t / S + w)
    low, high = masks[tag]
    if a * S < low or b * S > high or a < 0 or 10 * b >= len(p) or (tag == "091a" and b >= 6432):
        return None
    samples = p[10 * a : 10 * b + 1]
    if not np.all(np.isfinite(samples) & (samples >= -5) & (samples <= 1300)):
        return None
    return max(0, float(samples.max())) + 0.76


def emission(u, d):
    return (1450 * u + 15 * abs(u) + 1000 * d) / 1435


def margin(t, q):
    d = (t - q) / MS
    return max(d / 0.9999, d / 1.0001) + 15


def available(t, signals, tag, masks, qs):
    direct = [margin(t, q) for q in qs]
    depth = [level(signals, tag, q) for q in qs]
    yield "direct", 0, 0, 0, min(direct)
    if None not in depth:
        yield (
            "surface",
            1,
            5,
            max(depth) + 20,
            min(d + extra(z) for d, z in zip(direct, depth, strict=True)),
        )
    for w in (1, 10, 60):
        bounds = [depth_upper(signals, tag, q, masks, w) for q in qs]
        for tol in (1, 5):
            if None in bounds:
                yield "guarded", w, tol, None, None
            else:
                dt = [d + 2 * (z + tol) / 1.435 for d, z in zip(direct, bounds, strict=True)]
                yield "guarded", w, tol, max(bounds) + tol, min(dt)


def target(data, item, signals, masks):
    a, b, c = item
    for name, q, k in [
        ("onset", 1, next((j for j, t in enumerate(c.marks) if t > b.start), None)),
        ("interval", 2, 1),
    ]:
        if k is None or k >= len(c.marks) or min(len(a.marks), len(b.marks)) < q:
            continue
        required = (a.marks[:q], b.marks[:q])
        for j in range(max(0, k - 1), min(k + 2, len(c.marks))):
            spec = dict(A=a.line, B=b.line, C=c.line, feature=name, click=j + 1, relative=j - k)
            t = c.marks[j]
            u, v = [min(margin(t, z) for z in stream) for stream in required]
            data["budget_sides"].append(
                dict(
                    **spec,
                    a_local=u + 20 / 1.435,
                    b_local=v + 20 / 1.435,
                    a_free=emission(u, 20),
                    b_free=emission(v, 20),
                )
            )
            if j != k:
                continue
            for reading, w, tol, z, x in available(
                t, signals, c.tag, masks, required[0] + required[1]
            ):
                data["budget"].append(
                    dict(
                        **spec,
                        clock=reading,
                        guard=w,
                        tolerance=tol,
                        max_z=z,
                        local=x + 20 / 1.435 if x is not None else None,
                        **{
                            f"free_{d}": emission(x, d) if x is not None else None
                            for d in (10, 20, 30)
                        },
                    )
                )
            if (c.line, j) in ((477, 17), (1175, 1)) and name == (
                "onset" if c.line == 477 else "interval"
            ):
                r = 50 if c.line == 477 else 100
                # Both chosen r are positive enough for the positive-u branch.
                data["depth_needed"].append(
                    dict(
                        **spec,
                        goal=r,
                        local=max(0, (r - 20 / 1.435 - min(u, v)) * 1.435 / 2),
                        free=max(0, ((1435 * r - 20000) / 1465 - min(u, v)) * 1.435 / 2),
                    )
                )


def sensitivity(data, source, rows, masks, signals, broken, collapse):
    if collapse:
        rows = [x._replace(scene=(x.tag, None, None)) for x in rows]
    by = scenes(rows, None)
    shared = contact(rows)[0]
    near = contact(rows, 10)[1]
    for abc in triples(by, masks):
        for name, row in analyze(abc, signals, near, shared, broken):
            specs = dict(table=source, tag_only=int(collapse), **row)
            if name == "joint_triples":
                data["alternate_triples"].append(specs)
            elif row["steps"] == 1 and row["where"] == "any":
                data["alternate_margins"].append(specs)


def run(root, out):
    calls, broken = read(root)
    old = list(earlier_version(root))
    masks = wear()
    roster = list(triples(scenes(calls, None), masks))
    data = defaultdict(list)
    signals = pressure(root)
    alignment(calls, old, roster, masks, data)
    for abc in roster:
        if abc[2].tag in TAGS:
            target(data, abc, signals, masks)
    for collapse in (False, True):
        sensitivity(data, "S01", old, masks, signals, set(), collapse)
        sensitivity(data, "S19A", calls, masks, signals, broken, collapse)
    for key, rows in data.items():
        write(out, key, rows)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
