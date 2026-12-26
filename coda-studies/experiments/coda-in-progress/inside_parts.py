"""Separate a known adjustment from a new time, including an exact two-weight ceiling."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from math import gcd, lcm
from pathlib import Path
from statistics import mean

from archive import sheets, scene_set
from context import flag_table, reblock
from inside import Library, flow, Window
from inside_score import FLOORS, screens
from news import U
from pending import GROUP, read, scenes, summary, wear, write

HI = 550 * U


def points(data, low, high):
    """Integer triples (a numerator, b numerator, positive common denominator)."""
    lines = {(1, 0, 0), (1, 0, 1), (0, 1, 0), (0, 1, 1)}
    for _, m, r, d, y in data:
        if not (r or d):
            continue
        a = min(0, r) + min(0, d)
        b = max(0, r) + max(0, d)
        for t in (low, high, y):
            if a <= t - m <= b:
                div = gcd(r, d, t - m) * (1 if r > 0 or r == 0 and d > 0 else -1)
                lines.add((r // div, d // div, (t - m) // div))
    result = set()
    for (a, b, c), (r, d, e) in combinations(sorted(lines), 2):
        z = a * d - b * r
        if not z:
            continue
        x, y = c * d - b * e, a * e - r * c
        if z < 0:
            x, y, z = -x, -y, -z
        if min(x, y) < 0 or max(x, y) > z:
            continue
        h = gcd(x, y, z)
        result.add((x // h, y // h, z // h))
    return result


def optimize(data, low, high=HI):
    """Solve both minima and omissions. Loss in input units."""
    totals = Counter(x[0] for x in data)
    if not totals:
        return [], 0
    z = lcm(*totals.values())
    scales = {g: z // n for g, n in totals.items()}
    keys = [None] + (sorted(totals) if len(totals) > 1 else [])
    best = {}
    vertices = points(data, low, high)
    for a, b, q in vertices:
        scores = dict.fromkeys(totals, 0)
        left, right = low * q, high * q
        for g, m, r, d, y in data:
            pred = m * q + a * r + b * d
            scores[g] += abs((left if pred < left else right if pred > right else pred) - y * q)
        scaled = {g: x * scales[g] for g, x in scores.items()}
        s = sum(scaled.values())
        for omit in keys:
            v = s - scaled.get(omit, 0)
            for exact in (True, False) if b == 0 else (True,):
                old = best.get((omit, exact))
                if old is not None:
                    val, k, i, j = old
                    if (v * k, b * k, a * k) >= (val * q, j * q, i * q):
                        continue
                best[omit, exact] = v, q, a, b

    def ans(omit, exact):
        v, q, a, b = best[omit, exact]
        return (
            Fraction(v, q * z * (len(totals) - int(omit is not None))),
            Fraction(a, q),
            Fraction(b, q),
        )

    return [(g, ans(g, False), ans(g, True)) for g in keys], len(vertices)


def pairs(sample, shared):
    other = {e.w: e for e in shared}
    for e in sample:
        if e.w in other:
            yield e, other[e.w]


def components(seq):
    for e, o in seq:
        v = e.v
        d = v.innovation
        yield v.group, v.m, o.v.m, o.v.innovation - d, d, v.y


def bounds(seq, floor):
    low = floor * U
    for name in ("separate", "joint", "mix"):
        data = [
            (g, p if name == "joint" else m, p - m if name == "mix" else r, d, max(y, low))
            for g, m, p, r, d, y in components(seq)
        ]
        best, n = optimize(data, low)
        if not best:
            continue
        other = [(a[0] - b[0]) / U for _, a, b in best[1:]]
        _, (before, x, _), (after, a, b) = best[0]
        yield dict(
            start=name,
            floor=floor,
            cases=len(data),
            groups=len({i[0] for i in data}),
            vertices=n,
            known_error=float(before / U),
            known_weight=float(x),
            best_error=float(after / U),
            a=float(a),
            b=float(b),
            gain=float((before - after) / U),
            omit_min=float(min(other)) if other else None,
            omit_max=float(max(other)) if other else None,
        )


def individual(seq, floor):
    low = floor * U
    for e, o in seq:
        v = e.v
        w = e.w
        d = v.innovation
        r = o.v.innovation - d

        def err(p):
            return abs(max(low, min(p, HI)) - max(low, v.y))

        for name, f in [("separate", v.m), ("joint", o.v.m)]:
            yield (
                name,
                v.group,
                w,
                dict(
                    start=err(f),
                    known=err(f + r // 2),
                    exact=err(f + d // 2),
                    both=err(f + (r + d) // 2),
                    B_single=abs(d),
                    B_joint=abs(d + r),
                ),
            )


def changes(seq, floor):
    results = defaultdict(list)
    for name, g, _, vals in individual(seq, floor):
        for a, b in [
            ("start", "known"),
            ("start", "exact"),
            ("start", "both"),
            ("known", "both"),
            ("exact", "both"),
            ("B_joint", "B_single"),
        ]:
            results[name, a, b, g].append((vals[a], vals[b]))
    for name, a, b in dict.fromkeys(k[:3] for k in results):
        groups = {k[3]: v for k, v in results.items() if k[:3] == (name, a, b)}
        gains = {g: [60 * (x - y) for x, y in vs] for g, vs in groups.items()}
        ans = summary(gains, U, 1)
        ans["verdict"] = "descriptive"
        yield dict(
            base=name,
            floor=floor,
            from_error=a,
            to_error=b,
            initial=mean(mean(x for x, _ in v) for v in groups.values()) / U,
            final=mean(mean(y for _, y in v) for v in groups.values()) / U,
            **ans,
        )


def run(root, out):
    calls, broken = read(root)
    flags, _, meta = flag_table(root, calls, broken)
    by = scenes(calls)
    masks = wear()
    windows = [w for w in flow(by, masks) if isinstance(w, Window)]
    other, mask = scene_set(
        {r["name"]: (seq, span) for r, seq, span in sheets(root, "S04") if r["panel"] == "core"},
        False,
    )
    may = [w for w in flow(other, mask) if isinstance(w, Window)]
    refs = Library(by, masks, windows, GROUP)
    units = Library(by, masks, windows, reblock(meta, False))
    detail, stats, limits, each = [], [], [], []
    for name, library, sample, groups in [
        ("primary", refs, windows, GROUP),
        ("clean", refs, windows, GROUP),
        ("recurrent", units, windows, GROUP),
        ("May", refs, may, {k: "May" for k in mask}),
    ]:
        source = library.score(sample, groups)
        if name == "clean":
            source = dict(screens(source, flags))["joint"]
        data = list(pairs(source, library.score(sample, groups, True)))
        for floor in FLOORS:
            stats.extend(dict(source=name, **z) for z in changes(data, floor))
            limits.extend(dict(source=name, **z) for z in bounds(data, floor))
        if name == "primary":
            for key in sorted({e.v.group for e, _ in data}):
                sub = [(e, x) for e, x in data if e.v.group == key]
                each.extend(dict(group=key, **z) for z in changes(sub, 150))
            for mode, g, w, values in individual(data, 150):
                detail.append(
                    dict(
                        base=mode,
                        group=g,
                        C=w.c.line,
                        k=w.k,
                        B=w.b.line,
                        j=w.j,
                        **{k: x / U for k, x in values.items()},
                    )
                )
        print(name, len(data), flush=True)
    for key, seq in [("steps", stats), ("limits", limits), ("cases", detail), ("days", each)]:
        write(out, "components_" + key, seq)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
