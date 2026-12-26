"""Exact distributions under rigid rotations and mark screening."""

from collections import defaultdict
from pathlib import Path
import sys
import numpy as np
from audit import group, rebuild, MS, T, shape, collision
from exact import marginals, conditional, combine, mixed, distribution, describe, RADIUS
from records import SEVEN, calls, check, roster, pairs, stereo_files
from pulses import flag


def mass(events, width):
    """Sweep a linear shift interval. State 2 blocks an inadmissible position."""
    changes = defaultdict(lambda: [0, 0, 0])
    changes[0]
    changes[width]
    for lo, hi, k in events:
        assert 0 <= lo <= hi <= width
        changes[lo][k] += 1
        changes[hi][k] -= 1
    counts = defaultdict(int)
    a = b = block = last = 0
    for t, (x, y, z) in sorted(changes.items()):
        if t > last and not block:
            counts[a, b] += t - last
        last = t
        a, b, block = a + x, b + y, block + z
    assert a == b == block == 0 and counts
    denom = sum(counts.values())
    return {k: x / denom for k, x in counts.items()}, denom / width


def mix_blocks(blocks, width):
    density = {(0, 0): 1.0}
    fractions = []
    for events in blocks:
        sub, prop = mass(events, width)
        fractions.append(prop)
        if sub == {(0, 0): 1.0}:
            continue
        z = defaultdict(float)
        for (u, v), p in density.items():
            for (x, y), q in sub.items():
                z[u + x, v + y] += p * q
        density = z
    a, b = zip(*density)
    r = np.zeros((max(a) + 1, max(b) + 1))
    for k, value in density.items():
        r[k] = value
    return r, fractions


def rigid(seq, half, wrap=True, share=False):
    by = defaultdict(list)
    for n, g in enumerate(seq):
        a, b = g[0].a, max(c.b for c in g)
        for c in g:
            if c.role:
                continue
            for w in g:
                if not w.role:
                    continue
                left = w.a - RADIUS
                right = w.a + RADIUS
                if wrap:
                    left = max(left, a)
                    right = min(right, b)
                for k in (-1, 0, 1) if wrap else (0,):
                    start = c.a - half + k * (b - a)
                    lo = max(left - start, 0)
                    hi = min(right - start, 2 * half)
                    if hi > lo:
                        by[0 if share else n].append(
                            (lo, hi, int(w.phase != "descent"))
                        )
    return mix_blocks(by.values(), 2 * half)[0]


def cell(seq, all_rows, origin, tolerance):
    block = defaultdict(list)
    wearer = [w for w in all_rows if w.role]
    for g in seq:
        for c in g:
            if c.role:
                continue
            a = ((c.a - origin) // T) * T + origin
            arcs = block[a]

            def add(center, r, kind):
                left, right = max(0, center - r - a), min(T, center + r - a)
                if left >= right:
                    return
                x = (left - (c.a - a)) % T
                end = x + right - left
                arcs.append((x, min(T, end), kind))
                if end > T:
                    arcs.append((0, end - T, kind))

            for w in g:
                if w.role:
                    add(w.a, RADIUS, int(w.phase != "descent"))
            for v in wearer:
                if v.a >= a + T + c.b - c.a + 2 * T or v.b <= a - 2 * T:
                    continue
                if shape(v, c):
                    add(v.a, 2 * T, 2)
                for t in v.clock:
                    for m in c.clock:
                        add(t - m + c.a, tolerance, 2)
    return mix_blocks(block.values(), T)


def collect(data):
    groups = defaultdict(list)
    for g in group(data):
        groups[g[0].tag].append(g)
    return groups


def assess(name, groups, laws):
    observed = {}
    for tag, seq in groups.items():
        count = np.zeros(2, dtype=int)
        for g in seq:
            for w in g:
                if w.role:
                    count[int(w.phase != "descent")] += sum(
                        not c.role and abs(w.a - c.a) < RADIUS for c in g
                    )
        observed[tag] = count
    total = combine(marginals(z)[0] for tag, z in laws.items())
    print(name, "all", describe(total, sum(x.sum() for x in observed.values())))
    if all(
        tag in laws and min(np.sum(v[1:]) for v in marginals(laws[tag])[1:]) > 0
        for tag in SEVEN
    ):
        q = combine(conditional(laws[tag], observed[tag].sum()) for tag in SEVEN)
        print("  given totals", describe(q, sum(observed[tag][0] for tag in SEVEN)))
    else:
        print("  no seven-date comparison")
    return total


def screen(data, tol):
    new = {}
    for tag, seq in data.items():
        wearer = [w for w in seq if w.role]
        new[tag] = [
            c
            for c in seq
            if c.role
            or not any(
                x.a <= c.b + tol and x.b >= c.a - tol and collision(x, c, 0, tol)
                for x in wearer
            )
        ]
    return new


def omit(data, groups, tags, ids):
    seq = collect({k: [c for c in v if c.line not in ids] for k, v in data.items()})
    return {k: v for k, v in seq.items() if k not in tags}


def main(root):
    check(root)
    data = rebuild(root)
    groups = collect(data)
    for half, wrap, share in [
        (0.25, True, False),
        (0.5, True, False),
        (1, True, False),
        (0.5, False, False),
        (0.5, True, True),
    ]:
        laws = {
            tag: rigid(seq, round(T * half), wrap, share) for tag, seq in groups.items()
        }
        p = assess(f"rigid ±{half} wrap={wrap} shared={share}", groups, laws)
        if half == 0.5 and wrap and not share:
            assert abs(np.arange(len(p)) @ p - 94.292417) < 1e-6
    origins = list(range(0, T, T // 10))
    for tol in (MS, 10 * MS):
        restricted = screen(data, tol)
        gs = collect(restricted)
        laws = {}
        fractions = []
        for tag, seq in gs.items():
            out = []
            for o in origins:
                z, f = cell(seq, data[tag], o, tol)
                out.append(z)
                fractions.extend(f)
            laws[tag] = mixed(out)
        print(
            "allowed rotation fraction across cells min/median/mean",
            np.round([min(fractions), np.median(fractions), np.mean(fractions)], 5),
        )
        assess(f"condition on ≥{tol / MS}ms", gs, laws)
    by = calls(root)
    a, b, stereo = set(), set(), set()
    clips = stereo_files(by)
    for s, w, o in pairs(roster(by)):
        if flag(w, o, np.array([o.start - w.start]))[0, 2]:
            a.add(o.line)
        if flag(o, w, np.array([w.start - o.start]))[0, 2]:
            b.add(o.line)
        if w.line in clips and o.line in clips:
            stereo.add(o.line)
    base = {
        k: mixed([distribution(v, x, T) for x in origins]) for k, v in groups.items()
    }
    for label, lines, tags in [
        ("strong audio", {43, 136, 189}, set()),
        ("wearer pulses", a, set()),
        ("either direction", a | b, set()),
        ("stereo", stereo, set()),
        ("drop 133a", set(), {"133a"}),
        ("drop 133a/134a", set(), {"133a", "134a"}),
    ]:
        gs = omit(data, groups, tags, lines)
        laws = {
            k: base[k]
            if groups[k] == v
            else mixed([distribution(v, x, T) for x in origins])
            for k, v in gs.items()
        }
        assess(label, gs, laws)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
