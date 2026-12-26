"""Interval bound for arbitrary internal insertion positions on a fixed pair roster."""

from pathlib import Path
import sys
import numpy as np
from edits import insertions, trial
from geometry import closest, assemble
from records import Stages, calls, check
from audit import rebuild, Entry, T, MS
from joint_edits import direct

PAD = 2e-9
LIMIT = 5000


def half(a, b, move, ea, eb):
    """Bound one direction. Only one coordinate is variable.

    Gap membership cannot change on a possible grid position. An interval
    shorter than 1 ms that crosses an opposite mark has no point 2 ms clear.
    The denominator can vary only for a gap adjacent to the inserted mark.
    """
    t = b + move[:, None]
    idx = np.searchsorted(a, t)
    mask = (idx > 0) & (idx < len(a))
    j = idx.clip(1, len(a) - 1)
    n = abs(2 * t - a[j - 1] - a[j])
    width = a[j] - a[j - 1]
    change = ea[j] + ea[j - 1]
    mag = change + 2 * eb
    assert np.all(width > change)
    low = np.maximum(0, 1 - (n + mag) / (width - change))
    high = 1 - np.maximum(n - mag, 0) / (width + change)
    count = mask.sum(axis=1)

    def avg(x):
        return (mask * x).sum(axis=1) / np.maximum(1, count)

    return avg(low), avg(high), (count > 0).astype(float)


def allowed(a, b, ea, eb, z, peers):
    """Outward enclosure. Coordinates relative to the original wearer start."""
    r = max(ea.max(), eb.max())
    duration = np.minimum(a[-1], b[-1] + z) - np.maximum(a[0], b[0] + z)
    dist = closest(a, b + z[:, None])
    maybe = (duration >= 0.1 - PAD) & (dist + r >= 0.002 - PAD)
    sure = (duration > 0.1 + PAD) & (dist - r > 0.002 + PAD)
    for x in [a, *peers]:
        if x is not a:
            d = closest(x, b + z[:, None])
            maybe &= d + r >= 0.001 - PAD
            sure &= d - r > 0.001 + PAD
        if len(x) == len(b):
            gap = np.max(abs(np.diff(x) - np.diff(b)))
            onset = abs(x[0] - b[0] - z)
            if gap + r < 0.01 - PAD:
                maybe &= onset > 2 - PAD
            if gap - r <= 0.01 + PAD:
                sure &= onset > 2 + PAD
    assert np.all(~sure | maybe)
    return maybe, sure


def impossible(w, o, peers, z, side, j, lo, hi):
    a, b = w, o
    at = (lo + hi) / 2
    radius = (hi - lo) / 2
    assert -1e-12 <= radius <= 0.000501
    if side == 0:
        a = np.insert(w, j, at)
    else:
        b = np.insert(o, j, at)
    ea, eb = np.zeros_like(a), np.zeros_like(b)
    (ea, eb)[side][j] = max(radius, 0)
    possible, sure = allowed(a, b, ea, eb, z, peers)
    if not possible[0] or possible.sum() < 25:
        return True
    p, q, n = half(a, b, z, ea, eb)
    r, s, m = half(b, a, -z, eb, ea)
    if n[0] + m[0] == 0:
        return True
    high = (q[0] + s[0]) / (n[0] + m[0])
    low = (p + r) / np.maximum(n + m, 1)
    beating = sure & (n + m > 0) & (low > high + PAD)
    return np.count_nonzero(beating) * 10 >= possible.sum()


def decision(p, by, entries, minimum, trace=None):
    if p.best:
        return "existing", 0
    peers = [
        c
        for c in by[p.tag]
        if c.wearer
        and c.line != p.line
        and c.start <= p.o.end + 3
        and c.end >= p.w.start - 3
    ]
    w, o = entries[p.w.line], entries[p.o.line]
    near = [entries[c.line] for c in peers]

    def witness(side, k, time):
        c = (w, o)[side]
        t = w.a + round(time * T)
        before, after = c.clock[k - 1], c.clock[k]
        if after - before < 2 * minimum * MS:
            return False
        t = max(before + minimum * MS, min(after - minimum * MS, t))
        alt = Entry(
            c.line, c.tag, c.role, (*c.clock[:k], t, *c.clock[k:]), c.count + 1, c.phase
        )
        return direct(alt, o, near) if side == 0 else direct(w, alt, near)

    for (a, b), length in insertions(p.w, p.o):
        if length < minimum * 0.001 - 1e-10:
            continue
        out = trial(p, a, b, peers)
        if out is not None and out.best:
            side = int(p.o.n != b.n)
            new = (a, b)[side]
            (x,) = set(new.t) - set((p.w, p.o)[side].t)
            if witness(side, new.t.index(x), x - p.w.start):
                return "grid", 0

    def local(c):
        return np.array([(t - w.a) / T for t in c.clock])

    left, right = local(w), local(o)
    off = o.a - w.a
    moves = [0]
    for v in range(-199, 200):
        if v == 0:
            continue
        b = off + v * (MS // 4)
        if b * off > 0 and abs(b) // (50 * MS) == abs(off) // (50 * MS):
            moves.append(v * 0.00025)
    z = np.array(moves)
    others = [local(c) for c in near]
    pending = []
    for side, train in enumerate((w, o)):
        for k in range(1, len(train.clock)):
            lo = train.clock[k - 1] - w.a + minimum * MS
            hi = train.clock[k] - w.a - minimum * MS
            if hi >= lo:
                m = max(1, (hi - lo + MS - 1) // MS)
                endpoints = np.linspace(lo / T, hi / T, m + 1)
                pending.extend(
                    (side, k, a, b) for a, b in zip(endpoints, endpoints[1:])
                )
    seen = 0
    unsure = False
    while pending and seen < LIMIT:
        side, j, a, b = pending.pop()
        seen += 1
        if impossible(left, right, others, z, side, j, a, b):
            continue
        mid = (a + b) / 2
        if witness(side, j, mid):
            if trace is not None:
                trace.append((side, j, a, b, True))
            return "interior", seen
        if b - a <= 0.0000001:
            unsure = True
            if trace is not None:
                trace.append((side, j, a, b, False))
            continue
        pending.extend([(side, j, a, mid), (side, j, mid, b)])
    return ("uncertain" if pending or unsure else "excluded"), seen


def main(root):
    check(root)
    by = calls(root)
    ps = [p for p in assemble(by, Stages()) if p.down]
    entries = {c.line: c for group in rebuild(root).values() for c in group}
    assert all(
        c.complete
        for p in ps
        for c in by[p.tag]
        if c.wearer
        and c.start <= p.o.end + 3
        and c.end >= p.w.start - 3
        and c.n in [p.o.n, p.o.n + 1]
    )
    for m in (20, 80):
        q = [decision(p, by, entries, m) for p in ps]
        print(
            "minimum",
            m,
            "intervals",
            sum(v for k, v in q),
            "maximum",
            max(v for k, v in q),
        )
        for status in ("existing", "grid", "interior", "uncertain", "excluded"):
            rows = [p.line for p, (k, _) in zip(ps, q) if k == status]
            print(status, len(rows), rows)
        grid = sum(k in ("existing", "grid") for k, v in q)
        print(
            "grid, lower, upper",
            grid,
            sum(k not in ("uncertain", "excluded") for k, v in q),
            sum(k != "excluded" for k, v in q),
        )
        assert grid == (34 if m == 20 else 21)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
