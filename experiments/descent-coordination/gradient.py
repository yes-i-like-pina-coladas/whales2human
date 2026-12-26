"""Exact gradient certificate for the remaining ±1 ms subproblem (2276)."""

from fractions import Fraction as F
import sys
from pathlib import Path
import numpy as np
from audit import rebuild, MS, STEP, BIN
from records import check


def forms(w, o):
    """Affine-coordinate matrices. Units are milliseconds."""
    n = 11
    base = np.array([F(t - w.a, MS) for t in w.clock + o.clock] + [F(52)], object)
    radii = np.array([F(1)] * 10 + [F(2)], object)
    identity = np.array([[F(int(i == j)) for j in range(n)] for i in range(n)], object)
    a = identity[:5]
    b = identity[5:10]
    moved = b - b[0] + a[0] + identity[10]
    parts = []
    for cmp, direction in [(b, -1), (moved, 1)]:

        def interval(row):
            return row @ base - abs(row) @ radii

        assert interval(a[-1] - cmp[0]) > 100
        assert interval(cmp[-1] - a[0]) > 100
        terms = []
        for x, y in [(a, cmp), (cmp, a)]:
            v = []
            for query in y:
                for edge in x:
                    diff = query - edge
                    sep = abs(diff @ base) - abs(diff) @ radii
                    # The observation only has to keep its sign. Alternatives
                    # must remain outside the 2 ms dead zone throughout.
                    assert sep > (2 if direction > 0 else 0)
                for left, right in zip(x, x[1:]):
                    if (query - left) @ base > 0 and (right - query) @ base > 0:
                        v.append((2 * query - left - right, right - left))
            assert v
            terms.extend((n, d, F(direction, 2 * len(v))) for n, d in v)
        parts.extend(terms)
    assert (b[0] - a[0]) @ base == F(978, 10)
    # The first/second (intervals) screen cannot enter only under a shift.
    # No other wearer is nearby, verified by the main function.
    return base, radii, parts


def floor(base, radii, parts):
    lo = np.full(len(base), F(0), object)
    hi = lo.copy()
    center = F(0)
    for h, c, k in parts:
        n, d = h @ base, c @ base
        nr, dr = abs(h) @ radii, abs(c) @ radii
        assert d > dr
        center += k * (1 - abs(n) / d)
        for j in np.flatnonzero((h != 0) | (c != 0)):
            term = h[j] * c - c[j] * h
            m = k * (term @ base)
            r = abs(k) * (abs(term) @ radii)
            vals = [x / y**2 for x in [m - r, m + r] for y in [d - dr, d + dr]]
            if n > nr:
                vals = [-v for v in vals]
            elif n >= -nr:
                vals = vals + [-v for v in vals]
            lo[j] += min(vals)
            hi[j] += max(vals)
    cost = np.maximum(abs(lo), abs(hi)) * radii
    return center - sum(cost), int(cost.argmax())


def derivative(base, radii, right):
    # Absolute offset (left edge) or positive move from the observation (right).
    # All fractional positions are in the same gaps by the checks here and in forms().
    z = base.copy()
    r = radii.copy()
    n = 11
    axes = np.array([[F(int(i == j)) for j in range(n)] for i in range(n)], object)
    x, y = axes[:5], axes[5:10]
    if right:
        z[-1] = r[-1] = F(21, 10)
        v = y + axes[-1]
    else:
        v = y - y[0] + x[0] + axes[-1]
    assert (x[-1] - v[0]) @ z - abs(x[-1] - v[0]) @ r > 100
    assert (v[-1] - x[0]) @ z - abs(v[-1] - x[0]) @ r > 100
    # In a qualifying observation x1 precedes y0 by >2 ms. A rightward
    # displacement can only increase the separation of these two marks.
    for i, a in enumerate(x):
        for j, b in enumerate(v):
            if (i, j) == (1, 0) and right:
                assert (y[0] - x[1]) @ base - abs(y[0] - x[1]) @ radii > 0
                continue
            assert abs((a - b) @ z) - abs(a - b) @ r > 2
    low = high = F(0)
    for fixed, queries in [(x, v), (v, x)]:
        active = []
        for a, b in zip(fixed, fixed[1:]):
            group = []
            for query in queries:
                if (query - a) @ z > 0 and (b - query) @ z > 0:
                    h = 2 * query - a - b
                    k = h @ z
                    margin = abs(h) @ r
                    possible = [-1, 1] if abs(k) <= margin else [1 if k > 0 else -1]
                    group.append([-sign * h[-1] for sign in possible])
            active.append((group, b - a))
        count = sum(len(g) for g, _ in active)
        assert count > 0
        for group, c in active:
            assert c[-1] == 0
            d, dr = c @ z, abs(c) @ r
            vals = [
                v / (2 * count * width)
                for v in [sum(min(t) for t in group), sum(max(t) for t in group)]
                for width in [d - dr, d + dr]
            ]
            low += min(vals)
            high += max(vals)
    print(
        "  right" if right else "  left",
        "slope bounds per ms",
        round(float(low), 9),
        round(float(high), 9),
    )
    assert (low * F(1, 4) > F(1, 10**8)) if right else high < 0


def check_box(base, radii, parts):
    boxes = [(base, radii)]
    total = 0
    worst = F(1)
    while boxes and total < 100000:
        x, r = boxes.pop()
        total += 1
        g, i = floor(x, r, parts)
        if g > F(1, 10**8):
            worst = min(worst, g)
        else:
            assert r[i] > F(1, 10**10)
            r1 = r.copy()
            r1[i] /= 2
            for sign in (-1, 1):
                y = x.copy()
                y[i] += sign * r1[i]
                boxes.append((y, r1))
        if total in [100, 1000, 10000]:
            print("  boxes visited / pending", total, len(boxes), flush=True)
    print(
        "  boxes",
        total,
        "unresolved",
        len(boxes),
        "min proven gain over certified boxes",
        round(float(worst), 10),
    )
    return not boxes


def proof(w, o):
    x, r, parts = forms(w, o)
    bands = []
    for i, j, uncertainty in [(2, 1, 4), (4, 2, 4), (1, 0, 2)]:
        center = w.clock[i] - w.a - (o.clock[j] - o.a)
        bands.append((center - (uncertainty + 2) * MS, center + (uncertainty + 2) * MS))
    assert bands[0][0] > BIN and bands[-1][1] < 2 * BIN
    assert bands[0][1] < bands[1][0] and bands[1][1] < bands[2][0]
    max_eligible = BIN // STEP - 3 * (4 * MS // STEP)
    assert 10 * (4 * MS // STEP) >= max_eligible
    print("line", w.line, "max choices", max_eligible)
    for side in [False, True]:
        derivative(x, r, side)
    x[-1] = F(53)
    r[-1] = F(0)
    first = check_box(x, r, parts)
    x[-1] = F(54)
    x[0] -= F(35, 100)
    x[5] += F(35, 100)
    r[0] = r[5] = F(65, 100)
    second = check_box(x, r, parts)
    return first and second


def main(root):
    check(root)
    data = rebuild(root)
    group = next(g for g in data.values() if any(c.line == 2276 for c in g))
    x, y = [next(c for c in group if c.line == q) for q in (2276, 2277)]
    assert x.role and not y.role and x.phase == "descent"
    assert not any(
        c.role
        and c.line != x.line
        and c.a <= y.b + 2100 * MS
        and c.b >= x.a - 2100 * MS
        for c in group
    )
    print("all actual retained cases precluded", proof(x, y))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
