"""Conservative interval certificate for the fixed 42 descent pairs."""

from pathlib import Path
import sys
import numpy as np
from records import Stages, calls, check
from geometry import assemble, STEP, closest

BUFFER = 1e-8
GRID = np.arange(-205, 206) * STEP


def bins(offset, e):
    """In each feasible sign and bin, retain shifts interior for all admissible starts."""
    for sign in (-1, 1):
        for i in range(3):
            lower = i * 0.05
            upper = lower + 0.05
            lo = max(lower, sign * offset - 2 * e)
            hi = min(upper, sign * offset + 2 * e)
            if hi >= lo - BUFFER:
                yield GRID[
                    (abs(GRID) > BUFFER)
                    & (lo + sign * GRID > lower + BUFFER)
                    & (hi + sign * GRID < upper - BUFFER)
                ]


def eligible(p, wear, grid, e):
    w, o = p.w, p.o
    a = w.rel
    b = np.array(o.t) - w.start
    assert min(min(w.gaps), min(o.gaps)) > 2 * e + BUFFER
    z = b[None, :] + grid[:, None]
    length = np.minimum(a[-1], z[:, -1]) - np.maximum(a[0], z[:, 0])
    ok = (length >= 0.1 + 2 * e + BUFFER) & (closest(a, z) > 0.002 + 2 * e + BUFFER)
    marks = np.array(sorted(t - w.start for c in wear for t in c.t))
    ok &= closest(marks, z) > 0.001 + 2 * e + BUFFER
    for c in wear:
        if c.n != o.n or len(c.gaps) != len(o.gaps):
            continue
        if any(abs(x - y) > 0.01 + 4 * e + BUFFER for x, y in zip(c.gaps, o.gaps)):
            continue
        d = o.start - c.start
        # A possible match necessarily disqualifying the original cannot
        # disqualify an alternative if the original still qualifies.
        if abs(d) + 2 * e < 2 - BUFFER:
            continue
        ok &= np.abs(d + grid) > 2 + 2 * e + BUFFER
    return grid[ok]


def terms(a, b, shifts):
    """Return containing gap, triangular numerator, width and within-side weight."""
    t = b[None, :] + shifts[:, None]
    idx = np.searchsorted(a, t)
    mask = (idx > 0) & (idx < len(a))
    j = idx.clip(1, len(a) - 1)
    n = 2 * t - a[j - 1] - a[j]
    d = a[j] - a[j - 1]
    weight = mask / np.maximum(mask.sum(axis=1, keepdims=True), 1)
    return idx, n, d, weight


def side_gain(side, denom, e):
    idx, n, d, w = side
    w = w / denom[:, None]
    lo = np.maximum(0, 1 - (np.abs(n) + 4 * e) / (d - 2 * e))
    hi = 1 - np.maximum(np.abs(n) - 4 * e, 0) / (d + 2 * e)
    gain = w * lo - w[0] * hi[0]
    # The denominator and the change to 2t-x-y are exactly common
    # when evaluating one query in the same gap under two displacements.
    jointly = (idx == idx[0]) & (w > 0) & (w[0] > 0)

    def numerator(x):
        return w[0] * abs(n[0] + x) - w * abs(n + x)

    v = np.minimum.reduce(
        [
            numerator(x)
            for x in [
                -4 * e,
                4 * e,
                np.clip(-n, -4 * e, 4 * e),
                np.clip(-n[0], -4 * e, 4 * e),
            ]
        ]
    )
    lower = w - w[0] + v / np.where(v >= 0, d + 2 * e, d - 2 * e)
    return np.where(jointly, np.maximum(lower, gain), gain).sum(axis=1)


def gain_bounds(a, b, grid, e):
    moves = np.r_[0, grid]
    sides = [terms(a, b, moves), terms(b, a, -moves)]
    denom = sum((side[3].sum(axis=1) > 0).astype(int) for side in sides)
    assert denom[0] > 0
    z = sum(side_gain(side, np.maximum(denom, 1), e) for side in sides)
    return np.where(denom > 0, z, -np.inf)[1:]


def better(p, wear, e):
    assert 0 <= e <= 0.002
    w, o = p.w, p.o
    a = w.rel
    b = np.array(o.t) - w.start
    if min(min(w.gaps), min(o.gaps)) <= 2 * e + BUFFER:
        # A near-coincident mark can exchange order. Give it to the hypothesis.
        return 0
    safe = []
    for grid in bins(b[0], e):
        grid = eligible(p, wear, grid, e)
        gain = gain_bounds(a, b, grid, e)
        safe.append(np.sum(gain > BUFFER))
    return min(safe)


def main(root):
    check(root)
    st = Stages()
    by = calls(root)
    down = [p for p in assemble(by, st) if p.down]
    print("Fixed 42. Every inconclusive case is allowed to be a success.")
    print(
        "independent error ms, certified outside, upper limit top tenth, groups with exclusions"
    )
    for ms in (0, 0.25, 0.5, 1, 1.5, 2):
        n = np.array(
            [better(p, [c for c in by[p.tag] if c.wearer], ms / 1000) for p in down]
        )
        assert all(not p.best or k < 20 for p, k in zip(down, n))
        print(
            ms,
            sum(n >= 20),
            sum(n < 20),
            len(set(p.group for p, k in zip(down, n) if k >= 20)),
        )
        if ms == 2:
            for tag in sorted(set(p.tag for p in down)):
                x = [int(k) for p, k in zip(down, n) if p.tag == tag]
                print(
                    tag,
                    "certified failures",
                    sum(k >= 20 for k in x),
                    "of",
                    len(x),
                    "strictly better lower bounds",
                    sorted(x),
                )
            print(
                "stereo descent",
                [
                    (p.line, int(k))
                    for p, k in zip(down, n)
                    if p.tag == "061b" and p.line <= 219
                ],
            )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
