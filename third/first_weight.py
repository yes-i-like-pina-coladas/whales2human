"""Smallest attainable empirical absolute error over constant convex weights.

No out-of-sample interpretation. See first-weight.md. Work in exact fractions.
"""

from fractions import Fraction as F


def optimize(cases, elapsed):
    """Return leftmost solution, empirical error, gains and row-specific floor."""
    if not cases:
        return (None,) * 6
    points = {F(), F(1, 2), F(1)}
    records = []
    lower = F()
    floor = F(elapsed)
    for a, b, y in cases:
        a, b, y = map(F, (a, b, y))
        if y <= floor:
            raise ValueError("answer must still be ahead on the measured clock")
        records.append((a, b, y))
        if a != b:
            for knot in (y, floor):
                w = (knot - b) / (a - b)
                if 0 < w < 1:
                    points.add(w)
        low = max(floor, min(a, b))
        high = max(floor, a, b)
        lower += max(low - y, y - high, F())

    def loss(w):
        return sum(abs(max(floor, b + w * (a - b)) - y) for a, b, y in records) / len(records)

    best, w = min((loss(w), w) for w in points)
    return (w, best, loss(F(1)) - best, loss(F()) - best, lower / len(records), len(points))
