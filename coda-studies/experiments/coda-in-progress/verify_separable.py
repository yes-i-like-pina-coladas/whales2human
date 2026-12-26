"""Check the attainable gaps by intersecting inequalities, with no suffix data."""

import csv
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys


def load(folder, name):
    with (folder / (name + ".tsv")).open() as fp:
        return list(csv.DictReader(fp, delimiter="\t"))


def estimates(v, w, base=0, gain=F(1)):
    p, q, x, y = v

    def overlap(a, b):
        if w is None:
            return abs(a - b)
        return max(0, min(a + w, b + w) - max(a, b))

    def change(a, b):
        return gain * (overlap(a, b) - overlap(p, q))

    i = change(x, q)
    j = change(p, y)
    return [base, base + i, base + j, base + i + j, base + change(x, y)]


def first_feasible(v, threshold, strict=False):
    """Find the first feasible width, or any strictly better one in strict mode."""
    p, q, x, y = v
    points = sorted(set([0] + [abs(a - b) for a, b in product([p, x], [q, y])]))
    if threshold == 0 and not strict:
        return F(0)

    def signed(w):
        *r, z = estimates(v, w)
        return [z - t for t in r]

    for lo, hi in zip(points, points[1:]):
        segments = [(F(lo), F(hi))]
        for f, g in zip(signed(lo), signed(hi)):
            keep = []
            for a, b in segments:
                for direction in (-1, 1):
                    left, right = direction * f - threshold, direction * g - threshold
                    if min(left, right) >= 0:
                        keep.append((a, b))
                    elif max(left, right) >= 0:
                        t = lo + (hi - lo) * F(left, left - right)
                        if left >= 0 and t >= a:
                            keep.append((a, min(b, t)))
                        if right >= 0 and t <= b:
                            keep.append((max(t, a), b))
            segments = keep
        if segments and not strict:
            return min(a for a, b in segments)
        # Each signed constraint is affine on this interval. If it equals
        # the bound at an interior point it equals it on the whole segment.
        for a, b in segments:
            t = (a + b) / 2
            if min(map(abs, signed(t))) > threshold:
                return t


def key(r):
    return tuple(r[s] for s in ("source", "tag", "A", "B", "C", "starts"))


def check_tables(folder):
    seq = [x for x in load(folder, "opportunities") if int(x["scorable"])]
    forecasts = load(folder, "separable")
    upper = load(folder, "width_limits")
    assert len({key(r) for r in seq}) == len(seq) == len(upper) == len(forecasts) / 2
    for r in seq:
        v = [F(r[k + "_ms"]) for k in ("prior_A", "prior_B", "now_A", "now_B")]
        base, lower, cap = map(F, [r["own_ms"], r["floor_ms"], r["cap_ms"]])
        for feature, w in (("separation", None), ("overlap", 150)):
            (record,) = [x for x in forecasts if key(x) == key(r) and x["feature"] == feature]
            z = estimates(v, w, base, F(1, 2))
            assert all(lower <= u <= cap for u in z)
            names = ("own", "A", "B", "add", "joint")
            assert z == [F(record[k + "_ms"]) for k in names]
            tied = ",".join(k for k, f in zip(names[:-1], z[:-1]) if f == z[-1])
            assert tied and tied == record["ties"] == record["raw_ties"]
            assert all(
                F(record[k]) == 0
                for k in (
                    "gap_ms",
                    "raw_gap_ms",
                    "distinct",
                    "center_safe",
                    "arrival_lower_ms",
                    "certified",
                )
            )
        (u,) = [x for x in upper if key(x) == key(r)]
        top = F(u["max_unit_ms"])
        assert F(u["max_half_ms"]) == top / 2
        assert first_feasible(v, top) == F(u["width_ms"])
        assert first_feasible(v, top, strict=True) is None
        assert int(u["unit_above_10"]) == (top > 10)
        assert int(u["half_above_10"]) == (top > 20)
    print(len(forecasts), "forecast ties and", len(seq), "width limits checked by inequalities")


def check_examples():
    from separable import best, distances, screen

    vv = [-240, -180, -150, -270]
    pos = screen(vv, 500, 0, 1000)
    assert F(pos["gap_ms"]) == 30 and F(pos["arrival_lower_ms"]) == 20 and pos["certified"]
    assert not screen(vv, 500, 0, 1000, h=15)["center_safe"]
    assert not screen(vv, 500, 500, 1000)["distinct"]
    assert best((0, 0, 0, 0)) == (0, 0)
    try:
        screen([0, 5, -5, 1], 500, 0, 1000)
    except ValueError:
        pass
    else:
        raise AssertionError("Future observation accepted")
    # Crossings, reversed labels, simultaneous points and clipping.
    for v in product((-300, -210, -190, -110), repeat=4):
        top, w = best(distances(*v))
        assert first_feasible(v, top) == w
        assert first_feasible(v, top, strict=True) is None
        for base in (35, 400, 958):
            f = screen(v, base, 15, 1000)
            for shift in product((-5, 5), repeat=4):
                z = estimates([x + h for x, h in zip(v, shift)], 150, base, F(1, 2))
                k = [min(1000, max(15, x)) for x in z]
                assert F(f["arrival_lower_ms"]) <= min(abs(k[-1] - x) for x in k[:-1])
    print("Synthetic positive, cutoff checks, 256 configurations and 12,288 error corners passed")


if __name__ == "__main__":
    check_tables(Path(sys.argv[1]))
    check_examples()
