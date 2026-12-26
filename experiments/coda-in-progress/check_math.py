"""Verify analytic extrema, signed gaps and independent cross-recorder matches."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from statistics import mean
import sys

from audit import load
from coincidence import least
from inside_parts import optimize
from local_path import need
from pending import MS


def analytic(d, e):
    # Propagating either endpoint across both motion and scale budgets
    # gives an envelope of affine bounds on a signed duration.
    def rays(t):
        for rate in (F(9999, 10000), F(10001, 10000)):
            for motion in (F(1435, 1465), F(1465, 1435)):
                yield F(t, MS) * motion / rate, 2 * motion

    def order(a, b):
        return min((x - y) / (u + v) for (x, u), (y, v) in product(rays(a), rays(b)))

    return max(0, order(d, e), order(e, d))


def signed():
    grid = (-401, -160, -35, -1, 0, 1, 18, 35, 100, 226, 400)
    for x, y in product(grid, repeat=2):
        a, b = x * MS, y * MS
        exact = analytic(a, b)
        assert abs(least(a, b) - exact) < 1e-8
        assert abs(least(-a, -b) - exact) < 1e-8
        for radius in (0, 0.25, 0.5, 1, 5):
            assert need(a, b, radius)[1] == int(exact > radius)
    print("Signed propagation bounds verified for", len(grid) ** 2, "pairs.")


def solve():
    # The first two cases force interior a=1/3 and b=2/3 when combined.
    data = [("first", 1, 3, 0, 2), ("last", 1, 0, 3, 3), ("fixed", 4, -1, 1, 4)]
    values, _ = optimize(data, 1, 4)
    _, zero, both = values[0]
    assert both == (0, F(1, 3), F(2, 3))
    assert zero[0] > 0
    data.extend([("first", 2, 4, 0, 1), ("last", 3, 0, -5, 2), ("fixed", 1, 0, 0, 3)])
    # Check the minima including every deletion against explicit clipped
    # errors, and every competing pair on a rational grid.
    for omit, alone, full in optimize(data, 1, 4)[0]:

        def error(a, b):
            scores = defaultdict(list)
            for g, m, x, z, y in data:
                if g != omit:
                    scores[g].append(abs(min(4, max(1, m + x * a + z * b)) - y))
            return mean(mean(grp) for grp in scores.values())

        for calc in (alone, full):
            assert abs(float(error(*calc[1:]) - calc[0])) < 1e-12
        for i, j in product(range(31), repeat=2):
            v = error(F(i, 30), F(j, 30))
            assert full[0] <= v + 1e-12
            if not j:
                assert alone[0] <= v + 1e-12
    print("Clipped two-coefficient optimizer recovered interior solution and verified grid limits.")


def cross(out):
    def key(r):
        return tuple(
            r[s] for s in ("panel", "tag", "C", "k", "B", "cue", "other", "other_C", "other_B")
        )

    tests = {key(r): r for r in load(out / "coincidence.tsv")}
    held = [r for r in load(out / "held_links.tsv") if r["hold"] == "2" and r["shift"] == "0"]
    assert len(held) == len(tests)
    for row in held:
        r = tests[key(row)]
        assert all(r[k] == row[k] for k in ("C_error", "B_error", "map_C", "map_B"))
        dt = [round(float(r[k]) * MS) for k in ("first_wait", "second_wait")]
        assert abs(analytic(*dt) - float(r["cue_eps"])) < 1e-8
    for row in load(out / "local_path.tsv"):
        if row["speed"] == "1450" and row["ppm"] == "100":
            for field in ("cue", "cross", "within"):
                eps = float(tests[key(row)][field + "_eps"])
                fail = int(row[field + "_motion_fail"])
                assert fail == int(eps > float(row["eps"]))
    counts = {
        (r["panel"], r["shift"]): r for r in load(out / "held_checks.tsv") if r["hold"] == "2"
    }
    for r in load(out / "coincidence_decoys.tsv"):
        z = counts.pop((r["panel"], r["offset"]))
        assert (r["attempts"], r["unique"], r["multiple"]) == (z["n"], z["hits"], z["multiple"])
    assert not counts
    print(len(tests), "held-out identities, residuals, motion flags and all decoy counts agree.")


if __name__ == "__main__":
    signed()
    solve()
    cross(Path(sys.argv[1]))
