"""Independent check of first-interval tables on integer clocks and dense weight grids.

Does not import the first_interval, first_weight, credit or quick calculations.
"""

import csv
import sys
from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path

import numpy as np

import fixed
import records
import windows
from records import MS, S

GRID = 100000
SPEED = 1450


def compare(actual, expected):
    if len(actual) != len(expected):
        raise AssertionError((actual, expected))
    for a, b in zip(actual, expected):
        if b is None:
            ok = a == "NA"
        elif isinstance(b, (int, str)):
            ok = a == str(int(b)) if isinstance(b, int) else a == b
        else:
            ok = abs(float(a) - float(b)) < 0.00000051
        if not ok:
            raise AssertionError((actual, expected))


def lower(t, upper=False):
    return t / MS + (15 + 20 / 1.45 if upper else -15 - 30 / 1.45)


def leads(t1, t2):
    return (lower(t2 - t1), lower(t2 - t1, True))


def waiting(g, t):
    return (g - (t + 15) * MS) * SPEED > 10 * S


def valid(a, b, c, t, lag):
    return c.gaps[0] > t * MS and all(
        (c.t + (t - 15 - lag) * MS - p.clicks[1]) * SPEED > 30 * S for p in (a, b)
    )


def gains(table, t, old):
    if not table:
        return (None,) * 8
    totals = [0] * 4
    wins = 0
    history = True
    for a, b, c, h in table:
        u = 0 if old else t * MS
        target = h if old else c
        da, db = (abs(target - max(v, u)) for v in (a, b))
        twice = abs(2 * target - max(2 * u, a + b))
        totals[0] += 2 * da
        totals[1] += 2 * db
        totals[2] += twice
        if h is None or old:
            history = False
        else:
            totals[3] += 2 * abs(target - max(u, h))
        wins += twice < min(2 * da, 2 * db)
    x, y, z, h = [v / (2 * len(table) * MS) for v in totals]
    return (x, y, z, h if history else None, x - z, y - z, h - z if history else None, wins)


def weights(row, key, table, t):
    if not table:
        compare(row, [*key, 0, *([None] * 6)])
        return None
    # Each absolute loss is |A-B|-Lipschitz in the weight.
    # A grid point lies within half a step of every w in [0,1].
    h = np.linspace(0, 1, GRID + 1)
    cost = np.zeros(len(h))
    individual = 0
    Lipschitz = 0
    knots = {Fraction(0), Fraction(1, 2), Fraction(1)}
    for a, b, c, _ in table:
        aa, bb, cc = [v / MS for v in (a, b, c)]
        errors = np.abs(np.maximum(t, (1 - h) * bb + h * aa) - cc)
        cost += errors
        individual += np.min(errors)
        Lipschitz += abs(aa - bb)
        if a != b:
            for v in (c, t * MS):
                if min(a, b) < v < max(a, b):
                    knots.add(Fraction(abs(v - b), abs(a - b)))
    cost /= len(table)
    w = Fraction(row[7])
    if w not in knots:
        raise AssertionError(w)
    reported = sum(abs(max(t * MS, a * w + (1 - w) * b) - c) for a, b, c, _ in table) / (
        len(table) * MS
    )
    # Check the displayed value and both gains at the nominated w. Check also
    # the row-by-row optimum (where the fitted weight can depend on the target).
    best_row = 0
    for a, b, c, _ in table:
        endpoints = sorted([max(t * MS, a), max(t * MS, b), c])
        best_row += abs(c - endpoints[1])
    denom = len(table) * MS
    compare(
        row,
        [
            *key,
            len(table),
            str(w),
            reported,
            cost[-1] - float(reported),
            cost[0] - float(reported),
            best_row / denom,
            len(knots),
        ],
    )
    tol = Lipschitz / (2 * GRID * len(table)) + 1e-8
    if (
        not -1e-8 <= np.min(cost) - float(reported) <= tol
        or not -1e-8 <= individual / len(table) - best_row / denom <= tol
    ):
        raise AssertionError("dense grid inconsistent")
    # Independent global lower certificate on integer units. Each segment has
    # a constant derivative. Propagate its change from one endpoint to the next.
    x = Fraction(0)
    value = sum(abs(c - max(t * MS, b)) for a, b, c, _ in table)
    candidates = [(value, x)]
    for right in sorted(knots)[1:]:
        mid = (x + right) / 2
        derivative = 0
        for a, b, c, _ in table:
            guess = a * mid + b * (1 - mid)
            if guess > t * MS:
                derivative += (a - b) * (1 if guess > c else -1)
        value += (right - x) * derivative
        candidates.append((value, right))
        x = right
    if min(candidates) != (reported * denom, w):
        raise AssertionError(("slope check", w))
    return tol


def shared(tape, x, j, radius):
    moment = x.clicks[j]
    return any(
        y.line != x.line and any(abs(t - moment) <= radius * MS for t in y.clicks)
        for y in tape.calls
    )


def early(tag, issue):
    for line in (421, 558, 582, 962, 1166, 1169):
        calls = [tag.calls[tag.pos[i]] for i in range(line, line + 3)]
        keys = sorted(
            (x.line, j + 1) for x in calls for j in range(len(x.clicks)) if shared(tag, x, j, 10)
        )
        for count in range(len(keys) + 1):
            for removed in combinations(keys, count):
                times = [
                    [t for j, t in enumerate(x.clicks, 1) if (x.line, j) not in removed]
                    for x in calls
                ]
                if min(map(len, times)) < 3:
                    raise AssertionError(removed)
                desc = ",".join(f"{r}.{j}" for r, j in removed) or "-"
                a, b, c = [(x[1] - x[0]) / MS for x in times]
                limits = []
                for p in [(1,), (0, 1)]:
                    for tick in times[2][:2]:
                        for upper in (False, True):
                            limits.append(min(lower(tick - times[j][1], upper) for j in p))
                issue("EARLY", [line, desc], [a, b, c, c - a, c - b, *limits])


def verify(root, path):
    expected = {}
    sizes = {"FLOW": 4, "MAE": 5, "WEIGHT": 5, "CASE": 6, "EARLY": 2}
    with path.open() as src:
        for record in csv.reader(src, delimiter="\t"):
            if record[1] in ["A", "panel"]:
                continue
            k = tuple(record[: 1 + sizes[record[0]]])
            if k in expected:
                raise ValueError(k)
            expected[k] = record
    count = Counter(k[0] for k in expected)

    def take(name, ids):
        return expected.pop((name, *map(str, ids)))

    def issue(name, ids, body):
        compare(take(name, ids), [name, *ids, *body])

    source = records.inputs(root, {"S19A"})["S19A"][0]
    tags = records.timelines(source)
    attach = records.wear_times()
    all_pairs = fixed.choose(tags, attach)
    tolerances = []
    early(tags["061b"], issue)
    for panel in ("stagger", "offset"):
        keep = windows.first_windows(all_pairs, panel)
        cases = []
        for w in keep:
            a, b = w.a, w.b
            ctx = tags[a.tag]
            lab = fixed.label(ctx, attach, w)
            c = lab.c
            if c is None or c.t <= b.t:
                continue
            h = windows.past_form(ctx, a, 1)
            raw = [v.gaps[0] if v else None for v in (a, b, c, h)]
            clean = not any(shared(ctx, x, j, 2) for x in (a, b, c) for j in (0, 1))
            checks = [valid(a, b, c, t, lag) for lag in (0, 100) for t in (0, 200)]
            loc = [panel, w.kind, w.tag, a.line, b.line, c.line]
            issue(
                "CASE",
                loc,
                [
                    lab.next_after_b,
                    clean,
                    h.line if h else None,
                    *[v / MS if v is not None else None for v in raw],
                    min(leads(x.clicks[1], c.t)[0] for x in (a, b)),
                    *checks,
                    waiting(c.gaps[0], 200),
                ],
            )
            cases.append((w, lab, raw, clean))
        for t, lag in [(0, 0), (0, 100), (200, 0), (200, 100)]:
            selected = []
            for arm in ("near", panel):
                all_n = [w for w in keep if w.kind == arm]
                known = sum(bool(fixed.label(tags[w.tag], attach, w).c) for w in all_n)
                after = [r for r in cases if r[0].kind == arm]
                pending = [r for r in after if r[2][2] > t * MS]
                ok = [r for r in pending if valid(r[0].a, r[0].b, r[1].c, t, lag)]
                issue(
                    "FLOW",
                    [panel, arm, t, lag],
                    [
                        len(all_n),
                        known,
                        len(after),
                        len(pending),
                        len(ok),
                        sum(waiting(r[2][2], t) for r in ok),
                    ],
                )
                selected.extend(ok)
            for name in (
                "all",
                "061b",
                "immediate",
                "clean",
                "omit",
                "assured",
                "prior",
                "earlier_target",
            ):
                by_arm = {"near": [], panel: []}
                for w, lab, raw, clean in selected:
                    use = {
                        "all": True,
                        "061b": w.tag == "061b",
                        "immediate": lab.next_after_b,
                        "clean": clean,
                        "omit": w.a.line not in [558, 582],
                        "assured": waiting(raw[2], t),
                        "prior": raw[-1] is not None,
                        "earlier_target": raw[-1] is not None,
                    }
                    if use[name]:
                        by_arm[w.kind].append((w.tag, raw))
                days = {arm: set(z[0] for z in items) for arm, items in by_arm.items()}
                paired = len(days[panel].intersection(days["near"]))
                for arm, group in by_arm.items():
                    data = [z[1] for z in group]
                    key = [panel, arm, t, lag, name]
                    issue(
                        "MAE",
                        key,
                        [
                            len(data),
                            len(days[arm]),
                            paired,
                            *gains(data, t, name == "earlier_target"),
                        ],
                    )
                    if name != "earlier_target":
                        tol = weights(take("WEIGHT", key), ["WEIGHT", *key], data, t)
                        if tol:
                            tolerances.append(tol)
    if expected:
        raise AssertionError(next(iter(expected)))
    print("Verified", ", ".join(f"{n} {name}" for name, n in count.items()))
    print("Exact slopes checked. Maximum dense grid tolerance in ms", f"{max(tolerances):.6f}")


if __name__ == "__main__":
    verify(Path(sys.argv[1]), Path(__file__).parent / "first-checks" / "intervals.txt")
