"""Recount opportunities without calling the original clock or phase routines.

Uses the same input parser and exclusions. Reads the two private replay tables.
"""

import csv
import sys
from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path

import numpy as np
from records import PANELS, S19, E, S, read


def inside(times, trains):
    # For tick multiples count events 1 to 4 fifths old, end excluded.
    return np.searchsorted(trains, times - 200000, side="right") > np.searchsorted(
        trains, times - 800000, side="right"
    )


def grid(inp, bad, out):
    saved = defaultdict(list)
    with (out / "ticks.csv").open() as f:
        for r in csv.DictReader(f):
            saved[r["view"]].append(r)
    counts = Counter()
    for name, (cs, stop, _) in inp.items():
        valid = [x for x in cs if x not in bad]
        b = np.array([x.t for x in valid if x.b], dtype=np.int64)
        a = np.array([x.t for x in valid if not x.b], dtype=np.int64)
        clicks = np.array(
            sorted(z for x in valid if not x.b for z in x.clicks), dtype=np.int64
        )
        iso = clicks[np.diff(clicks, prepend=0) >= 600000]
        schedule = np.arange(0, stop - 200000 + 1, 200000, dtype=np.int64)
        aug = np.r_[-10 * S, b, stop + 1]
        k = np.searchsorted(aug, schedule, side="right")
        age = schedule - aug[k - 1]
        ticks = schedule[(age >= S) & (age <= 8 * S)]
        y = aug[np.searchsorted(aug, ticks, side="right")] <= ticks + 200000
        flags = inside(ticks, a)
        post = inside(ticks, iso)
        assert np.array_equal(ticks, [int(r["t"]) for r in saved[name]])
        assert np.array_equal(flags, [int(r["flag"]) for r in saved[name]])
        assert np.array_equal(y, [int(r["y"]) for r in saved[name]])
        p = next(p[0] for p in PANELS if cs[0].tag[:3] in p)
        counts[p, "N"] += len(ticks)
        counts[p, "mismatch"] += int(sum(flags != post))
        counts[p, "hits"] += int(sum(y & flags))
        counts[p, "targets"] += int(sum(y))
        counts[p, "flags"] += int(sum(flags))
    print("independent clock count", counts)


def rate(left, right):
    # Piecewise-linear triangular weight on every open gap. Brute-force
    # enumeration of triples instead of the primary binary search.
    total = []
    for xs, ys in [(left, right), (right, left)]:
        for lo, h in zip(xs, xs[1:]):
            for y in ys:
                if lo < y < h:
                    total.append(1 - abs(2 * y - lo - h) / (h - lo))
    return sum(total) / max(len(total), 1)


def admissible(x, y):
    apart = all(abs(i - j) > 2000 for i in x for j in y)
    return apart and max(x[0], y[0]) + 100000 <= min(x[-1], y[-1])


def recount(inp, bad, out, stereo):
    with (out / "pairs.csv").open() as f:
        saved = {(r["view"], int(r["B"])): r for r in csv.DictReader(f)}
    results = defaultdict(list)
    for view, (calls, stop, _) in inp.items():
        own = [b for b in calls if b.b and b not in bad]
        for j, b in enumerate(own):
            if len(b.clicks) < 3:
                continue
            candidates = []
            for a in calls:
                if a.b or a in bad or len(a.clicks) < 3 or b.end < a.t or a.end < b.t:
                    continue
                if admissible(a.clicks, b.clicks):
                    candidates.append((abs(b.t - a.t), a.line, a))
            if not candidates:
                continue
            a = min(candidates)[2]
            comparisons = {}
            for dt in range(-99000, 100000, 1000):
                if (a.t + dt - b.t) // 100000 != (a.t - b.t) // 100000:
                    continue
                moved = [c + dt for c in a.clicks]
                if moved[0] >= 0 and moved[-1] < stop and admissible(moved, b.clicks):
                    comparisons[dt] = rate(moved, b.clicks)
            if len(comparisons) < 25:
                continue
            record = saved.pop((view, b.line))
            assert int(record["A"]) == a.line and int(record["count"]) == len(
                comparisons
            )
            vals = np.array(list(comparisons.values()))
            x = comparisons[0]
            soft = max(val for dt, val in comparisons.items() if abs(dt) <= 2000)
            assert abs(float(record["actual"]) - x) < 1e-10
            assert abs(float(record["control"]) - vals.mean()) < 1e-10
            nxt = own[j + 1].t if j + 1 < len(own) else 10**16
            keep = 200000 + max(a.end, b.end) <= nxt <= b.t + 8 * S
            assert bool(record["seconds"]) == keep
            if keep:
                assert float(record["seconds"]) == (nxt - b.t) / S

            def rank(v):
                return np.count_nonzero(vals > v + 1e-10) / len(vals)

            summary = (
                int(rank(x) < 0.1),
                int(rank(soft) < 0.1),
                int(keep),
                x - vals.mean(),
            )
            panel = next(p[0] for p in PANELS if b.tag[:3] in p)
            results[panel].append(summary)
            if view == "061b" and (a.line, b.line) in stereo:
                results["stereo"].append(summary)
    assert not saved
    for p, v in results.items():
        print(
            "top tenth",
            p,
            len(v),
            np.sum(v, axis=0)[:3].astype(int).tolist(),
            "pair mean",
            round(float(np.mean(v, 0)[3]), 6),
        )


def fast(root):
    with (root / "S19A" / S19).open(encoding="utf-8-sig", newline="") as f:
        lines = dict(enumerate(csv.DictReader(f), 2))
    for a, b in [(2745, 2746), (2754, 2755)]:
        x, y = lines[a], lines[b]
        assert (
            x["Tag"] == y["Tag"] == "sw091b"
            and x["Focal"] == "0.0"
            and y["Focal"] == "1.0"
        )
        late = Decimal(y["TsTo"]) - Decimal(x["TsTo"])
        print(
            "receiver lines",
            a,
            b,
            "ms lag, margin",
            float(late * 1000),
            float((Decimal(x["ICI1"]) - late) * 1000),
        )


if __name__ == "__main__":
    root, out = map(Path, sys.argv[1:3])
    series, bad, inp = read(root)
    grid(inp, bad, out)
    fast(root)
    sys.path.insert(0, str(E))
    import stereo_caller_label as st

    st.verify(root)
    cs = st.load_rows(root / st.S19A_NAME)
    st.measure(cs, root / "S07", Counter())
    ms = [c for c in cs if c["delay"] is not None]
    stereo = {
        (x["line"], y["line"])
        for x in ms
        for y in ms
        if abs(x["delay"] - y["delay"]) > 4
    }
    recount(inp, bad, out, stereo)
