"""Independent exact check using only the CSV loader in audit.py."""

import sys
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from statistics import median, mean

from audit import read, load, equal


def cap(x, a=200, b=550):
    return min(b, max(x, a))


def make(raw, mode):
    locations, on, off = raw
    for (tag, _, _), rows in locations.items():
        events = sorted((v, i, h) for i, x, _, _ in rows for h, v in enumerate(x))
        byid = {i: (x, r, f) for i, x, r, f in rows}
        for c, x, r, f in rows:
            if not f or (mode != "all" and float(f) != 1):
                continue
            if sum(v == x[0] for v, i, h in events) != 1 or x[0] + 550 > off[tag]:
                continue
            if len(x) > 1 and x[1] - x[0] <= 200:
                continue
            earlier = [
                (v, i, h)
                for v, i, h in events
                if v < x[0] and byid[i][1] != r and (h == 0 or mode != "onset")
            ]
            if not earlier:
                continue
            end, b, h = earlier[-1]
            if h or end < on[tag] or (len(earlier) > 1 and earlier[-2][0] == end):
                continue
            z, rb, fb = byid[b]
            if not fb or (mode != "all" and float(fb) != 0) or not 35 <= x[0] - end <= 400:
                continue
            if len(z) > 1 and z[1] <= x[0] + 35:
                continue

            def history(role, status):
                items = sorted(
                    (-t[0], i, F(t[1] - t[0]))
                    for i, t, a, g in rows
                    if (a, g) == (role, status)
                    and len(t) > 1
                    and t[0] >= end - 60000
                    and t[1] < end
                )
                return items[:3]

            hc, hb = history(r, f), history(rb, fb)
            aa = {
                i
                for i, t, a, g in rows
                if g
                and not float(g)
                and a not in (r, rb)
                and t[0] < x[0]
                and abs(t[0] - end) <= 150
            }
            info = (tag, b, c, hc, hb, aa)
            if not hc or not hb:
                yield info, None
                continue
            m = cap(median([a for _, _, a in hc]))
            lag = F(x[0] - end)
            h = cap(median([a for _, _, a in hb]), lag + 35, lag + 200)
            seen = min(F(z[1] - z[0]), lag + 200) if len(z) > 1 else lag + 200
            y = min(550, F(x[1] - x[0])) if len(x) > 1 else 550
            yield info, (F(m), F(seen - h), F(y), F(cap(hc[0][-1])), F(cap((m + seen) / 2)))


def check(raw, out):
    expected = {(x["panel"], int(x["C"])): x for x in load(out / "news_cases.tsv")}
    results = {x["panel"]: x for x in load(out / "news.tsv")}
    for mode in ("wearer", "all", "onset"):
        by = defaultdict(list)
        for (tag, b, c, hc, hb, aa), p in make(raw, mode):
            q = expected.pop((mode, c))
            assert int(q["B"]) == b and q["tag"] == tag
            assert aa == set(map(int, q["A"].split(","))) if aa else not q["A"]
            for seq, col in ((hc, "C_history"), (hb, "B_history")):
                assert ",".join(str(i) for _, i, _ in seq) == q[col]
            if not p:
                assert not q["savings_ms"]
                continue
            m, d, y, _, _ = p
            equal(d, q["surprise_ms"])
            equal(abs(y - m) - abs(y - cap(m + d / 2)), q["savings_ms"])
            group = {"091a": "090a", "100b": "097a", "134a": "133a"}.get(tag, tag)
            by[group].append(p)
        print(mode, sum(map(len, by.values())), len(by))
        if mode == "onset":
            continue

        def avg(f):
            return mean(mean(f(*p) for p in group) for group in by.values())

        for lower, suffix in ((200, "_base"), (300, "_300")):
            q = results[mode + suffix]

            def score(v, y):
                return abs(cap(v, lower) - max(lower, y))

            def gain(weight):
                return avg(lambda m, d, y, *_: score(m, y) - score(m + d * weight, y))

            equal(avg(lambda m, d, y, *_: score(m, y)), q["own"])
            equal(avg(lambda m, d, y, last, di: score(last, y)), q["last"])
            equal(avg(lambda m, d, y, last, di: score(di, y)), q["direct"])
            equal(avg(lambda m, d, y, *_: score(m - d / 2, y)), q["reverse"])
            equal(gain(F(1, 2)), q["mean"])
            # Exact exhaustive knots. No assumption of convexity after clipping.
            knots = {F(0), F(1)}
            for group in by.values():
                for m, d, y, *_ in group:
                    if d:
                        knots.update((t - m) / d for t in (lower, 550, y) if 0 < (t - m) / d < 1)
            best, negative = max((gain(w), -w) for w in knots)
            equal(best, q["best_gain"])
            equal(-negative, q["weight"])
            print(lower, len(knots), round(float(best), 6))
    if expected:
        raise ValueError(f"{len(expected)} unreproduced rows")


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("use Python without -O")
    raw = read(Path(sys.argv[1]), Path(sys.argv[2]))
    check(raw, Path(sys.argv[3]))
