"""Independent check of masked pulse assignments, three-way overlaps and timing.
Only the standard library, the two quick inputs and verify.py's Decimal reader.
"""

import csv
import runpy
import sys
from bisect import bisect_left
from collections import Counter, defaultdict
from decimal import Decimal as D
from itertools import combinations, pairwise, permutations, product
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
reader = runpy.run_path(str(HERE / "verify.py"))
LABELS = "ABC"


def records(root):
    periods = {
        r["tag"][-4:]: (D(r["on_whale_s"]), D(r["off_whale_s"]))
        for r in reader["read"](
            HERE.parent / "behaviour-labels" / "deployments.csv", reader["WEAR"]
        )
    }
    source = root / "S19A" / "dswp-2014-2016-retagged-maor-2025.csv"
    tags = defaultdict(list)
    for i, row in enumerate(reader["read"](source, reader["DATA"]), 2):
        c = reader["parse"](i, row)
        c.ipi = [D(row.get(f"IPI{j}") or 0) for j in range(1, len(c.marks) + 1)]
        tags[c.tag].append(c)
    for tag in reader["ORIGINS"]:
        rows = sorted(tags[tag], key=lambda c: (c.ts, c.id))
        # Distance to a different train. Do not mask nearby marks of the same train.
        events = sorted((t, c.id) for c in rows for t in c.marks)
        times = [t for t, _ in events]
        for c in rows:
            c.dist = []
            for t in c.marks:
                start = bisect_left(times, t - D(".01"))
                end = bisect_left(times, t + D(".011"))
                c.dist.append(
                    min(
                        (abs(t - u) * 1000 for u, j in events[start:end] if c.id != j),
                        default=D(99),
                    )
                )
        yield rows, periods[tag]


def indexes(results, name, *cols):
    with (results / (name + ".tsv")).open() as f:
        out = {}
        for r in csv.DictReader(f, delimiter="\t"):
            key = tuple(r[k] for k in cols)
            if key in out:
                raise ValueError((name, key))
            out[key] = r
    return out


def check(row, **values):
    for k, x in values.items():
        expected = row[k]
        if x is None:
            ok = expected == "NA"
        elif isinstance(x, str):
            ok = expected == x
        else:
            # Production timing tables round milliseconds to six places.
            tol = D("0.0000005") if k.endswith("_ms") else 0
            ok = expected != "NA" and abs(D(x) - D(expected)) <= tol
        if not ok:
            raise AssertionError((k, x, row))


def shared(a, b):
    return min(abs(t - u) for t, u in product(a.marks, b.marks)) <= D(".002") or (
        a.n == b.n
        and abs(b.ts - a.ts) <= 2
        and max(abs(i - j) for i, j in zip(a.dt, b.dt)) <= D(".01")
    )


def pulse(c, clean):
    p = [v for v, d in zip(c.ipi, c.dist) if 1 <= v <= 10 and (not clean or d > 10)]
    if len(p) >= 3:
        return median(p)


def brackets(tape, bounds, saved):
    counts = Counter(c.ts for c in tape)
    eligible = {
        c.id
        for c in tape
        if c.full
        and c.n <= 20
        and min(c.dt) >= D(".015")
        and c.wearer is not None
        and counts[c.ts] == 1
        and bounds[0] <= c.ts
        and c.stop <= bounds[1]
    }
    known = [c for c in tape if c.wearer]
    for a, b in pairwise(tape):
        if (
            not {a.id, b.id} <= eligible
            or a.scene != b.scene
            or min(a.stop, b.stop) < b.ts + D(".1")
            or shared(a, b)
        ):
            continue
        x = next((c for c in reversed(known) if c.ts < a.ts), None)
        y = next((c for c in known if c.ts > b.ts), None)
        for clean in (0, 1):
            row = saved.pop((str(a.id), str(clean)))
            check(
                row,
                tag=a.tag,
                B=b.id,
                x=x.id if x else None,
                y=y.id if y else None,
                marked={
                    (False, False): "none",
                    (True, False): "A",
                    (False, True): "B",
                    (True, True): "both",
                }[a.wearer, b.wearer],
                near=int(b.ts - a.ts < D(".15")),
            )
            horizon, da, db, guess = 0, None, None, None
            if not x or not y:
                status = "absent"
            elif any(z.scene != a.scene for z in tape[tape.index(x) : tape.index(y) + 1]):
                status = "scene"
            elif not {x.id, y.id} <= eligible or x.stop >= a.ts:
                status = "flank"
            elif a.ts - x.ts > 20 or y.ts - b.ts > 20:
                status = "outside"
            else:
                horizon = 10 if a.ts - x.ts <= 10 and y.ts - b.ts <= 10 else 20
                med = [pulse(c, clean) for c in [x, a, b, y]]
                if None in med:
                    status = "missing"
                else:
                    left, u, v, right = med
                    da, db = [1000 * max(abs(z - left), abs(z - right)) for z in (u, v)]
                    if abs(left - right) > D(".1"):
                        status = "disagree"
                    else:
                        status = "measured"
                        guess = {
                            (True, True): "ambiguous",
                            (True, False): "A",
                            (False, True): "B",
                            (False, False): "none",
                        }[da <= 100, db <= 100]
            check(row, horizon=horizon, status=status, A_us=da, B_us=db, predicted_100=guess)


def candidates(tape, bounds):
    hidden = [c for c in tape if c.wearer is not True]
    tied = Counter(c.ts for c in hidden)
    for a, b in pairwise(hidden):
        if not all(c.full and c.wearer is False and tied[c.ts] == 1 for c in (a, b)):
            continue
        if (
            a.voice == b.voice
            or a.scene != b.scene
            or a.ts < bounds[0] + 30
            or a.ts + 14 > bounds[1]
        ):
            continue
        if D(".15") <= b.ts - a.stop <= D(".50"):
            arm = "stagger"
        elif min(a.stop, b.stop) >= b.ts + D(".10") and b.ts - a.ts <= D(".50"):
            arm = "near" if b.ts - a.ts < D(".15") else "offset"
        else:
            continue
        if shared(a, b) or any(
            c.wearer and c.ts < a.ts and (c.stop >= a.ts or (not c.full and c.ts >= a.ts - 10))
            for c in tape
        ):
            continue
        following = [c for c in tape if a.ts <= c.ts <= a.ts + 10]
        c = next((v for v in following if v.wearer), None)
        if c and (
            c.stop > bounds[1]
            or not c.full
            or sum(v.ts == c.ts for v in following) != 1
            or any(v.ts <= c.ts and v.scene != a.scene for v in following)
        ):
            c = None
        yield arm, a, b, c


def brute_trim(trains, eps, fix):
    # Enumerate retained index subsets, including interior deletions.
    subs = [
        [p for n in range(3, len(xs) + 1) for p in combinations(xs, n) if not fix or p[0] == xs[0]]
        for xs in trains
    ]
    if not all(subs):
        return None, None
    possible = [
        (len(trains[i]) + len(trains[j]) - len(p) - len(q), LABELS[i] + LABELS[j])
        for i, j in permutations(range(3), 2)
        for p, q in product(subs[i], subs[j])
        if p[-1] - eps < q[0] + eps
    ]
    return min(possible, default=(None, None))


def two_stream(trains):
    # A spacing is feasible if edges between marks closer than it are two-colorable.
    xs = sorted(t for train in trains for t in train)
    edges = [(j, i, xs[j] - xs[i]) for i, j in combinations(range(len(xs)), 2)]

    def possible(limit):
        adj = defaultdict(list)
        for j, i, gap in edges:
            if gap < limit:
                adj[i].append(j)
                adj[j].append(i)
        colors = {}
        for i in range(len(xs)):
            if i in colors:
                continue
            colors[i] = 0
            stack = [i]
            while stack:
                u = stack.pop()
                for v in adj[u]:
                    if v not in colors:
                        colors[v] = 1 - colors[u]
                        stack.append(v)
                    if colors[v] == colors[u]:
                        return False
        return True

    return max(g for g in {e[2] for e in edges} if possible(g))


def swaps(trains):
    # Directly partition all non-first positions into subsets of the prescribed sizes.
    nonfirst = sorted((t, i) for i, ts in enumerate(trains) for t in ts[1:])
    n, m, _ = map(len, trains)
    scores = defaultdict(list)
    for ia in combinations(range(len(nonfirst)), n - 1):
        pool = set(range(len(nonfirst))).difference(ia)
        for ib in combinations(sorted(pool), m - 1):
            digits = [ia, ib, sorted(pool.difference(ib))]
            ys = [[ts[0]] + [nonfirst[j][0] for j in ix] for ts, ix in zip(trains, digits)]
            if any(y[0] >= y[1] for y in ys):
                continue
            sep = [
                LABELS[i] + LABELS[j] for i, j in combinations(range(3), 2) if ys[i][-1] < ys[j][0]
            ]
            if not sep:
                continue
            gap = min(v - u for y in ys for u, v in pairwise(y))
            if gap <= 0:
                continue
            delta = max(abs(x - v) for xs, y in zip(trains, ys) for x, v in zip(xs, y))
            cost = sum(nonfirst[j][1] != i for i, ix in enumerate(digits) for j in ix)
            for pair in sep:
                scores[pair].append((cost, delta, gap))
    for g, d in product([0, 15, 50], [2, 5, 10, 20, 50, 100, "any"]):
        best = {
            k: min(
                (n for n, dx, t in scores[k] if t >= g and (d == "any" or dx <= d)), default=None
            )
            for k in ("AB", "AC", "BC")
        }
        yield (
            g,
            d,
            dict(**best, fewest=min((n for n in best.values() if n is not None), default=None)),
        )


def verify_cases(trio, results):
    margins = indexes(results, "triple_margins", "A", "clean_ms", "error_ms")
    assigns = indexes(results, "triple_swaps", "A", "minimum_ms", "limit_ms")
    bounds = indexes(results, "triple_spacing", "A", "minimum_ms")
    before = indexes(results, "triple_prefix", "A", "C_click", "reaction_ms")
    cases = indexes(results, "triple_cases", "A")
    for arm, a, b, c in trio:
        i = str(a.id)
        check(
            cases.pop((i,)),
            tag=a.tag,
            arm=arm,
            B=b.id,
            C=c.id,
            gap_ms=(b.ts - a.ts) * 1000,
            post_B_ms=(c.ts - b.ts) * 1000,
            span_ms=(min(a.stop, b.stop, c.stop) - c.ts) * 1000,
        )
        raw = [[t * 1000 for t in s.marks] for s in (a, b, c)]
        width = two_stream(raw)
        for g in ("0", "15"):
            check(bounds.pop((i, g)), two_stream_ms=width)
        for g, d, best in swaps(raw):
            check(assigns.pop((i, str(g), str(d))), **best)
        for rad, eps in product([0, 2, 5, 10], ["0", "0.500000", "1", "2", "5", "10", "25"]):
            trains = [
                [t for t, d in zip(ts, s.dist) if not rad or d > rad]
                for ts, s in zip(raw, (a, b, c))
            ]
            free, pq = brute_trim(trains, D(eps), False)
            kept, rs = brute_trim(trains, D(eps), True)
            gap = min(ts[-1] - D(eps) for ts in trains) - max(ts[0] + D(eps) for ts in trains)
            check(
                margins.pop((i, str(rad), eps)),
                common_ms=max(gap, 0),
                trim=free,
                pair=pq,
                trim_preserve_start=kept,
                fixed_pair=rs,
            )
        for n, t in enumerate(raw[2], 1):
            for delay in (0, 50, 100, 250):
                # Incoming direct arrival at the tag may precede the ear by 20 m of travel.
                # C has already emitted up to 10 m of travel before its own tag hears C.
                lower = t - D(10000) / 1450 - 15 - delay
                upper = t + 15 - delay
                vals = {}
                for letter, seq in zip("AB", raw):
                    vals[letter + "_low"] = sum(u + D(20000) / 1450 < lower for u in seq)
                    vals[letter + "_high"] = sum(u - D(20000) / 1450 < upper for u in seq)
                check(
                    before.pop((i, str(n), str(delay))),
                    **vals,
                    both_guaranteed=int(vals["A_low"] + vals["B_low"] == a.n + b.n),
                    both_possible=int(vals["A_high"] + vals["B_high"] == a.n + b.n),
                )
    if any([margins, bounds, assigns, before, cases]):
        raise AssertionError("extra rows")


def run(root, results):
    saved = indexes(results, "bracket_pairs", "A", "clean")
    n = len(saved)
    found = []
    for tape, bounds in records(root):
        brackets(tape, bounds, saved)
        found.extend(candidates(tape, bounds))
    if saved:
        raise AssertionError("Extra pulse assignments")
    counted = Counter()
    trio = []
    for arm, a, b, c in found:
        if c is None:
            code = "unknown"
        elif c.ts <= b.ts:
            code = "early"
        elif min(a.stop, b.stop, c.stop) > c.ts:
            code = "triple"
            trio.append((arm, a, b, c))
        else:
            code = "remaining"
        counted[arm, code] += 1
    totals = indexes(results, "triple_flow", "subset", "arm")
    for arm in ("near", "stagger", "offset"):
        values = {k: counted[arm, k] for k in ("unknown", "early", "remaining", "triple")}
        check(totals["pool", arm], **values, n=sum(values.values()))
    verify_cases(trio, results)
    print(
        f"Verified {n} masked pulse rows, {len(found)} opportunities, {len(trio)} triples, "
        f"{len(trio) * 28} trim settings, {len(trio) * 21} reassignment settings "
        f"and {sum(len(c.marks) for _, _, _, c in trio) * 4} timing rows."
    )


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]) if len(sys.argv) > 2 else HERE / "results")
