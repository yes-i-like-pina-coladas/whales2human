"""Independent exact check using only the two pinned CSVs and Python >=3.10.

Run python3 verify.py PATH/TO/S19A.csv PATH/TO/bouts.csv or python3 verify.py INPUT_DIR
in the repository. No third-party dependencies. See verifier-plan.md for scope.
"""

import csv
from collections import defaultdict, namedtuple
from fractions import Fraction as Q
from hashlib import sha256
from itertools import accumulate, pairwise
from pathlib import Path
import sys

SEC = 10**16  # exactly represents every input decimal, checked on load
MS = SEC // 1000
WIDTH, STEP, E = 50 * MS, MS // 4, 2 * MS
TOL = Q(1, 10**10)
TAGS = "106a 114b 119a 061b 078a 085a 090a 091a 097a 100b 103a 115b 133a 134a".split()
Call = namedtuple("Call", "line wearer count t")


def rows(path, digest):
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Unrecognized version of {path.name}")
    with path.open(encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f)


def ticks(s):
    v = Q(s or "0") * SEC
    assert v.denominator == 1
    return int(v)


def load(marks, bouts):
    down = defaultdict(list)
    for r in rows(
        bouts, "faf61709c988ef26cd5a9019e7b5c36bb6b00c11999d3c6b68fd3c67c4316ae7"
    ):
        if r["phase"] == "descent":
            down[r["tag"][-4:]].append((ticks(r["start_s"]), ticks(r["end_s"])))
    calls = defaultdict(list)
    for line, r in enumerate(
        rows(marks, "17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856"),
        2,
    ):
        tag = r["Tag"][-4:]
        if tag in TAGS and r["Focal"].strip():
            n = int(Q(r["nClicks"]))
            pieces = [ticks(r["TsTo"])]
            for j in range(1, min(41, n)):
                v = ticks(r[f"ICI{j}"])
                if v <= 0:
                    break
                pieces.append(v)
            calls[tag].append(
                Call(line, Q(r["Focal"]) == 1, n, tuple(accumulate(pieces)))
            )
    return calls, down


def clear(o, wear, d=0, e=0):
    # For e>0 require this shift to pass whenever the unshifted version passes.
    for p in wear:
        start = p.t[0] - o.t[0]
        if p.t[-1] + MS + 2 * e < o.t[0] + d and abs(start - d) > 2 * SEC + 2 * e:
            continue
        if p.t[0] - MS - 2 * e > o.t[-1] + d and abs(start - d) > 2 * SEC + 2 * e:
            continue
        if any(abs(a - b - d) <= MS + 2 * e for a in p.t for b in o.t):
            return False
        # A match already within two seconds cannot newly invalidate a shift.
        if e and abs(start) <= 2 * SEC - 2 * e:
            continue
        if (
            abs(start - d) <= 2 * SEC + 2 * e
            and p.count == o.count
            and len(p.t) == len(o.t)
        ):
            if all(
                abs((b - a) - (y - x)) <= 10 * MS + 4 * e
                for (a, b), (x, y) in zip(pairwise(p.t), pairwise(o.t))
            ):
                return False
    return True


def roster(calls, down):
    wear = [c for c in calls if c.wearer]
    blocks = []
    end = None
    for c in sorted(calls, key=lambda c: c.t[0]):
        if not c.wearer and not clear(c, wear):
            continue
        if end is None or c.t[0] - end > 30 * SEC:
            blocks.append([])
        blocks[-1].append(c)
        end = max(c.t[-1], end or c.t[-1])
    for block in blocks:
        if max(c.t[-1] for c in block) - block[0].t[0] < 25 * SEC:
            continue
        if not 2 <= sum(c.wearer for c in block) <= len(block) - 2:
            continue
        for w in block:
            if w.wearer and any(a <= w.t[0] < b for a, b in down):
                for o in block:
                    if not o.wearer and abs(o.t[0] - w.t[0]) < 150 * MS:
                        yield w, o


def parts(w, o, d):
    # Coordinates are anchored on the train supplying the gap.
    result = {}
    for side, (nodes, queries, move) in enumerate([(w.t, o.t, d), (o.t, w.t, -d)]):
        terms = {
            (side, i): (x, y, 2 * (t + move) - x - y)
            for i, t in enumerate(queries)
            for x, y in pairwise(nodes)
            if x < t + move < y
        }
        result.update({k: (*v, len(terms)) for k, v in terms.items()})
    directions = len({k[0] for k in result})
    return {k: (x, y, n, m * directions) for k, (x, y, n, m) in result.items()}


def allowed(w, o, wear, d, e):
    return (
        min(w.t[-1], o.t[-1] + d) - max(w.t[0], o.t[0] + d) >= 100 * MS + 2 * e
        and all(abs(x - y - d) > 2 * MS + 2 * e for x in w.t for y in o.t)
        and clear(o, wear, d, e)
    )


def rank(w, o, wear):
    base = o.t[0] - w.t[0]
    assert 0 < abs(base) < 150 * MS
    for c in w, o:
        assert len(c.t) == c.count >= 3 and all(x < y for x, y in pairwise(c.t))
    scores = {}
    for j in range(-199, 200):
        d = j * STEP
        if base * (base + d) <= 0 or abs(base) // WIDTH != abs(base + d) // WIDTH:
            continue
        if allowed(w, o, wear, d, 0) and (terms := parts(w, o, d)):
            scores[d] = sum(
                Q(y - x - abs(n), m * (y - x)) for x, y, n, m in terms.values()
            )
    assert 0 in scores and 25 <= len(scores) <= 200
    return sum(v > scores[0] + TOL for v in scores.values()), len(scores)


def floor_change(old, new):
    total = Q(0)
    for k in old.keys() | new.keys():
        a, b = old.get(k), new.get(k)
        if a and b and a[:2] == b[:2]:
            x, y, n, p = a
            _, _, r, q = b
            # The error u in 2t-x-y is common. Minimize on the four breakpoints,
            # then take the worst possible denominator for the resulting sign.
            z = min(
                q * abs(n + u) - p * abs(r + u)
                for u in (-4 * E, 4 * E, -n, -r)
                if abs(u) <= 4 * E
            )
            total += Q(p - q, p * q) + Q(
                z, p * q * (y - x + (2 * E if z >= 0 else -2 * E))
            )
        else:
            if a:
                x, y, n, p = a
                total -= Q(1, p) - Q(max(0, abs(n) - 4 * E), p * (y - x + 2 * E))
            if b:
                x, y, r, q = b
                total += max(0, Q(1, q) - Q(abs(r) + 4 * E, q * (y - x - 2 * E)))
    return total


def exclude(w, o, wear):
    # Cross-order cannot reverse for a surviving original with >2 ms clearance
    # at both endpoints. A reversal would require >4 ms of relative movement.
    if min(y - x for c in (w, o) for x, y in pairwise(c.t)) <= 2 * E:
        return (0, 200)  # Make no exclusion if internal order might change.
    old = parts(w, o, 0)
    base = o.t[0] - w.t[0]
    bins = []
    for lo in range(-3 * WIDTH, 3 * WIDTH, WIDTH):
        hi = lo + WIDTH
        left, right = max(lo, base - 2 * E), min(hi, base + 2 * E)
        if left > right:
            continue
        # Any click pair with a guaranteed interior forbidden 4 ms interval
        # eliminates at least 16 grid points, independently of grid origin.
        cap = 200
        for a in w.t:
            for b in o.t:
                centre = (a - w.t[0]) - (b - o.t[0])
                if lo + 4 * E + 2 * MS < centre < hi - 4 * E - 2 * MS:
                    cap = 184
        count = 0
        for j in range(-199, 200):
            d = j * STEP
            if d and lo < left + d and right + d < hi and allowed(w, o, wear, d, E):
                trial = parts(w, o, d)
                if trial and floor_change(old, trial) > TOL:
                    count += 1
        bins.append((count, cap))
    return min(bins, key=lambda v: Q(*v))


def witness(c):
    # Post-result lower-bound certificates in ms, no input clocks included.
    k = c.line
    values = {
        143: 2,
        142: -2,
        246: 2,
        247: -2,
        3088: 2,
        3089: -2,
        3714: 2,
        3715: -2,
        2270: Q(-1, 4),
        2271: Q(1, 4),
    }
    signs = {1864: "++-++", 1865: "----+", 2276: "+--+-", 2277: "+++--"}
    delta = [values.get(k, 0) * MS] * len(c.t)
    if k in signs:
        delta = [E if t == "+" else -E for t in signs[k]]
    if k == 1856:
        delta = [0, -E, E, -E, 0]
    assert max(map(abs, delta)) <= E
    return c._replace(t=tuple(x + u for x, u in zip(c.t, delta, strict=True)))


def main(marks, bouts):
    calls, down = load(marks, bouts)
    actual, possible, achieved = [], [], []
    n = 0
    print(
        "tag wearer other | original better/choices | guaranteed better/cap | witness better/choices"
    )
    for tag in TAGS:
        pairs = list(roster(calls[tag], down[tag]))
        adjusted = {c.line: witness(c) for c in calls[tag]}
        if 1855 in adjusted:
            x, y = adjusted[1855].t, adjusted[1856].t
            gap = Q(2, 5) / (Q(1, y[3] - y[2]) - Q(1, y[2] - y[1]))
            delta = (gap - (x[3] - x[2])) / 2
            assert abs(delta) <= E
            adjusted[1855] = adjusted[1855]._replace(
                t=(*x[:2], x[2] - delta, x[3] + delta, x[4])
            )
        surviving = {(x.line, y.line) for x, y in roster(adjusted.values(), down[tag])}
        for w, o in pairs:
            assert (w.line, o.line) in surviving
            wear = [
                p
                for p in calls[tag]
                if p.wearer
                and p.t[-1] >= o.t[0] - 3 * SEC
                and p.t[0] <= o.t[-1] + 3 * SEC
            ]
            a, b = rank(w, o, wear)
            c, d = exclude(w, o, wear)
            j, k = rank(
                adjusted[w.line], adjusted[o.line], [adjusted[p.line] for p in wear]
            )
            print(tag, w.line, o.line, f"{a}/{b}", f"{c}/{d}", f"{j}/{k}")
            if 10 * a < b:
                actual.append(w.line)
            if 10 * c < d:
                possible.append(w.line)
            if 10 * j < k:
                achieved.append(w.line)
            n += 1
    for label, lines in [
        ("Recorded", actual),
        ("Upper bound", possible),
        ("Attained", achieved),
    ]:
        print(label, len(lines), "of", n, sorted(lines))
    assert (
        n == 42
        and set(actual) <= set(achieved) == set(possible)
        and len(achieved) == 12
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    args = list(map(Path, sys.argv[1:]))
    if len(args) == 1:
        args = [
            args[0] / "S19A/dswp-2014-2016-retagged-maor-2025.csv",
            Path(__file__).resolve().parents[1] / "behaviour-labels/bouts.csv",
        ]
    if len(args) != 2:
        raise SystemExit(__doc__)
    main(*args)
