"""Resolve the last two inserted-click intervals under the original tie convention."""

from fractions import Fraction as F
from pathlib import Path
import sys
from scipy.optimize import brentq
from audit import scalar, STEP, rebuild, T, Entry
from field import Audio
from geometry import assemble
from continuous import decision
from hidden import clock, largest, supported


def exact(a, b):
    def one(x, y):
        terms = [
            F(2 * min(t - left, r - t), r - left)
            for left, r in zip(x, x[1:])
            for t in y
            if left < t < r
        ]
        if terms:
            return sum(terms) / len(terms)

    parts = [v for v in [one(a, b), one(b, a)] if v is not None]
    return sum(parts) / len(parts)


def verify(p, minimum, entries, by):
    boxes = []
    summary = decision(p, by, entries, minimum, boxes)
    print("line, minimum, initial outcome, boxes", p.line, minimum, summary, len(boxes))
    w, o = entries[p.w.line], entries[p.o.line]
    a = min(box[2] for box in boxes)
    b = max(box[3] for box in boxes)
    peers = [
        c
        for c in entries.values()
        if c.role
        and c.tag == w.tag
        and c.line != w.line
        and c.a < o.b + 3 * T
        and c.b > o.a - 3 * T
    ]
    assert len({(side, k) for side, k, _, _, _ in boxes}) == 1
    side, k = boxes[0][:2]
    donor = [w, o][side]

    def trial(t):
        ticks = (*donor.clock[:k], w.a + t, *donor.clock[k:])
        assert (
            min(ticks[k] - ticks[k - 1], ticks[k + 1] - ticks[k]) >= minimum * T // 1000
        )
        alt = Entry(
            donor.line, donor.tag, donor.role, ticks, donor.count + 1, donor.phase
        )
        x, y = (w, alt) if side else (alt, o)
        scores = scalar(x, y, [x, *peers])
        return x, y, scores

    if summary[0] == "uncertain":

        def objective(q):
            vals = trial(round(q * T))[2]
            return vals[STEP] - vals[0]

        t = round(brentq(objective, a, b, xtol=1e-14) * T)
    else:
        assert summary[0] == "interior"
        t = round((a + b) * T / 2)
    x, y, floats = trial(t)
    scores = {d: exact(x.clock, tuple(q + d for q in y.clock)) for d in floats}
    assert max(abs(float(value) - floats[d]) for d, value in scores.items()) < 1e-12
    tol = F(1, 10**10)
    larger = sum(value > scores[0] + tol for value in scores.values())
    tied = sum(abs(value - scores[0]) <= tol for value in scores.values())
    assert larger * 10 < len(scores)
    print(
        "  eligible, better, tied, strictly greater at infinite resolution",
        len(scores),
        larger,
        tied,
        sum(value > scores[0] for value in scores.values()),
    )
    mu = T // 10**6
    print("  changed by ±1 microsecond (better placements)", end=" ")
    for r in (-1, 1):
        m = trial(t + r * mu)[2]
        print(sum(v > m[0] + 1e-10 for v in m.values()), end=" " if r < 0 else "")
    print()
    if summary[0] == "uncertain":
        hits = []
        for r in range(int(a * 1e6) - 1, int(b * 1e6) + 3):
            values = trial(r * mu)[2]
            hits.append(
                sum(v > values[0] + 1e-10 for v in values.values()) * 10 < len(values)
            )
        print(
            "  passing microsecond clocks in enclosing interval",
            sum(hits),
            "of",
            len(hits),
        )
    return t / T


def main(root):
    data = Audio(root)
    entries = {c.line: c for group in rebuild(root).values() for c in group}
    pairs = {p.line: p for p in assemble(data.by, data.st)}
    for line, minimum in [(3123, 20), (3189, 80), (72, 20)]:
        t = verify(pairs[line], minimum, entries, data.by)
    w, o = pairs[72].w, pairs[72].o
    _, wave = data.read(w)
    level = abs(wave).sum(axis=1)
    k = clock(w, w.start + t)
    cutoff = 0.5 * min(level[largest(level, clock(w, v))] for v in w.t)
    print(
        "72 off-grid witness. max peak / threshold",
        round(level[k - 120 : k + 121].max() / cutoff, 6),
        "passes",
        supported(level, k, cutoff, [clock(w, u) for u in w.t + o.t], False)
        is not None,
    )
    upper_counts = []
    for minimum, line in ((20, 3123), (80, 3189)):
        status = {
            p.line: decision(p, data.by, entries, minimum)[0]
            for p in pairs.values()
            if p.down
        }
        assert [i for i, v in status.items() if v == "uncertain"] == [line]
        upper_counts.append(sum(v != "excluded" for v in status.values()))
    print(
        "achievable upper counts for 20 ms, 80 ms with numerical tie allowance",
        *upper_counts,
    )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
