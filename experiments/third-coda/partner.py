"""Audit candidate reuse of the non-reference arrival.
William A. Watkins Collection, courtesy of the New Bedford Whaling Museum and WHOI.
"""

import csv
import gzip
from bisect import bisect_left
from collections import Counter
from statistics import median

import numpy as np

from echo import SHIFTS, TOL, gaps, mode
from microphones import peaks
from records import S
from watkins import check

US = S // 10**6


def closest(seq, value):
    k = bisect_left(seq, value)
    return min(seq[max(0, k - 1) : k + 1], key=lambda t: (abs(t - value), t))


def read(path):
    with gzip.open(path, "rt") as f:
        return sorted(
            (round(float(r["t_s"]) * 1e6), round(float(r["delay_ms"]) * 1000), int(r["source"]))
            for r in csv.DictReader(f)
        )


def event(trio, data):
    a, b, c = trio
    active = {v: sorted(t * US for t, d, w in data if w == v) for v in [a.who, c.who]}

    def past(x):
        return [v for v in active[x.who] if a.t - 30 * S <= v < a.t]

    dt, used = mode(gaps(past(a), past(c)))
    current = [(t, closest(active[c.who], t + dt)) for t in a.clicks]
    assert len(used) == 19 and all(abs(v - t - dt) <= TOL for t, v in current)
    return {"current": current, "prior": [(t, v) for d, t, v in used]}


def orientation(out, channels, trio, data, name):
    x = [(t, d) for t, d, s in data if abs(t * US - trio[0].t) > 30 * S]
    raw = [sum(abs(closest(z, t) - t) <= 500 for t, d in x) for z in channels]
    best = None
    for index, (ref, other) in enumerate((channels, channels[::-1])):
        sign = 1 if index == 0 else -1
        if raw[index] >= 2 * raw[1 - index]:
            best = sign
        for direction in (sign, -sign):
            for tol in (500, 1000):
                hits = [
                    sum(
                        abs(closest(other, u) - u) <= tol
                        for u in (t + direction * d + s * 1000 for t, d in x)
                    )
                    for s in (0, *SHIFTS)
                ]
                out.put(
                    "reference",
                    "table candidate sign tolerance_us n unshifted hit m10 m5 m2 p2 p5 p10",
                    name,
                    index + 1,
                    direction,
                    tol,
                    len(x),
                    raw[index],
                    *hits,
                )
    return best


def audit(out, channels, trio, data, best):
    dct = {(t, w): d for t, d, w in data}
    for subset, pairs in event(trio, data).items():
        for sign, (ref, other) in zip((1, -1), (channels, channels[::-1])):
            left, right = trio[0].who, trio[2].who
            rows = []
            for x, y in pairs:
                a, b = x // US, y // US
                p, q = a + sign * dct[a, left], b + sign * dct[b, right]
                i, j = closest(ref, a), closest(ref, b)
                u, v = closest(other, p), closest(other, q)
                rows.append(
                    (
                        abs(p - q),
                        max(abs(i - a), abs(j - b)) if i != j else float("inf"),
                        max(abs(p - u), abs(q - v)) if u == v else float("inf"),
                    )
                )
            delta = [d for d, r, m in rows]
            for tol in (500, 1000):
                out.put(
                    "same_peak",
                    "subset sign supported n median_us max_us le100 le250 le500 le1000 peak_tol_us ref_both same_partner both_and_same",
                    subset,
                    sign,
                    best == sign,
                    len(rows),
                    median(delta),
                    max(delta),
                    *(sum(d <= v for d in delta) for v in (100, 250, 500, 1000)),
                    tol,
                    sum(r <= tol for d, r, m in rows),
                    sum(m <= tol for d, r, m in rows),
                    sum(max(r, m) <= tol for d, r, m in rows),
                )


def overlaps(out, data, name, sign, best):
    mapped = sorted((t + sign * d, t, j) for t, d, j in data)
    n = len(mapped)
    pairs = []
    for i, (p, t, j) in enumerate(mapped):
        k = i + 1
        while k < n and mapped[k][0] - p <= 10500:
            q, v, h = mapped[k]
            if j != h and abs(t - v) >= 1000:
                dt = (q - p) if h > j else (p - q)
                pairs.append((i, k, (min(j, h), max(j, h)), abs(t - v), dt))
            k += 1
    for tol in (100, 500):
        for s in (0, *SHIFTS):
            close = [(i, k, ids, d) for i, k, ids, d, dt in pairs if abs(dt + s * 1000) <= tol]
            tracks = Counter(ids for i, k, ids, d in close)
            out.put(
                "partner_collisions",
                "table sign supported tolerance_us shift_ms detections unique_events within60 unique_tracks pairs track_pairs repeated_pairs",
                name,
                sign,
                None if best is None else best == sign,
                tol,
                s,
                n,
                len({z for i, k, r, d in close for z in (i, k)}),
                len({z for i, k, r, d in close if d <= 60000 for z in (i, k)}),
                len({v for r in tracks for v in r}),
                len(close),
                len(tracks),
                sum(n >= 5 for n in tracks.values()),
            )


def analyze(out, panels):
    ch = [np.rint(row * 1e6).astype(int).tolist() for row in peaks()]
    trio = panels["90040_34"][1][5]
    assert [x.who for x in trio] == [128, 145, 141]
    for name, p in sorted(check().items()):
        data = read(p)
        best = None
        if name.startswith("90040"):
            pair = ch[2:] if name.endswith("34") else ch[:2]
            best = orientation(out, pair, trio, data, name)
            if name.endswith("34"):
                audit(out, pair, trio, data, best)
        for sign in (-1, 1):
            overlaps(out, data, name, sign, best)
