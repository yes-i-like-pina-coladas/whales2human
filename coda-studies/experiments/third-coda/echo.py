"""Local propagation or duplicate-track diagnostic on development tapes.
William A. Watkins Collection, courtesy of the New Bedford Whaling Museum and WHOI.
"""

import csv
import gzip
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from itertools import combinations
from statistics import median

from records import MS, S, ticks
from watkins import check

SHIFTS = (-10, -5, -2, 2, 5, 10)
TOL = 6 * MS // 10


def gaps(u, v, lo=MS, hi=60 * MS):
    return [
        (y - x, x, y)
        for x in u
        for y in v[bisect_left(v, x - hi) : bisect_right(v, x + hi)]
        if abs(y - x) >= lo
    ]


def mode(data, tol=TOL):
    """Choose one prior center without looking at the current clicks."""
    if len(data) < 5:
        return None
    data = sorted(data)
    ds = [r[0] for r in data]

    def cluster(d):
        group = data[bisect_left(ds, d - tol) : bisect_right(ds, d + tol)]
        m = median([v for v, x, y in group])
        mad = median([abs(v - m) for v, x, y in group])
        return (-len(group), mad, abs(d), d), m, group

    _, dt, chosen = min((cluster(d) for d in set(ds)), key=lambda r: r[0])
    if len(chosen) >= 5:
        return dt, chosen


def hits(when, other, tol):
    return sum(bisect_left(other, t - tol) < bisect_right(other, t + tol) for t in when)


def compare(query, other, dt, tol, shifts=SHIFTS):
    return [hits([q + dt + s * MS for q in query], other, tol) for s in (0, *shifts)]


def veto(vals, n):
    return vals[0] >= 5 and 5 * vals[0] >= 4 * n and vals[0] > max(vals[1:])


def tabulate(out, panels):
    for name, (_, trios, tracks) in sorted(panels.items()):
        ts = defaultdict(list)
        for z in tracks:
            ts[z.who].extend(z.clicks)
        for rule, tol, protect in [
            ("primary", TOL, True),
            ("boundary", TOL, False),
            ("tight", MS // 5, True),
        ]:
            counts = Counter()
            for i, (a, b, c) in enumerate(trios, 1):
                active = any(z.who == c.who and z.t <= a.t <= z.end for z in tracks)
                at_start = any(a.t <= v <= b.t for v in ts[c.who])
                counts["active"] += active
                counts["by_B"] += at_start
                tripped = False
                for (p, x), (q, y) in combinations(zip("ABC", (a, b, c)), 2):

                    def past(z):
                        t = ts[z.who]
                        return t[bisect_left(t, a.t - 30 * S) : bisect_left(t, a.t)]

                    train = mode(gaps(past(x), past(y)))
                    if train is None:
                        continue
                    dt, used = train
                    assert (
                        len(used)
                        == len({t for lag, t, u in used})
                        == len({u for lag, t, u in used})
                    )
                    pred = [
                        v for v in x.clicks if v + dt - tol >= (a.t + 10 * MS if protect else a.t)
                    ]
                    vals = compare(pred, ts[y.who], dt, tol)
                    flag = veto(vals, len(pred))
                    counts["fits"] += 1
                    counts["veto"] += flag
                    tripped |= flag
                    out.put(
                        "delay_predictions",
                        "table trio streams method past_pairs lag_ms tested hits m10 m5 m2 p2 p5 p10 flag",
                        name,
                        i,
                        p + q,
                        rule,
                        len(used),
                        dt / MS,
                        len(pred),
                        *vals,
                        flag,
                    )
                counts["any_flag"] += tripped
                counts["remaining"] += not (active or at_start or tripped)
            cols = "active by_B fits veto any_flag remaining"
            out.put(
                "direction_audit",
                "table method trios " + cols,
                name,
                rule,
                len(trios),
                *(counts[k] for k in cols.split()),
            )


def whole(out, ts, lvl, source, target, dt):
    x, y = ts[source], ts[target]
    pos = [z[0] for z in gaps(x, y) if z[0] > 0]
    precise = max((sum(d <= e <= d + 2 * TOL for e in pos) for d in pos), default=0)
    original = max(
        (
            sum(abs(round(d / (MS // 10)) * (MS // 10) - e) <= TOL for e in pos if e > MS)
            for d in pos
            if d > MS
        ),
        default=0,
    )
    src = median(lvl[source])
    other = median(lvl[target])
    out.put(
        "whole_tracks",
        "from_track to_track n_source n_target shift_fit max_matches rounded_max source_minus_target_db reaches_60 eligible",
        source,
        target,
        len(x),
        len(y),
        hits([v + dt for v in x], y, TOL),
        precise,
        original,
        src - other,
        5 * original >= 3 * len(y),
        src >= other and 5 * original >= 3 * len(y),
    )


def examine(out, panels, channels, trio, table, first, third, slope):
    a, b, c = trio
    ts = defaultdict(list)
    lvl = defaultdict(list)
    with gzip.open(check()["90040_34"], "rt") as f:
        for r in csv.DictReader(f):
            v = int(r["source"])
            ts[v].append(ticks(r["t_s"]))
            lvl[v].append(float(r["level_db"]))
    for v in ts.values():
        v.sort()

    def prior(x):
        return [z for z in ts[x.who] if a.t - 30 * S <= z < a.t]

    dt, used = mode(gaps(prior(a), prior(c)))
    for x, y in [(a, c), (c, a)]:
        whole(out, ts, lvl, x.who, y.who, dt if x == a else -dt)
    tracks = panels["90040_34"][2]
    for name, x in zip("ABC", trio):
        pool = [z for z in tracks if z.who == x.who and a.t - 30 * S <= z.t < x.t and z.gaps]
        for kind, gaps1 in [("selected", x.gaps), ("earlier", [d for z in pool for d in z.gaps])]:
            if gaps1:
                out.put(
                    "spacing",
                    "track segment intervals min_ms median_ms max_ms possible_search",
                    name,
                    kind,
                    len(gaps1),
                    min(gaps1) / MS,
                    median(gaps1) / MS,
                    max(gaps1) / MS,
                    sum(300 * MS <= d <= 1500 * MS for d in gaps1),
                )
    other = [table[i] for i in third]
    delta = median([x - table[i] for x, i in zip(a.clicks, first)])
    # Keep only candidate prior matches to the eight prior marks.
    earliest = sorted([x for lag, x, y in used if y in c.clicks])
    out.put(
        "alias",
        "track_C_active_at_A current_A current_A_near_C previous_C previous_C_near_A previous_C_in_fit",
        any(z.who == c.who and z.t < a.t <= z.end for z in tracks),
        a.n,
        hits([t + dt for t in a.clicks], ts[c.who], TOL),
        c.n,
        hits([t - dt for t in c.clicks], ts[a.who], TOL),
        len(earliest),
    )
    shifts = (-10, -5, 5, 10)
    for name, rate in [("constant", 0), ("linear", slope)]:

        def transfer(t):
            return round(a.t - delta + (t - a.t) / (1 + rate))

        for source, times in [("earlier", earliest), ("later", c.clicks)]:
            times = [transfer(t) for t in times]
            vals = compare(times, other, 0, 2 * MS, shifts)
            out.put(
                "cross_clock", "clock test n hit m10 m5 p5 p10", name, source, len(times), *vals
            )
    train = sorted(x for d, x, y in used)
    for i, channel in enumerate(channels):
        # The slope correction affects only comparisons to channels 1 and 2.
        prev = [transfer(t) for t in train] if i < 2 else train
        now = [transfer(t) for t in a.clicks] if i < 2 else a.clicks
        ii = channel.searchsorted(prev[0] / S - 1)
        jj = channel.searchsorted(now[-1] / S + 1)
        observed = [round(float(t) * S) for t in channel[ii:jj]]
        raw = gaps(prev, observed, 0, 80 * MS)
        for j in (1, 2):
            fit = mode(raw, MS)
            if fit is None:
                out.put(
                    "echo_peaks",
                    "channel fit past_pairs lag_ms tested hits m10 m5 p5 p10",
                    i + 1,
                    j,
                    0,
                    None,
                    len(now),
                    *([None] * 5),
                )
                break
            lag, found = fit
            out.put(
                "echo_peaks",
                "channel fit past_pairs lag_ms tested hits m10 m5 p5 p10",
                i + 1,
                j,
                len(found),
                lag / MS,
                len(now),
                *compare(now, observed, lag, MS, shifts),
            )
            raw = [z for z in raw if abs(z[0] - lag) > 4 * MS]
