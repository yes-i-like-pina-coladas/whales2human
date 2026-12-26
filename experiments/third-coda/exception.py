"""Audit the one relaxed transfer on development tape 90040.
William A. Watkins Collection, courtesy of the New Bedford Whaling Museum and WHOI.
"""

import csv
import gzip
from collections import Counter
from itertools import combinations, product
from statistics import median

import numpy as np

from corroborate import identities, locate, places
from microphones import hits, peaks
from records import S
from watkins import check


def soft(channel, t, offset):
    probable = []
    for q in t + offset:
        a, b = channel.searchsorted([q - 2, q + 2 + 1e-12])
        for origin in channel[a:b] - q + t:
            proposed = origin + offset
            j = channel.searchsorted(proposed)
            hi = channel[j.clip(max=len(channel) - 1)]
            lo = channel[(j - 1).clip(min=0)]
            selection = np.where(abs(hi - proposed) < abs(lo - proposed), hi, lo)
            error = abs(selection - proposed)
            valid = error <= 0.002
            n = int(valid.sum())
            if n < len(offset) - 1 or n != len(np.unique(selection[valid])):
                continue
            probable.append(
                (n, float(error[valid].max()), origin, np.where(valid, selection, np.nan))
            )
    if not probable:
        return 0, False, None
    probable.sort(key=lambda z: (-z[0], z[1], z[2]))
    n, _, _, found = probable[0]
    origins = [z for m, _, z, _ in probable if m == n]
    ambiguous = max(origins) - min(origins) > 0.010
    return n, bool(ambiguous), None if ambiguous else found


def direction(a, b):
    if a is None or b is None:
        return None
    d = (b - a) * 1000
    d = d[np.isfinite(d)]
    if not len(d):
        return None
    m = np.median(d)
    return len(d), m, np.median(abs(d - m)), np.max(abs(d - m))


def view(out, channels, key, pool):
    got = {}
    for name, (t, offset) in pool.items():
        exact = hits(channels, t, np.diff(offset))
        matches = [soft(p, t, offset) for p in channels]
        got[name] = [x[-1] for x in matches]
        out.put(
            "relaxed",
            "example position n exact_channels ch1 ch2 ch3 ch4 ambiguous distinct_channels",
            key,
            name,
            len(offset),
            sum(z is not None for z in exact),
            *(x[0] for x in matches),
            sum(x[1] for x in matches),
            sum(x[2] is not None for x in matches),
        )
    for a, b in combinations(got, 2):
        for i in [0, 2]:
            left = direction(got[a][i], got[a][i + 1])
            right = direction(got[b][i], got[b][i + 1])
            if not (left and right):
                continue
            delta = abs(left[1] - right[1])
            clean = delta > left[3] + right[3] and min(left[0], right[0]) >= 4
            share = any(np.any(abs(got[a][j][:, None] - got[b][j]) <= 0.002) for j in (i, i + 1))
            out.put(
                "directions",
                "example pair tracks n_a n_b MAD_a_ms MAD_b_ms distance_ms shared separate_03 separate_1",
                key,
                "12" if i == 0 else "34",
                a + b,
                left[0],
                right[0],
                left[2],
                right[2],
                delta,
                bool(share),
                bool(clean and delta > 0.3),
                bool(clean and delta > 1),
            )


def clock(d, e, t, return_slope=False):
    # e minus d (3-4 minus 1-2)
    anchors = [
        (d[i][0], e[i][0] - d[i][0]) for i in sorted(set(d) & set(e)) if abs(e[i][0] - t) > 2
    ]
    slopes = [(z - y) / (b - a) for (a, y), (b, z) in combinations(anchors, 2) if abs(b - a) > 10]
    if len(anchors) < 6 or not slopes or abs(median(slopes)) > 0.002:
        return len(anchors), None
    slope = median(slopes)
    intercept = median(y - slope * x for x, y in anchors)
    if return_slope:
        return slope
    return len(anchors), (t * slope + intercept) / (1 + slope)


def analyze(out, panels, book):
    files = check()
    codes = identities(book)["90040"]
    channels = peaks()
    table = {}
    raw = {}
    pairs = set()
    for ch in ("12", "34"):
        name = f"90040_{ch}"
        table[ch] = {}
        with gzip.open(files[name], "rt") as f:
            raw[ch] = sorted(
                (float(r["t_s"]), int(r["source"]), float(r["delay_ms"])) for r in csv.DictReader(f)
            )
        d = table[ch]
        locate(panels[name][2], codes, d)
        for i, j in combinations(sorted(d, key=lambda m: d[m][0]), 2):
            t, x = d[i][:2]
            u, y = d[j][:2]
            if 0 < u - t < 0.15 and min(t + x[-1], u + y[-1]) - u >= 0.1:
                pairs.add((i, j))
    for i, j in sorted(pairs):
        info = {
            pos: (table["12"][k] if k in table["12"] else table["34"][k])[:2]
            for pos, k in zip("AB", (i, j))
        }
        view(out, channels, f"marked_{i + 1}_{j + 1}", info)
    times = np.array([v[0] for v in raw["12"]])
    original = {(t, i): k for k, (t, i, d) in enumerate(raw["34"])}
    count = 0
    for trio in panels["90040_34"][1]:
        a, b, c = trio
        sets = [places([h / S for h in x.gaps], times, 0.002) for x in trio]
        for first, second, third in product(*sets):
            t, u, q = [times[v[0]] for v in (first, second, third)]
            if not (
                0 < u - t < 0.15
                and abs(u - t - (b.t - a.t) / S) <= 0.05
                and min(a.duration / S + t - u, b.duration / S) >= 0.1
                and q < t
                and abs(q - t - (c.t - a.t) / S) <= 0.25
            ):
                continue
            count += 1
            clocks = []
            for pos, x, fit in zip("ABC", trio, (first, second, third)):
                n, expected = clock(table["12"], table["34"], x.t / S)
                observed = x.t / S - times[fit[0]]
                err = None if expected is None else abs(observed - expected) * 1000
                clocks.append(observed)
                out.put(
                    "clock_fit",
                    "match train anchors observed_diff_ms predicted_ms error_ms within_100ms",
                    count,
                    pos,
                    n,
                    observed * 1000,
                    None if expected is None else expected * 1000,
                    err,
                    bool(err <= 100) if err is not None else None,
                )
            for ch, indices in [
                ("12", (first, second, third)),
                ("34", [[original[t / S, x.who] for t in x.clicks] for x in trio]),
            ]:
                labeled = []
                for pos, ix in zip("ABC", indices):
                    tt, src, lag = zip(*(raw[ch][i] for i in ix))
                    labeled.append((pos, lag, ix, src))
                    out.put(
                        "split_tracks",
                        "match channel train size dominant sources intervening lag_span_ms annotated",
                        count,
                        ch,
                        pos,
                        len(ix),
                        Counter(src).most_common(1)[0][1],
                        len(set(src)),
                        ix[-1] - ix[0] + 1 - len(ix),
                        max(lag) - min(lag),
                        any(abs(z[0] - tt[0]) <= 0.05 for z in table[ch].values()),
                    )
                for (p, lags, x, s), (q, h, y, r) in combinations(labeled, 2):
                    distance = abs(median(lags) - median(h))
                    out.put(
                        "split_pairs",
                        "match channel streams index_overlap source_overlap median_dist_ms disjoint",
                        count,
                        ch,
                        p + q,
                        len(set(x) & set(y)),
                        len(set(s) & set(r)),
                        distance,
                        max(h) < min(lags) or max(lags) < min(h),
                    )
            view(
                out,
                channels,
                f"automatic_{count}",
                {
                    role: (v.t / S, np.array([(t - v.t) / S for t in v.clicks]))
                    for v, role in zip(trio, "ABC")
                },
            )
            import echo

            echo.examine(
                out,
                panels,
                channels,
                trio,
                [round(s * S) for s, src, delay in raw["12"]],
                first,
                third,
                clock(table["12"], table["34"], a.t / S, True),
            )
    if not count:
        raise AssertionError("exception missing")
