"""Try to recover known codas with S429C before treating it as a new receiver."""

from bisect import bisect_left, bisect_right
from collections import defaultdict
from itertools import pairwise

from records import DEPLOY, MS, S, rows, ticks

OTHERS = {"061b": {"061a": 4986, "061c": -3832}, "090a": {"090b": -1449, "090c": -4789}}
GULF = {"sw02_254" + k for k in "abc"}


def read_times(path):
    names = {r["tag"].encode(): r["tag"][-4:] for r in rows(DEPLOY)}
    names.update({k.encode(): k[-4:] for k in GULF})
    by = defaultdict(list)
    with path.open("rb") as f:
        next(f)
        for line in f:
            _, t, tag, _ = line.split()
            key = names.get(tag.strip(b'"'))
            if key:
                by[key].append(ticks(t.decode()))
    return {k: sorted(set(v)) for k, v in by.items()}


def recover(x, times, tol=2 * MS, shift=0):
    """Match distinct, increasing detections. No clock search."""
    last = 0
    prefix = 0
    any_hit = False
    for j, time in enumerate(x.clicks):
        t = time + shift + (11230 * MS if x.tag == "091a" and time >= 6432 * S else 0)
        i = bisect_left(times, t - tol, lo=last)
        if i < len(times) and times[i] <= t + tol:
            any_hit = True
            if j == prefix:
                prefix += 1
                last = i + 1
    return any_hit, prefix


def summarize(out, det, subset, tag, role, xs, tol, shift):
    hits = [recover(x, det[x.tag], tol * MS, shift * S) for x in xs]
    out.put(
        "recovery",
        "subset tag role ms shift_s rows any first3 n_ge4 first4 full",
        subset,
        tag,
        role,
        tol,
        shift,
        len(xs),
        sum(a for a, n in hits),
        sum(n >= 3 for a, n in hits),
        sum(x.n >= 4 for x in xs),
        sum(n >= 4 for a, n in hits),
        sum(n == x.n for x, (_, n) in zip(xs, hits)),
    )


def analyze(out, path, tags, wear, panels, answers):
    by = read_times(path)
    oracle(out, by, tags, wear)
    for tag in sorted(by):
        times = by[tag]
        gaps = [b - a for a, b in pairwise(times)]
        series = sum(
            20 * MS <= x <= 400 * MS and 20 * MS <= y <= 400 * MS for x, y in pairwise(gaps)
        )
        out.put("detection_tags", "tag unique adjacent_short_gap_pairs", tag, len(times), series)
    for tag in ["pooled"] + sorted(set(tags) & set(by)):
        keys = (set(by) & set(tags)) if tag == "pooled" else [tag]
        for focal in (True, False):
            calls = [
                x
                for k in sorted(keys)
                for x in tags[k].calls
                if x.focal == focal and x.full and x.t >= wear[k][0] and x.end <= wear[k][1]
            ]
            if calls:
                for tol, shift in [(2, 0), (2, -5), (2, -1), (2, 1), (2, 5), (10, 0), (50, 0)]:
                    summarize(
                        out, by, "in_range", tag, "wearer" if focal else "other", calls, tol, shift
                    )
    for (role, control), ws in panels.items():
        for kind in ("near", control):
            sel = [w for w in ws if w.kind == kind]
            for label, xs in [
                ("A", [w.a for w in sel]),
                ("B", [w.b for w in sel]),
                ("C", [answers[w].c for w in sel if answers[w].c]),
            ]:
                summarize(out, by, f"{role}_{control}_{kind}", "primary", label, xs, 2, 0)
        for w in ws:
            if w.tag not in OTHERS:
                continue
            overlap = 0
            active = 0
            for key, d in OTHERS[w.tag].items():
                t = w.a.t + d * S
                valid = wear[key][0] <= t - 30 * S and w.stop + (d + 4) * S <= wear[key][1]
                overlap += valid
                times = by[key]
                active += bisect_right(times, t + 150 * S) > bisect_left(times, t - 150 * S)
            out.put(
                "concurrent",
                "role control kind tag a_line other_tags_in_bounds other_tags_with_detections answer",
                role,
                control,
                w.kind,
                w.tag,
                w.a.line,
                overlap,
                active,
                answers[w].status,
            )


def loose_clock(x, times, limit, tol, explain=False):
    # For each possible next detection intersect remaining clock intervals.
    states = [(0, -limit, limit)]
    for j, time in enumerate(x.clicks):
        t = time + (11230 * MS if x.tag == "091a" and time >= 6432 * S else 0)
        new = []
        for first, left, right in states:
            lo = bisect_left(times, t + left - tol, lo=first)
            hi = bisect_right(times, t + right + tol, lo=lo)
            for i in range(lo, hi):
                d = times[i] - t
                new.append((i + 1, max(left, d - tol), min(right, d + tol)))
        states = new
        if not states:
            return False
    return states if explain else True


def oracle(out, by, tags, wear):
    hits_by = defaultdict(list)
    for focal in (True, False):
        calls = [
            x
            for k in sorted(set(tags) & set(by))
            for x in tags[k].calls
            if x.focal == focal and x.full and x.t >= wear[k][0] and x.end <= wear[k][1]
        ]
        for delay in [30, 150]:
            for ms in [2, 10]:
                hits = 0
                present = 0
                for x in calls:
                    times = by[x.tag]

                    def window(t):
                        return t + (11230 * MS if x.tag == "091a" and t >= 6432 * S else 0)

                    if bisect_left(times, window(x.t) - delay * S - ms * MS) < bisect_right(
                        times, window(x.end) + delay * S + ms * MS
                    ):
                        present += 1
                        offsets = loose_clock(x, times, delay * S, ms * MS, True)
                        if offsets:
                            hits += 1
                            hits_by[x.tag, delay, ms].append(offsets)
                out.put(
                    "clock_oracle",
                    "role clock_s ms rows any_nearby complete",
                    "wearer" if focal else "other",
                    delay,
                    ms,
                    len(calls),
                    present,
                    hits,
                )
    for (tag, delay, ms), families in sorted(hits_by.items()):
        out.put(
            "fitted_clocks",
            "tag clock_s ms individually common_max",
            tag,
            delay,
            ms,
            len(families),
            common_max(families),
        )


def common_max(families):
    events = []
    for intervals in families:
        end = None
        for start, stop in sorted((a, b) for i, a, b in intervals):
            if end is None or start > end:
                if end is not None:
                    events.append((end, -1))
                events.append((start, 1))
                end = stop
            else:
                end = max(end, stop)
        if end is not None:
            events.append((end, -1))
    live = best = 0
    for _, v in sorted(events, key=lambda e: (e[0], -e[1])):
        live += v
        best = max(live, best)
    return best
