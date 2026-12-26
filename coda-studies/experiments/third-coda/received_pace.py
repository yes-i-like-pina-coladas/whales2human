"""Independent recorder agreement and limits on apparent lengthening from path alone."""

from itertools import product
from statistics import median

from quality import links
from rebound import kind, parts
from records import MS, S, Timeline
from second_view import anchors, delays, match, shared

MAIN = (5, 5, 10, 20)


def changes(x, y):
    return [(v - u) / MS for u, v in zip(parts(x), parts(y))]


def check_bounds(e, d, L, H):
    # Enumerate signed endpoint errors and delays separately, in milliseconds.
    stamp = (-e, e)
    interval = (-d, d)
    local = (0, 1000 * L / 1450)
    hearing = (-1000 * H / 1450, 1000 * H / 1450)
    durations = [
        a - b + m - n + t for a, b, m, n, t in product(stamp, stamp, local, local, interval)
    ]
    gaps = [
        a - b + m - n + t for a, b, m, n, t in product(stamp, stamp, hearing, hearing, interval)
    ]
    response = [
        a - b + m - n + t for a, b, m, n, t in product(stamp, stamp, local, hearing, interval)
    ]
    extreme = (max(v - u for u, v in product(durations, durations)), max(gaps), max(response))
    analytic = (
        4 * e + 2 * d + 2000 * L / 1450,
        2 * e + d + 2000 * H / 1450,
        2 * e + d + 1000 * (L + H) / 1450,
    )
    if max(abs(x - y) for x, y in zip(extreme, analytic)) > 1.0e-10:
        raise ArithmeticError("Endpoint check failed")
    return analytic


def local_bounds(out, items, grid):
    p, x, a, b, y = items[:5]
    gain, early, _ = changes(x, y)
    fall = changes(x, p)[0]
    gap = (b.t - a.t) / MS
    common = (min(a.end, b.end) - b.t) / MS
    response = (y.t - b.t) / MS
    counts = [0] * 5
    for setting, (err, j, k) in grid.items():
        close = 0 < gap - j and gap + j < 150 and common - j >= 100
        sequence = close and response - k > 0 and gain > err
        passed = [gain > err, close, early > err, sequence, sequence and fall > err]
        for i, v in enumerate(passed):
            counts[i] += v
        out.put(
            "pace_grid",
            "tag x mark_ms interval_ms local_m ear_m main floor_gain_ms floor_fall_ms floor_opening_ms min_gap_ms max_gap_ms min_overlap_ms min_response_ms gain close opening gain_and_order trough_and_order",
            x.tag,
            x.line,
            *setting,
            setting == MAIN,
            gain - err,
            fall - err,
            early - err,
            gap - j,
            gap + j,
            common - j,
            response - k,
            *passed,
        )
    out.put(
        "pace_sensitivity",
        "tag x combinations gain close opening gain_and_order trough_and_order",
        x.tag,
        x.line,
        len(grid),
        *counts,
    )


def distinct(tags, names):
    items = [tags.get(k) for k in names]
    return all(items) and len({x.line for x in items}) == len(names)


def compare(out, source, tape, other, xline, src, found):
    header = [source, tape.calls[0].tag, other.calls[0].tag, xline]
    cols = "source primary second x "
    for symbol, r in src.items():
        res = found.get(symbol)
        lag = delays(r, res) if res else []
        out.put(
            "pace_links",
            cols
            + "member first_line second_line primary_role second_role shared_first shared_second max_gap_error_ms max_centered_ms",
            *header,
            symbol,
            r.line if r else None,
            res.line if res else None,
            r.who if r else None,
            res.who if res else None,
            shared(tape, r) if r else None,
            shared(other, res) if res else None,
            max(abs(a - b) for a, b in zip(r.gaps, res.gaps)) / MS if res else None,
            max(abs(t - median(lag)) for t in lag) / MS if res else None,
        )
    if not distinct(found, "xy"):
        return
    for heading, items in [("primary", src), ("other", found)]:
        x, y = items["x"], items["y"]
        ab = distinct(items, "AB")
        three = distinct(items, "ABy")
        out.put(
            "pace_agreement",
            cols
            + "view gap_ms change_ms opening_ms ending_ms prev_change_ms next_change_ms same_xy initiator_with_y_label three_roles",
            *header,
            heading,
            (items["B"].t - items["A"].t) / MS if ab else None,
            *changes(x, y),
            changes(items["p"], x)[0] if items.get("p") else None,
            changes(y, items["z"])[0] if items.get("z") else None,
            x.who == y.who,
            any(items[k].who == y.who for k in "AB") if three else None,
            len({items[k].who for k in "ABy"}) == 3 if three else None,
        )


def analyze(out, p, repeats, s01):
    cases = [r for r in repeats if r.classic]
    prev = {r.post.line: r for r in cases}
    future = {r.prev.line: r for r in cases}
    grid = {
        q: check_bounds(*q) for q in product([0, 1, 5, 10, 20], [0, 5], [0, 5, 10, 20], [0, 10, 20])
    }
    for t in cases:
        if kind(t) != "near":
            continue
        x, y = t.prev, t.post
        a, b = t.cues[0].a, t.cues[0].b
        test = [prev[x.line].prev, x, a, b, y]
        if y.line in future:
            test.append(future[y.line].post)
        local_bounds(out, test, grid)
        for source, tags in [("S19A", p.tags), ("S01", s01)]:
            if x.tag not in tags:
                continue
            tape = tags[x.tag]

            def locate(r):
                if source == "S19A":
                    return r
                if links(p.tags, tags, r) == "agrees":
                    return tape.segment(r.t - 2 * MS, r.t + 2 * MS)[0]

            src = {k: locate(r) for k, r in zip("pxAByz", test)}
            for u, other in sorted(tags.items()):
                if x.tag == u or x.tag[:3] != u[:3]:
                    continue
                lo, hi = test[0].t - 2 * S, max(z.end for z in test) + 2 * S
                remaining = [z for z in tape.calls if not lo <= z.t <= hi]
                cluster, n = anchors(Timeline(remaining), other) if remaining else ([], 0)
                kept = sorted((abs(z.t - a.t), z.t, d) for z, d in cluster)[:5]
                ok = len(cluster) >= 5 and 5 * len(cluster) >= 4 * n and len(kept) >= 3
                delta = median([d for _, _, d in kept]) if ok else None
                out.put(
                    "pace_anchors",
                    "source primary second x withheld anchors cluster offset_s",
                    source,
                    x.tag,
                    u,
                    x.line,
                    len(tape.calls) - len(remaining),
                    n,
                    len(cluster),
                    delta / S if ok else None,
                )
                if not ok:
                    continue
                for rule, shift in product(
                    ("strict", "relaxed", "centered"), (0, -5, -2, -1, 1, 2, 5)
                ):
                    found = {
                        k: match(tape, other, v, delta + shift * S, rule)
                        for k, v in src.items()
                        if v
                    }
                    out.put(
                        "pace_shifts",
                        "source primary second x rule shift n_requested n_matched xy pxABy pxAByz",
                        source,
                        x.tag,
                        u,
                        x.line,
                        rule,
                        shift,
                        len(test),
                        sum(bool(z) for z in found.values()),
                        distinct(found, "xy"),
                        distinct(found, "pxABy"),
                        distinct(found, "pxAByz") if len(test) == 6 else None,
                    )
                    if rule == "centered" and not shift:
                        compare(out, source, tape, other, x.line, src, found)
