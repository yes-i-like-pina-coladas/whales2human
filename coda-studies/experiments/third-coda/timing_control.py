"""Position and physical slot comparisons for the five selected wearer triples."""

from collections import defaultdict
from fractions import Fraction
from itertools import pairwise
from math import prod

from rebound import kind, parts
from records import MS
from windows import copy_or_share, pair_failure

EVENTS = ("previous_drop", "longer", "trough", "opening_longer", "as_large")
FILTERS = (
    "all",
    "previous",
    "room",
    "room_previous",
    "class",
    "overlap",
    "tight",
    "tight_room",
    "slot",
)


def room(tape, r):
    seq = tape.segment(r.prev.end + 1, r.post.t - 1)
    return any(not pair_failure(tape, a, b) and not copy_or_share(a, b) for a, b in pairwise(seq))


def event(t, prior, r):
    before = prior.initial > r.initial
    increased = r.post.duration > r.initial
    return (
        before,
        increased,
        before and increased,
        parts(r.post)[1] > parts(r.prev)[1],
        r.post.duration * t.initial >= t.post.duration * r.initial,
    )


def slots(onsets, target, off, donor, prior):
    return (
        onsets.t + prior.initial < target.prev.t
        and target.prev.t + donor.initial < target.cues[0].a.t
        and target.post.t + donor.post.duration <= off
    )


def options(tape, t, off, pool, prev):
    filters = {name: [] for name in FILTERS}
    for r in pool:
        if t.actor != r.actor or r.prev.line not in prev:
            continue
        p = prev[r.prev.line]
        drop = p.initial > r.initial
        opportunity = room(tape, r)
        matched = (
            drop
            and r.elapsed <= 2 * t.elapsed
            and t.elapsed <= 2 * r.elapsed
            and 10 * abs(r.initial - t.initial) <= t.initial
        )
        ok = dict(
            all=True,
            previous=drop,
            room=opportunity,
            room_previous=opportunity and drop,
            **{"class": bool(r.cues)},
            overlap=any(c.kind in ("near", "offset") for c in r.cues),
            tight=matched,
            tight_room=matched and opportunity,
            slot=slots(prev[t.prev.line].prev, t, off, r, p),
        )
        for key in FILTERS:
            if ok[key]:
                filters[key].append(event(t, p, r))
    return filters


def bounds(items):
    by = defaultdict(list)
    for k, n, d in items:
        by[k].append(Fraction(n, d))
    lo = prod(max(0, sum(v) - len(v) + 1) for v in by.values())
    hi = prod(min(v) for v in by.values())
    num = prod(n for _, n, d in items)
    den = prod(d for _, n, d in items)
    return num, den, num / den, float(lo), float(hi)


def stable(a, b, m):
    # Latest B start and earliest permissible ends minimize shared time.
    return (
        a.t + 2 * m < b.t
        and b.t - a.t + 2 * m < 150 * MS
        and min(a.end, b.end) - b.t - 2 * m >= 100 * MS
    )


def margins(out, t, p, tape):
    x, y = t.prev, t.post
    a, b = t.cues[0].a, t.cues[0].b
    inter = tape.segment(x.t + 1, y.t - 1)
    out.put(
        "trough_times",
        "tag p x A B y room_ms onset_gap_ms post_B_ms shared_ms others voices classified y_minus_x_ms p_minus_x_ms signed_opening_gain_ms",
        t.tag,
        p.line,
        x.line,
        a.line,
        b.line,
        y.line,
        (a.t - x.end) / MS,
        (b.t - a.t) / MS,
        (y.t - b.t) / MS,
        (min(a.end, b.end) - b.t) / MS,
        len(inter),
        len({z.who for z in inter}),
        len(t.cues),
        (y.duration - x.duration) / MS,
        (p.duration - x.duration) / MS,
        (parts(y)[1] - parts(x)[1]) / MS,
    )
    for index, name in enumerate(["total", "opening"]):
        fall = parts(p)[index] - parts(x)[index]
        rise = parts(y)[index] - parts(x)[index]
        for ms in (0.5, 1, 2, 5, 10):
            m = int(ms * MS)
            order = stable(a, b, m) and x.end + 2 * m < a.t and b.t + 2 * m < y.t
            out.put(
                "trough_stability",
                "tag x part signed_drop_limit_ms signed_gain_limit_ms margin_ms near_robust order_robust prior_drop gain both_and_order",
                t.tag,
                x.line,
                name,
                fall / (4 * MS),
                rise / (4 * MS),
                ms,
                stable(a, b, m),
                order,
                fall > 4 * m,
                rise > 4 * m,
                order and min(fall, rise) > 4 * m,
            )


def analyze(out, p, repeats):
    cases = [r for r in repeats if r.classic]
    prev = {r.post.line: r for r in cases}
    observed = [r for r in cases if kind(r) == "near"]
    if len(observed) != len({r.actor for r in observed}):
        raise ValueError("This reference calculation requires distinct scenes")
    stats = defaultdict(list)
    for t in observed:
        x = t.prev
        tape = p.tags[t.tag]
        margins(out, t, prev[x.line].prev, tape)
        for key, sample in options(tape, t, p.wear[t.tag][1], cases, prev).items():
            if not sample:
                raise ValueError((x.line, key))
            n = len(sample)
            freq = [sum(v) for v in zip(*sample)]
            out.put(
                "trough_positions",
                "tag x filter n " + " ".join(EVENTS),
                t.tag,
                x.line,
                key,
                n,
                *freq,
            )
            for e, hits in zip(EVENTS, freq):
                stats[key, e].append((t.tag, hits, n))
    for (key, measure), items in stats.items():
        for panel in ["all", "without061"]:
            group = [entry for entry in items if panel == "all" or entry[0] != "061b"]
            out.put(
                "trough_products",
                "panel filter measure scenes variable favorable assignments independent allowed_low allowed_high",
                panel,
                key,
                measure,
                len(group),
                sum(d > 1 for k, n, d in group),
                *bounds(group),
            )
