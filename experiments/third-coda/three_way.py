"""Three simultaneous coda spans, the cost of breaking them and a causal timing veto."""

from collections import Counter
from itertools import chain, combinations, pairwise, permutations, product

import fixed
from quality import audit
from records import GROUP, MS, PRIMARY, S
from rhythm import reader
from windows import ARMS, copy_or_share, first_windows, past_form

MARGINS = (0, 0.5, 1, 2, 5, 10, 25)
LETTERS = "ABC"


def clean(tl, train, radius):
    if not radius:
        return train.clicks
    d = radius * MS
    others = [
        t
        for x in tl.segment(train.t - tl.longest - d, train.end + d)
        if x.line != train.line
        for t in x.clicks
    ]
    return tuple(t for t in train.clicks if not any(abs(t - z) <= d for z in others))


def trim(series, eps, keep_first):
    """Minimum deletion permitting strict separation of two trains after timing error."""
    if min(map(len, series)) < 3:
        return None, None
    possible = []
    for i, j in permutations(range(3), 2):
        a, b = series[i], series[j]
        for k in range(2, len(a)):
            for h in range(1 if keep_first else len(b) - 2):
                if a[k] - b[h] < 2 * eps:
                    possible.append((len(a) - 1 - k + h, LETTERS[i] + LETTERS[j]))
    return min(possible) if possible else (None, None)


def classify(a, b, eps):
    delta = b[0] - a[0]
    shared = min(a[-1], b[-1]) - b[0]
    if delta <= 2 * eps or shared < 100 * MS + 2 * eps:
        return "uncertain"
    if delta + 2 * eps < 150 * MS:
        return "near"
    if delta - 2 * eps >= 150 * MS and delta + 2 * eps <= 500 * MS:
        return "offset"
    return "uncertain"


def robustness(out, start, trains, tl, kind):
    for radius in (0, 2, 5, 10):
        series = tuple(clean(tl, x, radius) for x in trains)
        a, b, c = series
        counts = list(map(len, series))
        ok = min(counts) >= 3
        remains = [sum(t > c[0] for t in seq) if c else None for seq in (a, b)]
        out.put(
            "triple_support",
            "A clean_ms nA nB nC usable onset_changes gap_ms after_B_ms A_later B_later",
            start,
            radius,
            *counts,
            ok,
            sum(not y or x.t != y[0] for x, y in zip(trains, series)),
            (b[0] - a[0]) / MS if a and b else None,
            (c[0] - b[0]) / MS if b and c else None,
            *remains,
        )
        for margin in MARGINS:
            eps = round(margin * MS)
            order = a[0] + 2 * eps < b[0] and b[0] + 2 * eps < c[0] if ok else None
            stable = classify(a, b, eps) == kind if ok else None
            common = (
                max(0, min(s[-1] for s in series) - max(s[0] for s in series) - 2 * eps) / MS
                if ok
                else None
            )
            out.put(
                "triple_margins",
                "A clean_ms error_ms usable common_ms order timing "
                "trim pair trim_preserve_start fixed_pair",
                start,
                radius,
                margin,
                ok,
                common,
                order,
                stable,
                *trim(series, eps, False),
                *trim(series, eps, True),
            )


def reassign(series, minimum, move, separate):
    """Keep all positions and first marks. State is counts and last emission per role."""
    events = sorted((t, g, i) for g, xs in enumerate(series) for i, t in enumerate(xs))
    limits = tuple(map(len, series))
    # Forbid any mark of the named earlier train at or beyond the later first mark.
    cut = series[separate[1]][0] if separate else None
    states = {((0, 0, 0), (None,) * 3): 0}
    for t, owner, click in events:
        new = {}
        for (used, last), cost in states.items():
            for dest in range(3) if click else [owner]:
                index = used[dest]
                if index == limits[dest] or (index == 0) != (click == 0):
                    continue
                if index and t - last[dest] < max(1, minimum):
                    continue
                if separate and dest == separate[0] and t >= cut:
                    continue
                if move is not None and abs(series[dest][index] - t) > move:
                    continue
                next_counts = used[:dest] + (index + 1,) + used[dest + 1 :]
                next_last = last[:dest] + (t,) + last[dest + 1 :]
                key = (next_counts, next_last)
                total = cost + int(dest != owner)
                if key not in new or new[key] > total:
                    new[key] = total
        states = new
        if not states:
            break
    return min(states.values(), default=None)


def changes(out, start, series, others):
    for minimum, move in product((0, 15, 50), (2, 5, 10, 20, 50, 100, None)):
        options = [
            reassign(series, minimum * MS, move * MS if move is not None else None, idx)
            for idx in combinations(range(3), 2)
        ]
        out.put(
            "triple_swaps",
            "A minimum_ms limit_ms original_valid AB AC BC fewest",
            start,
            minimum,
            "any" if move is None else move,
            all(y - x >= max(1, minimum * MS) for seq in series for x, y in pairwise(seq)),
            *options,
            min((c for c in options if c is not None), default=None),
        )
    marks = sorted(chain.from_iterable(series))
    span = min(b - a for a, b in zip(marks, marks[2:]))
    for minimum in [0, 15]:
        gaps = [x for x in others if x >= minimum * MS]
        out.put(
            "triple_spacing",
            "A n two_stream_ms minimum_ms reference shorter",
            start,
            len(marks),
            span / MS,
            minimum,
            len(gaps),
            sum(g < span for g in gaps),
        )


def incoming(marks, reply, latency):
    guaranteed = possible = 0
    for t in marks:
        available = (reply - t - latency * MS) * 1450
        guaranteed += available > 15 * MS * 1450 + 30 * S
        possible += available > -15 * MS * 1450 - 20 * S
    return guaranteed, possible


def hearing(out, a, b, c):
    margin = 15 + 40000 / 1450
    gap = (b.t - a.t) / MS
    share = (min(a.end, b.end) - b.t) / MS
    near = gap > margin and gap + margin < 150 and share - margin >= 100
    out.put(
        "triple_ear",
        "A min_gap_ms max_gap_ms min_share_ms close",
        a.line,
        gap - margin,
        gap + margin,
        max(0.0, share - margin),
        near,
    )
    for latency in [0, 50, 100, 250]:
        for j, t in enumerate(c.clicks, 1):
            x, y = incoming(a.clicks, t, latency), incoming(b.clicks, t, latency)
            out.put(
                "triple_prefix",
                "A C_click reaction_ms A_low A_high nA B_low B_high nB "
                "both_possible both_guaranteed",
                a.line,
                j,
                latency,
                *x,
                a.n,
                *y,
                b.n,
                x[1] == a.n and y[1] == b.n,
                x[0] == a.n and y[0] == b.n,
            )


def analyze(out, p, path, other):
    codes = reader(path)
    check = audit(p.tags, other)
    pool = fixed.choose(p.tags, p.wear)
    panels = {k: first_windows(pool, k) for k in ("stagger", "offset")}
    labels = {w: fixed.label(p.tags[w.tag], p.wear, w) for w in pool}

    def category(w):
        a, b, c = w.a, w.b, labels[w].c
        if not c:
            return "unknown"
        if c.t <= b.t:
            return "early"
        return "triple" if c.t < min(a.end, b.end) else "after"

    for subset, group in [("pool", pool), *panels.items()]:
        for arm in ARMS:
            if subset in ("stagger", "offset") and arm not in ("near", subset):
                continue
            ws = [w for w in group if w.kind == arm]
            counts = Counter(map(category, ws))
            out.put(
                "triple_flow",
                "subset arm n unknown early remaining triple triples_dates",
                subset,
                arm,
                len(ws),
                *(counts[k] for k in ("unknown", "early", "after", "triple")),
                len({w.tag for w in ws if category(w) == "triple"}),
            )
    refs = [
        min(r.gaps)
        for tag in PRIMARY
        if GROUP[tag] not in {"061", "085", "090"}
        for r in p.tags[tag].calls
        if r.full and p.wear[tag][0] <= r.t and r.end <= p.wear[tag][1]
    ]
    for w in pool:
        if category(w) != "triple":
            continue
        a, b, c = w.a, w.b, labels[w].c
        tape = p.tags[w.tag]
        prior = past_form(tape, a, 1)
        flags, links = check(w, labels[w])
        trio = a, b, c
        share = any(copy_or_share(x, y) for x, y in combinations(trio, 2))
        kind = codes(c)
        out.put(
            "triple_cases",
            "tag arm A B C prior stagger_panel offset_panel intervening nA nB nC "
            "gap_ms post_B_ms span_ms repeat matchA matchB own_overlap old short double unresolved "
            "extra robust conflict alt_A alt_B alt_C",
            w.tag,
            w.kind,
            a.line,
            b.line,
            c.line,
            prior.line if prior else None,
            w in panels["stagger"],
            w in panels["offset"],
            tape.pos[c.line] - tape.pos[b.line] - 1,
            a.n,
            b.n,
            c.n,
            (b.t - a.t) / MS,
            (c.t - b.t) / MS,
            (min(q.end for q in trio) - c.t) / MS,
            *(kind == codes(x) if kind and codes(x) else None for x in (prior, a, b)),
            *(
                flags[k]
                for k in (
                    "same_label",
                    "old_file",
                    "short_gap",
                    "double",
                    "unresolved",
                    "extra",
                    "robust",
                )
            ),
            share,
            *links,
        )
        robustness(out, a.line, trio, tape, w.kind)
        changes(out, a.line, tuple(t.clicks for t in trio), refs)
        hearing(out, a, b, c)
