"""Independent receiver support for specific marked trios, preserving all date links."""

from collections import Counter
from itertools import combinations
from statistics import median

from detections import OTHERS
from quality import links
from records import MS, PRIMARY, S
from windows import arm


def anchors(tape, other):
    matches = [
        (x, y)
        for x in tape.calls
        for y in other.calls
        if x.n >= 4
        and x.n == y.n
        and x.full
        and y.full
        and all(abs(i - j) <= MS // 2 for i, j in zip(x.gaps, y.gaps))
    ]
    left = Counter(x.line for x, y in matches)
    right = Counter(y.line for x, y in matches)
    unique = [(x, y.t - x.t) for x, y in matches if left[x.line] == right[y.line] == 1]
    if not unique:
        return [], 0
    best = max(unique, key=lambda z: (sum(abs(d - z[1]) <= S for v, d in unique), -z[0].line))
    cluster = [(x, d) for x, d in unique if abs(d - best[1]) <= S]
    return cluster, len(unique)


def match(tape, other, x, dt, rule):
    def candidates(tl, src, guess):
        for v in tl.segment(guess - S // 2, guess + S // 2):
            if not v.full or v.n != src.n:
                continue
            if rule == "centered":
                dist = delays(src, v)
                center = median(dist)
                errors = [abs(t - center) for t in dist]
                if max(errors) <= 15 * MS and 5 * sum(e * 5 <= 3 * MS for e in errors) >= 4 * v.n:
                    yield v
                continue
            delta = [abs((a - v.t) - (b - src.t)) for a, b in zip(v.clicks, src.clicks)]
            if (
                rule == "time"
                or max(delta) <= 2 * MS
                or (
                    rule == "relaxed"
                    and max(delta) <= 15 * MS
                    and 5 * sum(d <= 2 * MS for d in delta) >= 4 * v.n
                )
            ):
                yield v

    hits = list(candidates(other, x, x.t + dt))
    if len(hits) == 1:
        c = hits[0]
        if list(candidates(tape, c, c.t - dt)) == [x]:
            return c


def shared(tape, x):
    return sum(
        any(
            abs(t - u) <= 2 * MS
            for y in tape.segment(t - tape.longest - 2 * MS, t + 2 * MS)
            if y != x
            for u in y.clicks
        )
        for t in x.clicks
    )


def analyze(out, p, s01):
    for source, bank in (("S19A", p.tags), ("S01", s01)):
        for t in PRIMARY:
            if t not in bank:
                continue
            for alt in sorted(k for k in bank if k[:3] == t[:3] and k != t):
                tl, other = bank[t], bank[alt]
                cluster, n = anchors(tl, other)
                shifts = [d for x, d in cluster]
                ok = len(cluster) >= 5 and 5 * len(cluster) >= 4 * n
                out.put(
                    "anchors",
                    "source primary other n in_cluster offset_s span_ms supported",
                    source,
                    t,
                    alt,
                    n,
                    len(cluster),
                    median(shifts) / S if shifts else None,
                    (max(shifts) - min(shifts)) / MS if shifts else None,
                    ok,
                )
                if not ok:
                    continue
                for (role, k), ws in p.retained.items():
                    for w in ws:
                        if w.tag != t:
                            continue
                        ref = [w.a, w.b]
                        if p.answers[w].c:
                            ref.append(p.answers[w].c)
                        items = ref
                        if source == "S01":
                            if any(links(p.tags, s01, v) != "agrees" for v in ref):
                                continue
                            items = [tl.segment(v.t - 2 * MS, v.t + 2 * MS)[0] for v in ref]
                        kept = sorted(
                            (abs(z.t - w.a.t), z.t, d)
                            for z, d in cluster
                            if z.t < w.a.t - 2 * S or z.t > w.stop
                        )[:5]
                        if len(kept) < 3:
                            continue
                        base = median([d for _, _, d in kept])
                        for rule in ("strict", "relaxed", "time", "centered"):
                            fits = {}
                            for shift in (0, -5, -2, -1, 1, 2, 5):
                                fits[shift] = [
                                    match(tl, other, v, base + shift * S, rule) for v in items
                                ]

                            def found(z):
                                return all(z) and len({v.line for v in z}) == len(z)

                            y = fits[0]
                            out.put(
                                "corroboration",
                                "role control source tag alternate kind A_line mode has_C pair_OK trio_OK m5 m2 m1 p1 p2 p5",
                                role,
                                k,
                                source,
                                t,
                                alt,
                                w.kind,
                                w.a.line,
                                rule,
                                len(y) == 3,
                                found(y[:2]),
                                found(y) if len(y) == 3 else None,
                                *(
                                    found(fits[j]) if len(y) == 3 else None
                                    for j in (-5, -2, -1, 1, 2, 5)
                                ),
                            )
                            if found(y) and len(y) == 3:
                                if rule == "centered":
                                    audit_delay(out, role, k, source, w, items, y)
                                a, b, c = y
                                lags = [v.t - u.t for u, v in zip(items, y)]
                                out.put(
                                    "other_marks",
                                    "role control source A_line mode A2 B2 C2 same_recorder_scene separate_AB_numbers three_numbers both_nonwearer C2_focal double_marks_A double_marks_B double_marks_C class2 second_minus_first_lag_change_B_ms change_C_ms A_spread_ms B_spread_ms C_spread_ms",
                                    role,
                                    k,
                                    source,
                                    w.a.line,
                                    rule,
                                    a.line,
                                    b.line,
                                    c.line,
                                    len({v.scene for v in y}) == 1,
                                    a.who != b.who,
                                    len({v.who for v in y}) == 3,
                                    a.focal is False and b.focal is False,
                                    c.focal,
                                    *(shared(other, v) for v in y),
                                    arm(a, b) if b.t > a.t else arm(b, a),
                                    (lags[1] - lags[0]) / MS,
                                    (lags[2] - lags[0]) / MS,
                                    *(spread(x, z) for x, z in zip(items, y)),
                                )
    review_intervals(out, p)
    for w in p.retained["wearer", "stagger"]:
        if w.tag != "090a" or w.kind != "near":
            continue

        def inside(t, d):
            lo, hi = p.wear[t]
            return w.a.t + (d - 40) * S >= lo and w.stop + (d + 14) * S <= hi

        tl = p.tags[w.tag]
        c = p.answers[w].c
        out.put(
            "tag_triple",
            "A_line covered_tags prior30 prior_wearer30 C_A_to_cutoff C_known intervening",
            w.a.line,
            sum(inside(t, d) for t, d in {"090a": 0, **OTHERS[w.tag]}.items()),
            len(tl.before(w.a)),
            sum(bool(v.focal) for v in tl.before(w.a)),
            sum(bool(z.focal) for z in tl.segment(w.a.t, w.time)),
            bool(c),
            tl.pos[c.line] - tl.pos[w.b.line] - 1 if c else None,
        )


def spread(u, v):
    gap = [a - b for a, b in zip(u.clicks, v.clicks)]
    return (max(gap) - min(gap)) / MS


def delays(x, y):
    return [b - a for a, b in zip(x.clicks, y.clicks)]


def separated(rows):
    if all(v.ipi is not None for v in rows):
        return all(abs(x.ipi - y.ipi) >= 0.4 - 1e-12 for x, y in combinations(rows, 2))


def audit_delay(out, role, k, source, w, items, y):
    pairs = [delays(u, v) for u, v in zip(items, y)]
    lag = (items[1].t - items[0].t) / MS
    observed = (y[1].t - y[0].t) / MS
    corrected = lag + (median(pairs[1]) - median(pairs[0])) / MS
    out.put(
        "delay_check",
        "role control source A_line first_ms second_ms centered_ms diff_ms centered_diff_ms first_numbers second_numbers IPI_first IPI_second one_to_one tight_A tight_B tight_C",
        role,
        k,
        source,
        w.a.line,
        lag,
        observed,
        corrected,
        observed - lag,
        corrected - lag,
        *(len(set(v.who for v in z)) for z in [items, y]),
        separated(items),
        separated(y),
        len({v.who for v in y}) == 3 and len(set(v.scene for v in y)) == 1,
        *(sum(abs(d - median(ds)) * 5 <= 3 * MS for d in ds) for ds in pairs),
    )


def review_intervals(out, p):
    for tag, offsets in OTHERS.items():
        clocks = {tag: 0, **offsets}
        windows = {
            w
            for (role, k), ws in p.retained.items()
            if role == "wearer"
            for w in ws
            if w.tag == tag
        }
        joined = []
        used = known = 0
        for w in sorted(windows, key=lambda w: w.a.t):
            start = w.a.t // S - 40
            end = -(-w.stop // S) + 14
            if any(
                (start + d) * S < p.wear[t][0] or (end + d) * S > p.wear[t][1]
                for t, d in clocks.items()
            ):
                continue
            used += 1
            known += int(p.answers[w].c is not None)
            if joined and joined[-1][1] >= start:
                joined[-1][1] = max(joined[-1][1], end)
            else:
                joined.append([start, end])
        out.put(
            "interval_totals",
            "primary attempts fit with_known_C excerpts seconds_per_tag",
            tag,
            len(windows),
            used,
            known,
            len(joined),
            sum(end - start for start, end in joined),
        )
        for i, (start, end) in enumerate(joined, 1):
            for t, d in sorted(clocks.items()):
                out.put(
                    "intervals",
                    "block tag nominal_from_s nominal_to_s",
                    f"{tag[:3]}-{i:02}",
                    f"sw15_{t}",
                    start + d,
                    end + d,
                )
