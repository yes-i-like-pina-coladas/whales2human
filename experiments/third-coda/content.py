"""Descriptive contrasts, common support and competing readings of the next form."""

from collections import Counter
from itertools import chain

from quality import links
from records import DAYINDEX, MS, PRIMARY, same_shape
from reports import avg, diff, span
from windows import (
    nearest,
    past_form,
)


def known(y):
    return [int(x) for x in y if x is not None]


def summary(out, role, control, name, ws, answer, groups):
    arms = [[w for w in ws if w.kind == k] for k in ("near", control)]
    ys = [known(answer[w].five for w in a) for a in arms]
    delta = diff(*ys)
    blocks = sorted({groups[w.tag[:3]] for w in ws}, key=DAYINDEX.get)
    paired = []
    for group in blocks:
        d = diff(*[[answer[w].five for w in a if groups[w.tag[:3]] == group] for a in arms])
        if d is not None:
            paired.append(d)
    leave = (
        [avg(paired[:i] + paired[i + 1 :]) for i in range(len(paired))] if len(paired) > 1 else []
    )
    score = [v for x, y in zip(arms, ys) for v in (len(x), len(y), sum(y))]
    cols = (
        "role control sample near_n near_known near_5 alt_n alt_known alt_5 raw_diff "
        "paired_groups paired_diff omit_min omit_max"
    )
    out.put(
        "contrasts",
        cols,
        role,
        control,
        name,
        *score,
        delta,
        len(paired),
        avg(paired),
        *span(leave),
    )
    return arms, ys, paired


def flips(x, y):
    # Minimum individual binary recodings to get equality or strict reversal.
    if not x or not y:
        return None, None
    if sum(x) * len(y) < sum(y) * len(x):
        x, y = y, x
    gap = sum(x) * len(y) - sum(y) * len(x)
    costs = sorted([len(y)] * sum(x) + [len(x)] * (len(y) - sum(y)), reverse=True)
    total = 0
    tie = 0 if gap == 0 else None
    for i, c in enumerate(costs, 1):
        total += c
        if tie is None and total >= gap:
            tie = i
        if total > gap:
            return tie, i
    return tie, None


def previous(tags, w, seconds=10):
    return past_form(tags[w.tag], w.a, w.who, seconds)


def history(tags, w):
    p = previous(tags, w)
    return int(p.n == 5) if p else None


def activity(out, tags, answers, role, control, arms, ys, paired):
    bounds = []
    for a, y in zip(arms, ys):
        bounds.append((sum(y) / len(a), 1 - (len(y) - sum(y)) / len(a)))
    (lo1, hi1), (lo0, hi0) = bounds
    g = sum(z != 0 for z in paired)
    out.put(
        "precision",
        "role control lower upper changes_to_erase changes_to_reverse informative_signs min_p",
        role,
        control,
        lo1 - hi0,
        hi1 - lo0,
        *flips(*ys),
        g,
        min(1, 2 ** (1 - g)) if g else None,
    )
    for k, a in zip(("near", control), arms):
        counts = Counter(answers[w].status for w in a)
        units = [w for w in a if answers[w].c]
        cs = [answers[w].c for w in units]
        distinct = len({c.line for c in cs})
        cells = [
            sum(c.n <= 4 for c in cs),
            sum(c.n == 5 for c in cs),
            sum(c.n == 6 for c in cs),
            sum(c.n >= 7 for c in cs),
        ]
        pairs = [(w.a, w.b, c) for w, c in zip(units, cs)]
        out.put(
            "forms",
            (
                "role control arm windows scenes dates known known_scenes known_dates distinct_C "
                "unlisted boundary tied partial off click3_4 click5 click6 click7plus "
                "next_from_B next_from_cutoff count_A count_B count_either count_neither "
                "shape_A shape_B shape_either"
            ),
            role,
            control,
            k,
            len(a),
            len({w.a.scene for w in a}),
            len({w.tag for w in a}),
            len(units),
            len({w.a.scene for w in units}),
            len({w.tag for w in units}),
            distinct,
            *(counts[c] for c in ("unlisted", "boundary", "tied", "partial", "off")),
            *cells,
            sum(answers[w].next_after_b for w in units),
            sum(answers[w].next_at_cutoff for w in units),
            sum(x.n == z.n for x, y, z in pairs),
            sum(y.n == z.n for x, y, z in pairs),
            sum(z.n in (x.n, y.n) for x, y, z in pairs),
            sum(z.n not in (x.n, y.n) for x, y, z in pairs),
            sum(same_shape(x, z) for x, y, z in pairs),
            sum(same_shape(y, z) for x, y, z in pairs),
            sum(same_shape(x, z) or same_shape(y, z) for x, y, z in pairs),
        )
    for block in ["all"] + [t for t in PRIMARY if any(w.tag == t for w in chain(*arms))]:
        for k, a in zip(("near", control), arms):
            pool = [w for w in a if block == "all" or w.tag == block]
            before = [history(tags, w) for w in pool]
            after = [answers[w].five for w in pool]
            both = [(v, u) for v, u in zip(before, after) if v is not None and u is not None]
            out.put(
                "before_after",
                "role control tag arm n pre_known pre_5 post_known post_5 both stayed_other to_5 from_5 stayed_5 switch_fraction mean_post_minus_pre",
                role,
                control,
                block,
                k,
                len(pool),
                len(known(before)),
                sum(known(before)),
                len(known(after)),
                sum(known(after)),
                len(both),
                *(both.count(z) for z in ((0, 0), (0, 1), (1, 0), (1, 1))),
                avg(a != b for a, b in both),
                avg(b - a for a, b in both),
            )


def match_tier(tags, depth, x, y):
    if x.tag != y.tag:
        return 0
    if x.a.scene != y.a.scene or x.who != y.who:
        return 1
    if {x.a.who, x.b.who} != {y.a.who, y.b.who}:
        return 2
    if x.a.who != y.a.who:
        return 3
    if (x.a.n, x.b.n) != (y.a.n, y.b.n):
        return 4
    if any(
        5 * abs(a.duration - b.duration) > a.duration or not same_shape(a, b)
        for a, b in ((x.a, y.a), (x.b, y.b))
    ):
        return 5
    p, q = depth(x.a), depth(y.a)
    if p is None or q is None or abs(p[0] - q[0]) > 10 or abs(p[1] - q[1]) > 3:
        return 5
    if (
        history(tags, x) != history(tags, y)
        or abs(len(tags[x.tag].before(x.a, 5)) - len(tags[y.tag].before(y.a, 5))) > 1
    ):
        return 5
    return 6


def matches(out, tags, depth, answers, role, control, arms, solos=None):
    near, controls = arms
    classes = ["tag", "scene_C", "senders", "order", "counts", "context"]
    trials = [
        (k, nearest(near, controls, lambda x, y: match_tier(tags, depth, x, y) >= i))
        for i, k in enumerate(classes, 1)
    ]
    if solos is not None:
        for pos in ("a", "b"):
            trials.append(
                (
                    "isolated_" + pos,
                    nearest(
                        near,
                        solos,
                        lambda x, y: y.a.scene == x.a.scene
                        and y.a.who == getattr(x, pos).who
                        and y.a.n == getattr(x, pos).n,
                    ),
                )
            )
    for tier, (eligible, pairs) in trials:
        score = [(x, y) for x, y in pairs if answers[x].c and answers[y].c]
        xs = [answers[x].five for x, y in score]
        ys = [answers[y].five for x, y in score]
        out.put(
            "support",
            "role control tier near available_with_reuse matched both_known tags_both near_five comparison_five matched_diff",
            role,
            control,
            tier,
            len(near),
            eligible,
            len(pairs),
            len(score),
            len({x.tag for x, y in score}),
            sum(xs),
            sum(ys),
            diff(xs, ys),
        )
        for x, y in score:
            out.put(
                "matched",
                "role control tier tag near_line control_line near_C control_C near_five control_five",
                role,
                control,
                tier,
                x.tag,
                x.a.line,
                y.a.line,
                answers[x].c.line,
                answers[y].c.line,
                answers[x].five,
                answers[y].five,
            )


def alternate(tags, other, wear, w):
    if w.tag not in other:
        return None, "absent_tag"
    if any(links(tags, other, z) != "agrees" for z in (w.a, w.b)):
        return None, "unsupported_pair"
    tl = other[w.tag]
    a, b = [tl.segment(x.t - 2 * MS, x.t + 2 * MS)[0] for x in (w.a, w.b)]
    if a.scene != b.scene:
        return None, "pair_crossed"
    later = tl.segment(w.time + 1, w.stop)
    for c in later:
        if c.scene != a.scene:
            return None, "boundary"
        if c.who != w.who:
            continue
        if any(z.scene != w.a.scene for z in tags[w.tag].segment(w.time + 1, c.t)):
            return None, "boundary"
        if tl.tied(c) or not c.full or c.end > wear[w.tag][1]:
            return None, "ambiguous"
        return int(c.n == 5), "known"
    return None, "unlisted"


def alternate_tables(out, tags, other, wear, role, control, arms, ans):
    for k, ws in zip(("near", control), arms):
        readings = [alternate(tags, other, wear, w) for w in ws]
        reasons = Counter(s for y, s in readings)
        pairs = [(ans[w].five, y) for w, (y, s) in zip(ws, readings)]
        both = [(x, y) for x, y in pairs if x is not None and y is not None]
        out.put(
            "alternate",
            "role control arm windows s01_known s01_5 absent_tag unsupported_pair pair_crossed boundary ambiguous unlisted shared s19a_5_shared s01_5_shared gained lost changed",
            role,
            control,
            k,
            len(ws),
            reasons["known"],
            sum(known(y for x, y in pairs)),
            *(
                reasons[c]
                for c in (
                    "absent_tag",
                    "unsupported_pair",
                    "pair_crossed",
                    "boundary",
                    "ambiguous",
                    "unlisted",
                )
            ),
            len(both),
            sum(x for x, y in both),
            sum(y for x, y in both),
            sum(x is None and y is not None for x, y in pairs),
            sum(y is None and x is not None for x, y in pairs),
            sum(x != y for x, y in both),
        )
