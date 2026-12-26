"""Prior active role only. Test necessity of a near cue for the label transition."""

from itertools import pairwise

from content import previous
from quality import audit, links
from records import MS, S, same_shape
from rhythm import reader
from windows import ARMS, arm


def pulse(pr, a, b, c):
    xs = (pr, a, b, c)
    n = sum(v.ipi is not None for v in xs)
    same = abs(pr.ipi - c.ipi) if pr.ipi is not None and c.ipi is not None else None
    if n != 4:
        return n, same, None, None, None
    d = min(abs(x.ipi - y.ipi) for x, y in [(a, b), (a, pr), (a, c), (b, pr), (b, c)])
    return (
        n,
        same,
        d,
        same <= 0.05 + 1e-12 and d >= 0.10 - 1e-12,
        same <= 0.2 + 1e-12 and d >= 0.25 - 1e-12,
    )


def precedents(out, tl, w, pr, c, code):
    a, b = w.a, w.b
    scene = [x for x in tl.calls if x.scene == a.scene]
    earlier = [x for x in scene if x.full and x.end < a.t]
    for label, seq in (
        ("after_prior", [x for x in earlier if x.t > pr.t]),
        ("last30", [x for x in earlier if x.t >= a.t - 30 * S]),
        ("earlier", earlier),
        ("rest_scene", [x for x in scene if x.full and x not in (pr, a, b, c)]),
        ("still_active", [x for x in scene if x.full and x.t < a.t <= x.end]),
    ):
        for same in (True, False):
            xs = [x for x in seq if (x.who == w.who) == same and code(x)]
            out.put(
                "precedents",
                "A_line window who known reply_code",
                a.line,
                label,
                "C" if same else "others",
                len(xs),
                sum(code(z) == code(c) for z in xs),
            )
    transitions = []
    for p, r in pairwise([x for x in scene if x.who == w.who]):
        if c in (p, r) or not (p.full and r.full and code(p) and code(r)):
            continue
        if tl.tied(p) or tl.tied(r) or p.end >= r.t or r.t - p.t > 30 * S:
            continue
        middle = tl.segment(p.t + 1, r.t - 1)
        if any(not code(x) for x in middle):
            continue
        any_near = any(
            x.scene == y.scene == a.scene
            and x.who != y.who
            and w.who not in (x.who, y.who)
            and x.full
            and y.full
            and max(x.end, y.end) < r.t
            and not tl.tied(x)
            and not tl.tied(y)
            and arm(x, y) == "near"
            for x, y in pairwise(middle)
        )
        repeats = any(code(x) == code(c) for x in middle)
        transitions.append((p, r, any_near, repeats))
    for label in ("other", "prior_code"):
        for control in ("all", "no_near", "no_near_or_code"):
            xs = [
                (p, r)
                for p, r, near, repeats in transitions
                if (code(p) != code(c) if label == "other" else code(p) == code(pr))
                and not (control != "all" and near)
                and not (control == "no_near_or_code" and repeats)
            ]
            examples = [z for z in xs if code(z[1]) == code(c)]
            pair = min(
                examples,
                key=lambda pair: (abs(pair[1].t - c.t), pair[1].line),
                default=(None, None),
            )
            out.put(
                "alternatives",
                "A_line starting_label screen transitions same_destination closest_before closest_after",
                a.line,
                label,
                control,
                len(xs),
                len(examples),
                *(z.line if z else None for z in pair),
            )


def analyze(out, p, path, other):
    code = reader(path)
    flags = audit(p.tags, other)

    def pr(w):
        return previous(p.tags, w)

    def c(w):
        return p.answers[w].c

    def typed(w):
        return all(code(x) for x in [pr(w), w.a, w.b, c(w)])

    def gained(w):
        return code(pr(w)) != code(c(w)) and code(c(w)) in [code(w.a), code(w.b)]

    def no_middle(w):
        return all(
            code(x) and code(x) != code(c(w)) for x in p.tags[w.tag].segment(pr(w).t + 1, w.a.t - 1)
        )

    seen = set()
    for control in ("stagger", "offset"):
        for w in p.retained["prior", control]:
            if w in seen or not p.answers[w].next_after_b or not typed(w):
                continue
            seen.add(w)
            a, b, u, v = w.a, w.b, pr(w), c(w)
            marks = [u, a, b, v]
            raw = flags(w, p.answers[w])[0]
            out.put(
                "immediate",
                "tag arm A_line C_line different_type type_match_A type_match_B gained shape_prev shape_A shape_B links_ok robust outside061 not_truncated gap_ms pre_s reply_s ipi_n C_distance min_separation narrow wide",
                w.tag,
                w.kind,
                a.line,
                v.line,
                code(u) != code(v),
                code(v) == code(a),
                code(v) == code(b),
                gained(w),
                *(same_shape(x, v) for x in (u, a, b)),
                all(links(p.tags, other, x) == "agrees" for x in marks),
                raw["robust"],
                w.tag != "061b",
                not raw["old_file"],
                (b.t - a.t) / MS,
                (a.t - u.t) / S,
                (v.t - max(a.end, b.end)) / S,
                *pulse(*marks),
            )
            precedents(out, p.tags[w.tag], w, u, v, code)
    for k in ARMS:
        all_rows = [w for w in p.pools["prior"] if w.kind == k and pr(w)]
        for agree in (False, True):
            ws = [w for w in all_rows if not agree or (code(w.a) and code(w.a) == code(w.b))]
            direct = [w for w in ws if p.answers[w].next_after_b]
            known = [w for w in direct if typed(w)]
            changed = [w for w in known if gained(w)]
            clean = [w for w in changed if no_middle(w)]
            status = [pulse(pr(w), w.a, w.b, c(w)) for w in clean]
            out.put(
                "all_immediate",
                "arm require_same_type initiations dates known_C direct all_typed gained no_intervening_match examples dates_clean no061 classified narrow wide",
                k,
                agree,
                len(ws),
                len({w.tag for w in ws}),
                sum(c(w) is not None for w in ws),
                len(direct),
                len(known),
                len(changed),
                len(clean),
                ",".join(str(w.a.line) for w in clean) or None,
                len({w.tag for w in clean}),
                sum(w.tag != "061b" for w in clean),
                sum(v[0] == 4 for v in status),
                *(sum(bool(v[i]) for v in status) for i in [3, 4]),
            )
