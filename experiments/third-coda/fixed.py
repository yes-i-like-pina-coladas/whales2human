"""A common trial clock and pair construction blind to contemporaneous C. See fixed-plan.md."""

from collections import Counter
from itertools import pairwise

from records import PRIMARY, S, Timeline
from reports import avg
from rhythm import reader
from windows import (
    ARMS,
    Label,
    Window,
    arm,
    copy_or_share,
    first_windows,
    fits,
    pair_failure,
    past_form,
    recent,
)


def choose(tags, wear, roster=PRIMARY):
    available = []
    for tag in roster:
        full = tags[tag]
        visible = [c for c in full.calls if c.focal is not True]
        if not visible:
            continue
        blind = Timeline(visible)
        for a, b in pairwise(visible):
            if pair_failure(blind, a, b):
                continue
            kind = arm(a, b)
            if not kind or copy_or_share(a, b):
                continue
            win = Window(a, b, 1, kind, a.t, 10 * S)
            if not fits(win, wear):
                continue
            if any(
                c.focal and (c.end >= a.t or (not c.full and c.t >= a.t - 10 * S))
                for c in full.segment(a.t - max(10 * S, full.longest), a.t - 1)
            ):
                continue
            available.append(win)
    return available


def label(tape, wear, w):
    a, b = w.a, w.b
    rows = tape.segment(a.t, w.stop)
    c = next((x for x in rows if x.focal), None)
    if any(x.scene != a.scene and (c is None or x.t <= c.t) for x in rows):
        return Label("boundary")
    if c is None:
        return Label("unlisted")
    if tape.tied(c):
        return Label("tied")
    if not c.full:
        return Label("partial")
    if c.end > wear[w.tag][1]:
        return Label("off")
    last = max(a.end, b.end)
    phase = (
        "before_B"
        if c.t < b.t
        else "during"
        if c.t <= last
        else "guard"
        if c.t <= last + S
        else "later"
    )
    return Label(phase, c, next_after_b=tape.pos[c.line] == tape.pos[b.line] + 1)


def compute(panel, w, code):
    tape = panel.tags[w.tag]
    a, b = w.a, w.b
    hit = label(tape, panel.wear, w)
    c = hit.c
    prior = past_form(tape, a, 1)
    older = recent([x for x in tape.before(a, 20) if x.focal and x.t < a.t - 10 * S])
    sustained = bool(prior and older and older.full and older.end < a.t - 10 * S)
    z, t, x, y = map(code, (prior, c, a, b))
    changed = (z != t) if z and t else None
    gained = (z not in (x, y) and t in (x, y)) if z and t and x and y else None
    suspect = bool(copy_or_share(a, c) or copy_or_share(b, c)) if c else None
    return dict(
        status=hit.status,
        C=c.line if c else None,
        known=bool(c),
        five=hit.five,
        prior=bool(prior),
        sustained=sustained,
        prior_five=prior.n == 5 if prior else None,
        next_after_B=hit.next_after_b if c else None,
        typed=bool(t),
        change=changed,
        gained=gained,
        disputed=suspect,
    )


def analyze(out, p, path):
    code = reader(path)
    pool = choose(p.tags, p.wear)
    summary = {w: compute(p, w, code) for w in pool}
    for control in ("stagger", "offset", "joint"):
        arms = ARMS if control == "joint" else ("near", control)
        old = set()
        if control != "joint":
            old = {(w.a.line, w.b.line) for w in p.retained["wearer", control]}
        ws = first_windows(pool, None if control == "joint" else control)
        records = {}
        for w in ws:
            row = dict(summary[w])
            row["previously_retained"] = (w.a.line, w.b.line) in old if old else None
            out.put(
                "fixed_cases",
                "control arm tag A B " + " ".join(row),
                control,
                w.kind,
                w.tag,
                w.a.line,
                w.b.line,
                *row.values(),
            )
            records[w] = row
        for subset, subset_rows in (
            ("all", ws),
            ("no061", [w for w in ws if w.tag != "061b"]),
            ("active", [w for w in ws if records[w]["prior"]]),
            ("sustained", [w for w in ws if records[w]["sustained"]]),
        ):
            by = {}
            for arm_name in arms:
                cohort = [w for w in subset_rows if w.kind == arm_name]
                for period in ("all", "after_B", "after_guard"):
                    known = [
                        w
                        for w in cohort
                        if records[w]["known"]
                        and (
                            period == "all"
                            or (period == "after_B" and records[w]["status"] != "before_B")
                            or (period == "after_guard" and records[w]["status"] == "later")
                        )
                    ]
                    by[arm_name, period] = known
                    statuses = Counter(records[w]["status"] for w in cohort)
                    counts = [
                        sum(bool(records[w][key]) for w in known)
                        for key in ("five", "next_after_B", "typed", "change", "gained", "disputed")
                    ]
                    out.put(
                        "fixed_returns",
                        "control subset arm period opportunities prior pre_five before_B during guard later unlisted boundary tied partial off included groups paired_codes five next_after_B typed changed gained disputed",
                        control,
                        subset,
                        arm_name,
                        period,
                        len(cohort),
                        sum(records[w]["prior"] for w in cohort),
                        sum(bool(records[w]["prior_five"]) for w in cohort),
                        *(
                            statuses[key]
                            for key in "before_B during guard later unlisted boundary tied partial off".split()
                        ),
                        len(known),
                        len({w.group for w in known}),
                        sum(records[w]["change"] is not None for w in known),
                        *counts,
                    )
            for alt in arms[1:]:
                for period in ("all", "after_B", "after_guard"):
                    near, comp = by["near", period], by[alt, period]
                    shared = sorted({w.group for w in near} & {w.group for w in comp})

                    def prop(ws, g=None):
                        return avg(records[w]["five"] for w in ws if g is None or w.group == g)

                    out.put(
                        "fixed_contrasts",
                        "control subset alt period near five comparison alt_five diff groups paired",
                        control,
                        subset,
                        alt,
                        period,
                        len(near),
                        sum(records[w]["five"] for w in near),
                        len(comp),
                        sum(records[w]["five"] for w in comp),
                        prop(near) - prop(comp) if near and comp else None,
                        len(shared),
                        avg(prop(near, g) - prop(comp, g) for g in shared),
                    )


def early(out, p, path, other):
    from quality import audit
    from records import MS, same_shape

    code = reader(path)
    check = audit(p.tags, other)
    for w in first_windows(choose(p.tags, p.wear), "stagger"):
        t = p.tags[w.tag]
        ans = label(t, p.wear, w)
        a, b, c = w.a, w.b, ans.c
        if not c:
            continue
        feats, links = check(w, ans)
        prior = past_form(t, a, 1)
        end = max(a.end, b.end)
        both = code(a) and code(b) and code(c)
        dispute = bool(copy_or_share(a, c) or copy_or_share(b, c))
        out.put(
            "early",
            "tag arm A B C period first gap_ms from_B_ms from_end_ms A_before B_before C_during previous_type same_A same_B same_shape shared_or_copy timing_5 timing_25 clean_timing old_file table_ok robust ipi_ABC",
            w.tag,
            w.kind,
            a.line,
            b.line,
            c.line,
            ans.status,
            ans.next_after_b,
            (b.t - a.t) / MS,
            (c.t - b.t) / MS,
            (c.t - end) / MS,
            sum(x < c.t for x in a.clicks),
            sum(x < c.t for x in b.clicks),
            sum(x < end for x in c.clicks),
            code(prior) == code(c) if code(prior) and code(c) else None,
            code(a) == code(c) if both else None,
            code(b) == code(c) if both else None,
            same_shape(a, c) or same_shape(b, c),
            dispute,
            feats["timing_5"],
            feats["timing_25"],
            feats["timing_5"] and not dispute,
            feats["old_file"],
            feats["table_ok"],
            feats["robust"],
            feats["ipi_ABC"],
        )
