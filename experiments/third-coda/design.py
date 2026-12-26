"""Run the frozen design, its rejection counts, sensitivity panels and matching."""

from itertools import chain

from content import activity, alternate_tables, matches, previous, summary
from quality import audit, repeated_pair
from records import MS, PRIMARY
from windows import ARMS, ROLES, first_windows, isolated, opportunities, read_answer


class Panels:
    def __init__(self, tags, wear):
        self.tags, self.wear = tags, wear
        self.pools = {}
        self.flow = {}
        self.retained = {}
        for role in ROLES:
            self.pools[role], self.flow[role] = opportunities(tags, wear, role)
            for k in ARMS[1:]:
                self.retained[role, k] = first_windows(self.pools[role], k)
        self.answers = self.score(list(chain(*self.pools.values())))

    def score(self, ws):
        return {w: read_answer(self.tags[w.tag], self.wear, w) for w in ws}


def document(out, p, lines):
    for (role, k), ws in p.retained.items():
        for w in ws:
            answer = p.answers[w]
            f, agreement = lines[w]
            pr = previous(p.tags, w)
            a, b, c = w.a, w.b, answer.c
            out.put(
                "cases",
                "role control tag scene_bout kind A_line B_line C_line prior_line A_count B_count C_count prior_count wearer_C status first_after_pair first_after_cutoff n_other_starts_to_C",
                role,
                k,
                w.tag,
                a.scene[-1],
                w.kind,
                a.line,
                b.line,
                c.line if c else None,
                pr.line if pr else None,
                a.n,
                b.n,
                c.n if c else None,
                pr.n if pr else None,
                w.who == 1,
                answer.status,
                answer.next_after_b if c else None,
                answer.next_at_cutoff if c else None,
                (p.tags[w.tag].pos[c.line] - p.tags[w.tag].pos[b.line] - 1) if c else None,
            )
            fcols = "short_gap double unresolved extra same_label crowded table_ok old_file robust long ipi_AB ipi_ABC timing_5 timing_25 timing_50"
            out.put(
                "flags",
                "role control tag kind A_line A_link B_link C_link " + fcols,
                role,
                k,
                w.tag,
                w.kind,
                a.line,
                *agreement,
                *([None] if not c else []),
                *(f[v] for v in fcols.split()),
            )
    for role, flow in p.flow.items():
        for (arm, reason), n in sorted(flow.items()):
            out.put("decisions", "role arm first_decision n", role, arm, reason, n)
        for k in ARMS:
            ws = [w for w in p.pools[role] if w.kind == k]
            ids = [p.answers[w].c.line for w in ws if p.answers[w].c]
            cues = [i for w in ws for i in (w.a.line, w.b.line)]
            out.put(
                "reuse",
                "role kind windows cue_rows distinct_cues distinct_dates known distinct_replies",
                role,
                k,
                len(ws),
                len(cues),
                len(set(cues)),
                len({w.tag for w in ws}),
                len(ids),
                len(set(ids)),
            )
        pairings = [("near", k) for k in ARMS[1:]] + [ARMS]
        for pair in pairings:
            w0 = [w for w in p.pools[role] if w.kind in pair]
            w1 = first_windows(w0)
            for k in pair:
                out.put(
                    "thinning",
                    "role comparison kind eligible retained",
                    role,
                    "+".join(pair),
                    k,
                    sum(w.kind == k for w in w0),
                    sum(w.kind == k for w in w1),
                )


def subsets(p, role, k, ws, flags, depth):
    yield "unthinned", [w for w in p.pools[role] if w.kind in ("near", k)]
    yield "joint_pool", [w for w in first_windows(p.pools[role]) if w.kind in ("near", k)]
    yield "no_061", [w for w in ws if w.tag != "061b"]
    yield "nonwearer_C", [w for w in ws if w.who != 1]
    yield "active30", [w for w in ws if previous(p.tags, w, 30)]
    yield "immediate", [w for w in ws if p.answers[w].next_after_b]
    yield "first_post", [w for w in ws if p.answers[w].next_at_cutoff]
    yield "submerged", [w for w in ws if w.who == 1 and depth(w.a) and depth(w.a)[0] >= 1]
    yield "descending", [w for w in ws if w.who == 1 and depth(w.a) and depth(w.a)[1] >= 3]
    yield "one_per_scene", list({(w.kind, w.a.scene): w for w in reversed(ws)}.values())
    for name in ("extra", "same_label", "short_gap", "double", "unresolved", "crowded", "old_file"):
        yield "no_" + name, [w for w in ws if not flags[w][0][name]]
    for name in (
        "table_ok",
        "robust",
        "long",
        "ipi_AB",
        "ipi_ABC",
        "timing_5",
        "timing_25",
        "timing_50",
    ):
        yield name, [w for w in ws if flags[w][0][name]]
    for margin, horizon in [("fast", 10), (0, 10), (2, 10), (1, 5), (1, 20)]:
        other, _ = opportunities(p.tags, p.wear, role, margin, horizon)
        yield f"guard_{margin}_horizon_{horizon}", first_windows(other, k)


def substitutions(out, p, blocks):
    substitutes = PRIMARY.copy()
    for i, tag in enumerate(PRIMARY):
        other = sorted(
            t
            for t, x in p.tags.items()
            if t[:3] == tag[:3] and t != tag and all(z.focal is not None for z in x.calls)
        )
        if other:
            substitutes[i] = other[0]
        for t in other:
            for role in ROLES:
                ws, _ = opportunities(p.tags, p.wear, role, roster=[t])
                for k in ARMS:
                    pool = [w for w in ws if w.kind == k]
                    same_day = [v for v in p.pools[role] if v.tag == tag]
                    labels = p.score(pool)
                    out.put(
                        "other_tags",
                        "role tag substitute kind windows possible_repeat known five",
                        role,
                        t,
                        substitutes[i] == t,
                        k,
                        len(pool),
                        sum(any(repeated_pair(w, v) for v in same_day) for w in pool),
                        sum(bool(answer.c) for answer in labels.values()),
                        sum(answer.five == 1 for answer in labels.values()),
                    )
    for role, k in p.retained:
        raw, _ = opportunities(p.tags, p.wear, role, roster=substitutes)
        ws = first_windows(raw, k)
        summary(out, role, k, "substitute", ws, p.score(ws), blocks)


def analyze(out, p, other, depth, splits):
    test = audit(p.tags, other)
    flags = {w: test(w, answer) for w, answer in p.answers.items()}
    document(out, p, flags)
    tags = p.tags
    for (role, k), ws in p.retained.items():
        arms, ys, paired = summary(out, role, k, "primary", ws, p.answers, splits[None])
        activity(out, tags, p.answers, role, k, arms, ys, paired)
        solos = None
        answers = p.answers.copy()
        if (role, k) == ("wearer", "stagger"):
            solos = isolated(tags, p.wear, ws)
            answers.update(p.score(solos))
        matches(out, tags, depth, answers, role, k, arms, solos)
        alternate_tables(out, tags, other, p.wear, role, k, arms, p.answers)
        for name, sub in subsets(p, role, k, ws, flags, depth):
            summary(out, role, k, name, sub, p.score(sub), splits[None])
        for name in ["Name", "Unit"]:
            summary(out, role, k, name, ws, p.answers, splits[name])
    substitutions(out, p, splits[None])
    x = next(z for z in tags["061b"].calls if z.line == 175)
    ys = [z for z in other["061b"].segment(x.t - 2 * MS, x.end) if z.who == x.who]
    times = [t for y in ys for t in y.clicks]
    out.put(
        "segmentation",
        "s19a_line n_clicks s01_parts s01_clicks same_pulses_2ms",
        x.line,
        x.n,
        len(ys),
        len(times),
        len(x.clicks) == len(times) and all(abs(a - b) <= 2 * MS for a, b in zip(x.clicks, times)),
    )
