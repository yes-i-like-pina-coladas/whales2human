"""Identify the pre-pair history without selecting a repeat by the returning wearer."""

from dataclasses import dataclass, replace
from itertools import product

import fixed
from records import S
from reports import avg
from windows import first_windows, fits, past_form, read_answer

TRIGGERS = {421: 419, 752: 750, 962: 961, 1785: 1782, 2182: 2180}
USED = {"061", "085", "090"}


def history(tape, a, code):
    x = past_form(tape, a, 1)
    if not x or x.n != 5 or code(x) != "1+1+3" or tape.tied(x):
        return
    if any(v.focal for v in tape.segment(x.t + 1, a.t - 1)):
        return
    return x


@dataclass(frozen=True)
class Case:
    w: object
    p: object
    x: object
    y: object
    status: str
    repeat: bool

    @property
    def drop(self):
        return self.p.duration > self.x.duration

    @property
    def after(self):
        return bool(self.y and self.y.t > self.w.b.t)

    @property
    def longer(self):
        return self.repeat and self.y.duration > self.x.duration

    @property
    def large(self):
        return self.repeat and self.y.duration * 20 > 21 * self.x.duration

    @property
    def opening(self):
        return self.repeat and sum(self.y.gaps[:2]) > sum(self.x.gaps[:2])


def collect(p, code, clock, ws, priors):
    result = {}
    for w in ws:
        tl = p.tags[w.tag]
        x = history(tl, w.a, code)
        if not x or x.line not in priors:
            continue
        raw = read_answer(tl, p.wear, w) if clock == "wait" else fixed.label(tl, p.wear, w)
        y = raw.c
        repeat = bool(y and y.t > w.b.t and y.n == 5 and code(y) == "1+1+3")
        result[w] = Case(w, priors[x.line], x, y, raw.status, repeat)
    return result


def describe(out, meta, arm, rows):
    n = len(rows)
    obs = [r for r in rows if r.after]
    drop = sum(r.drop for r in rows)
    early = sum(r.y is not None and not r.after for r in rows)
    lost = n - len(obs) - early
    nw = len({r.y.line for r in obs})
    more = sum(r.longer for r in rows)
    out.put(
        "choice_history",
        "clock control require_drop order subset arm n groups prior_shorter first_by_B absent post_B distinct_post_B known_groups repeats longer over_5 opening_longer given_post_B lower upper",
        *meta,
        arm,
        n,
        len({r.w.group for r in rows}),
        drop,
        early,
        lost,
        len(obs),
        nw,
        len({r.w.group for r in obs}),
        sum(r.repeat for r in rows),
        more,
        sum(r.large for r in rows),
        sum(r.opening for r in rows),
        more / len(obs) if obs else None,
        more / n if n else None,
        (more + lost) / n if n else None,
    )


def paired(out, meta, rows, control):
    gains = []
    for group in sorted({r.w.group for r in rows}):
        means = [
            avg(float(r.longer) for r in rows if r.w.group == group and r.after and r.w.kind == k)
            for k in ("near", control)
        ]
        if None not in means:
            gains.append(means[0] - means[1])
    out.put(
        "choice_comparison",
        "clock control require_drop order subset paired_groups mean_longer",
        *meta,
        len(gains),
        avg(gains),
    )


def analyze(out, p, repeats, code):
    priors = {r.post.line: r.prev for r in repeats if r.classic}
    common = fixed.choose(p.tags, p.wear)
    long = [replace(w, span=15 * S) for w in common if fits(replace(w, span=15 * S), p.wear)]
    for clock, ws in [("wait", p.pools["wearer"]), ("from_A", common), ("extended", long)]:
        known = collect(p, code, clock, ws, priors)
        for w, r in sorted(known.items(), key=lambda z: z[0].order):
            out.put(
                "choice_index",
                "clock tag arm A B p x y status post_B drop repeat longer over_5 opening_longer",
                clock,
                w.tag,
                w.kind,
                w.a.line,
                w.b.line,
                r.p.line,
                r.x.line,
                r.y.line if r.y else None,
                r.status,
                r.after,
                r.drop,
                r.repeat,
                r.longer,
                r.large,
                r.opening,
            )
        for control, require in product(["stagger", "offset"], (False, True)):
            eligible = [
                w for w in known if w.kind in ("near", control) and (not require or known[w].drop)
            ]
            first = first_windows(eligible, control)
            reverse = [w for w in first_windows(ws, control) if w in eligible]
            for a, x in TRIGGERS.items():
                w = next((v for v in ws if v.a.line == a), None)
                if w and w in known:
                    assert known[w].x.line == x
                out.put(
                    "choice_flow",
                    "clock control require_drop A pool selected_history kept kept_reverse status",
                    clock,
                    control,
                    require,
                    a,
                    bool(w),
                    w in eligible,
                    w in first,
                    w in reverse,
                    known[w].status if w in known else None,
                )
            for order, chosen in [("unthinned", eligible), ("history", first), ("window", reverse)]:
                for subset in ["all", "other"]:
                    rows = [known[w] for w in chosen if subset == "all" or w.group not in USED]
                    meta = [clock, control, require, order, subset]
                    for kind in ("near", control):
                        describe(out, meta, kind, [r for r in rows if r.w.kind == kind])
                    paired(out, meta, rows, control)
