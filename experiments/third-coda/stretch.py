"""Retrospective test of lengthening in repeated forms. See stretch-plan.md."""

from collections import defaultdict
from dataclasses import dataclass
from itertools import pairwise
from math import log

import motion
from quality import links
from records import GROUP, MS, PRIMARY, S, Train
from reports import avg
from rhythm import reader
from spectrum import lone
from windows import arm, copy_or_share, pair_failure

# Preselected by inspection of tempo_returns. No reclassification of the main sample.
SEEDS = {750: 754, 961: 964, 1782: 1791, 2180: 2185}
SEEN = set(SEEDS) | set(SEEDS.values())


@dataclass(frozen=True)
class Cue:
    a: Train
    b: Train
    kind: str
    strong: bool


@dataclass(frozen=True)
class Repeat:
    prev: Train
    post: Train
    classic: bool
    n: int
    cues: tuple
    clear_before: bool
    clear_after: bool

    @property
    def initial(self):
        return self.prev.duration

    @property
    def change(self):
        return log(self.post.duration / self.initial)

    @property
    def elapsed(self):
        return self.post.t - self.prev.t

    @property
    def tag(self):
        return self.prev.tag

    @property
    def group(self):
        return GROUP[self.tag]

    @property
    def actor(self):
        return self.prev.scene, self.prev.who

    def choose(self, rule):
        if not self.cues:
            return None
        if rule == "any":
            return next((c for c in self.cues if c.kind == "near"), self.cues[0])
        if rule == "unique" and len({c.kind for c in self.cues}) > 1:
            return None
        return self.cues[0]

    def classification(self, rule):
        cue = self.choose(rule)
        if cue:
            return cue.kind
        if self.cues:
            return "mixed"
        return "zero" if not self.n else "one" if self.n == 1 else "unclassified"


def timing_stable(a, b):
    return len({arm(a, b, k * MS) for k in (-10, 0, 10)}) == 1


def transitions(tl, wear, who, code, check):
    on, off = wear
    active = [x for x in tl.calls if x.who == who and x.focal is not None]
    for x, y in pairwise(active):
        if (
            x.scene != y.scene
            or tl.tied(x)
            or tl.tied(y)
            or not x.full
            or not y.full
            or not (on <= x.t < x.end < y.t < y.end <= off)
            or y.t - x.t > 20 * S
            or x.n != y.n
            or not code(x)
            or code(x) != code(y)
        ):
            continue
        inter = tl.segment(x.t + 1, y.t - 1)
        if any(s.scene != x.scene for s in inter):
            continue
        others = [s for s in inter if s.who != who]
        eligible = [s for s in others if s.t > x.end]
        cues = []
        for a, b in pairwise(eligible):
            kind = arm(a, b)
            # All starts with C's number are absent between adjacent C calls.
            if not kind or pair_failure(tl, a, b) or copy_or_share(a, b):
                continue
            strong = timing_stable(a, b) and all(check(r) for r in (x, a, b, y))
            cues.append(Cue(a, b, kind, strong))
        yield Repeat(
            x,
            y,
            x.n == 5 and code(x) == "1+1+3",
            len(others),
            tuple(cues),
            lone(tl, x),
            lone(tl, y),
        )


def retain(r, rule, key):
    cue = r.choose(rule)
    if key == "all":
        return True
    if key == "minus_061":
        return r.tag != "061b"
    if key == "minus_examples":
        return {r.prev.line, r.post.line}.isdisjoint(SEEN)
    if key == "other_groups":
        return r.group not in {"061", "085", "090"}
    if key == "clear_C":
        return r.clear_before and r.clear_after
    if key == "strong":
        return cue is not None and cue.strong
    raise KeyError(key)


def summarize(out, roster, repeats):
    for typ, seq in [("113", [r for r in repeats if r.classic]), ("any", repeats)]:
        for rule in ("first", "any", "unique"):
            for key in ("all", "minus_061", "minus_examples", "other_groups", "clear_C", "strong"):
                pool = [r for r in seq if retain(r, rule, key)]
                kinds = ["near", "offset", "stagger"]
                if key == "all" and rule == "first":
                    kinds += ["zero", "one", "unclassified"]
                if key == "all" and rule == "unique":
                    kinds.append("mixed")
                for kind in kinds:
                    rs = [r for r in pool if r.classification(rule) == kind]
                    changes = [r.change for r in rs]
                    wins = sum(v > 0 for v in changes)
                    out.put(
                        "stretch_rates",
                        "roster form rule selection kind n dates groups local_roles longer fraction mean_log min_log max_log",
                        roster,
                        typ,
                        rule,
                        key,
                        kind,
                        len(rs),
                        len({r.tag for r in rs}),
                        len({r.group for r in rs}),
                        len({r.actor for r in rs}),
                        wins,
                        wins / len(rs) if rs else None,
                        avg(changes),
                        min(changes, default=None),
                        max(changes, default=None),
                    )


def tables(out, roster, repeats):
    begin = {r.prev.line: r for r in repeats}
    end = {r.post.line: r for r in repeats}
    for r in repeats:
        primary = r.choose("any")
        if not primary or primary.kind != "near":
            continue
        x, y = r.prev, r.post
        out.put(
            "stretch_near",
            "roster tag prev C A B classic first_class near offset stagger intervening clear_before clear_after strong elapsed_s ratio longer",
            roster,
            r.tag,
            x.line,
            y.line,
            primary.a.line,
            primary.b.line,
            r.classic,
            r.cues[0].kind,
            *(sum(c.kind == k for c in r.cues) for k in ("near", "offset", "stagger")),
            r.n,
            r.clear_before,
            r.clear_after,
            primary.strong,
            r.elapsed / S,
            y.duration / x.duration,
            y.duration > x.duration,
        )
        if roster == "wearer" and SEEDS.get(x.line) == y.line:
            prior = end.get(x.line)
            following = begin.get(y.line)

            def distance(v):
                return min(abs(log(v.duration / d.duration)) for d in (primary.a, primary.b))

            out.put(
                "stretch_cases",
                "tag prev C first_class prev_clear C_clear preceding_ratio first_two last_two overall following_ratio toward_duration",
                r.tag,
                x.line,
                y.line,
                r.cues[0].kind,
                r.clear_before,
                r.clear_after,
                prior.initial / x.duration if prior else None,
                sum(y.gaps[:2]) / sum(x.gaps[:2]),
                sum(y.gaps[2:]) / sum(x.gaps[2:]),
                y.duration / x.duration,
                following.post.duration / x.duration if following else None,
                distance(x) - distance(y),
            )


def cost(t, r):
    return abs(log(r.initial / t.initial)) + abs(log(r.elapsed / t.elapsed))


def close(t, r):
    return (
        abs(t.initial - r.initial) * 10 <= t.initial
        and r.elapsed <= 2 * t.elapsed
        and t.elapsed <= 2 * r.elapsed
        and abs(r.n - t.n) <= 1
    )


def match(targets, pool, code, kind, tight, allow_reuse):
    forbidden = {
        v.line for r in pool if r.classification("first") == "near" for v in (r.prev, r.post)
    }
    used = set()
    for t in targets:
        options = [
            r
            for r in pool
            if t.actor == r.actor
            and t.prev.n == r.prev.n
            and code(t.prev) == code(r.prev)
            and r.classification("any") != "near"
            and (kind == "any" or r.classification("first") == kind)
            and {r.prev.line, r.post.line}.isdisjoint(forbidden | {t.prev.line, t.post.line})
            and (allow_reuse or r not in used)
            and (not tight or close(t, r))
        ]
        if not options:
            continue
        best = min(options, key=lambda r: (cost(t, r), abs(t.prev.t - r.prev.t), r.prev.line))
        used.add(best)
        yield t, best


def comparisons(out, roster, repeats, code):
    for subset in ("first", "examples"):
        if subset == "examples" and roster != "wearer":
            continue
        chosen = [
            r
            for r in repeats
            if (
                r.classification("first") == "near"
                if subset == "first"
                else SEEDS.get(r.prev.line) == r.post.line
            )
        ]
        chosen.sort(key=lambda t: (PRIMARY.index(t.tag), t.prev.t, t.prev.line))
        for kind in ("stagger", "offset", "any"):
            for tight in [False, True]:
                pairs = list(match(chosen, repeats, code, kind, tight, subset == "examples"))
                for a, b in pairs:
                    out.put(
                        "stretch_matches",
                        "roster subset control tight tag prior return match_prior match_return delta_log cost",
                        roster,
                        subset,
                        kind,
                        tight,
                        a.tag,
                        a.prev.line,
                        a.post.line,
                        b.prev.line,
                        b.post.line,
                        a.change - b.change,
                        cost(a, b),
                    )
                for typ in ("113", "all"):
                    selected = [(a, b) for a, b in pairs if typ == "all" or a.classic]
                    grouped = defaultdict(list)
                    for a, b in selected:
                        grouped[a.group].append(a.change - b.change)
                    means = [avg(v) for v in grouped.values()]
                    omits = (
                        [avg(means[:j] + means[j + 1 :]) for j in range(len(means))]
                        if len(means) > 1
                        else []
                    )
                    out.put(
                        "stretch_support",
                        "roster subset control tight type eligible matched n_groups gain omit_low omit_high",
                        roster,
                        subset,
                        kind,
                        tight,
                        typ,
                        sum(typ == "all" or t.classic for t in chosen),
                        len(selected),
                        len(means),
                        avg(means),
                        min(omits, default=None),
                        max(omits, default=None),
                    )


def analyze(out, p, path, other):
    import before_choice
    import rebound
    import received_pace
    import timing_control

    code = reader(path)
    for roster in ["wearer", "prior"]:
        repeats = []

        def check(x):
            return (
                min(x.gaps) >= 15 * MS
                and x.scene[1] != "sw061b00"
                and links(p.tags, other, x) == "agrees"
                and not motion.conflict(x, p.tags[x.tag], p.tags)
            )

        for k in PRIMARY:
            tl = p.tags[k]
            people = (
                [1] if roster == "wearer" else sorted({x.who for x in tl.calls if x.focal is False})
            )
            for who in people:
                repeats.extend(transitions(tl, p.wear[k], who, code, check))
        summarize(out, roster, repeats)
        tables(out, roster, repeats)
        comparisons(out, roster, repeats, code)
        rebound.measures(out, roster, repeats)
        if roster == "wearer":
            before_choice.analyze(out, p, repeats, code)
            timing_control.analyze(out, p, repeats)
            received_pace.analyze(out, p, repeats, other)
    rebound.second(out, p, code, check, other)
