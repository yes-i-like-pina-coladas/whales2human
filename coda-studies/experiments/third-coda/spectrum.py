"""Same third-role opportunities. Check spectral labels and timing within a type."""

from collections import Counter, namedtuple
from decimal import Decimal
from itertools import pairwise
from math import log

import fixed
from content import previous
from records import S, Timeline, rows
from rhythm import reader
from windows import arm, copy_or_share, first_windows, pair_failure


def unique(seq, key):
    found = {}
    for r in seq:
        k = r[key].strip()
        if k:
            found[k] = r if k not in found else None
    return found


def join(source, spectral):
    paths = {q.name: q for q in spectral}
    main = list(rows(source))
    numbers = Counter(r["codaNUM2018"].strip() for r in main)
    manual = unique(rows(paths["codamd.csv"]), "codanum")
    machine = unique(rows(paths["codasp.csv"]), "codanum")

    def good(r):
        return r and r["focal"].strip().lower() == "true"

    def valid(r, k):
        token = r[k].strip()
        return token if token in {"a", "i"} else None

    def labels(x):
        blank = (None, None, None)
        if not x or not x.focal or not x.full:
            return blank
        r = main[x.line - 2]
        k = r["codaNUM2018"].strip()
        m = manual.get(k)
        a = machine.get(k)
        if not k or numbers[k] != 1 or not good(m) or not m["Duration"] or not r["Duration"]:
            return blank
        span = Decimal(m["Duration"])
        if any(
            abs(span - t) > Decimal("0.001")
            for t in (Decimal(r["Duration"]), Decimal(x.duration) / S)
        ):
            return blank
        h = valid(m, "handv")
        g = valid(a, "autovbycoda") if good(a) else None
        together = g and (h == g) and (a["handv"].strip() == h)
        return h, g, h if together else None

    return labels


def lone(tape, x):
    return x and all(r == x or r.end < x.t for r in tape.segment(x.t - tape.longest, x.end))


def no_near(tape):
    tl = Timeline([x for x in tape.calls if x.focal is not True])
    return [
        x.t
        for x, y in pairwise(tl.calls)
        if not pair_failure(tl, x, y) and arm(x, y) == "near" and not copy_or_share(x, y)
    ]


def controls(tl, wear, past, post, code):
    starts = no_near(tl)
    hits = {k: [] for k in ("elapsed", "twenty", "tag")}
    for x, y in pairwise(t for t in tl.calls if t.focal):
        if past in (x, y) or post in (x, y) or x.scene != y.scene:
            continue
        if tl.tied(x) or tl.tied(y) or not (x.full and y.full and x.end < y.t):
            continue
        if x.n != past.n or y.n != post.n or code(x) != code(past) or code(y) != code(post):
            continue
        if any(x.t < t < y.t for t in starts):
            continue
        on, off = wear[x.tag]
        if x.t < on or y.end > off:
            continue
        similar = post.t - past.t <= 2 * (y.t - x.t) and y.t - x.t <= 2 * (post.t - past.t)
        if similar:
            hits["tag"].append((x, y))
        if x.scene == past.scene:
            if similar:
                hits["elapsed"].append((x, y))
            if y.t - x.t <= 20 * S:
                hits["twenty"].append((x, y))
    return hits


def tempo(out, clock, control, w, tape, wear, x, y, next_after, code):
    if not x or not y or x.n != y.n or not code(x) or code(x) != code(y):
        return

    def distance(v):
        return min(abs(log(v.duration / r.duration)) for r in (w.a, w.b))

    def changes(v, z):
        return (z.duration > v.duration) - (z.duration < v.duration)

    def ratio(v, z):
        return max(v.duration, z.duration), min(v.duration, z.duration)

    hi, lo = ratio(x, y)
    for name, pairs in controls(tape, wear, x, y, code).items():
        large = [(a, b) for a, b in pairs if ratio(a, b)[0] * lo >= hi * ratio(a, b)[1]]
        out.put(
            "tempo_returns",
            "clock control arm tag A prior C same_count next elapsed_s duration_ratio pre_distance post_distance comparison examples as_large same_direction_as_large",
            clock,
            control,
            w.kind,
            w.tag,
            w.a.line,
            x.line,
            y.line,
            x.n,
            next_after,
            (y.t - x.t) / S,
            y.duration / x.duration,
            distance(x),
            distance(y),
            name,
            len(pairs),
            len(large),
            sum(changes(a, b) == changes(x, y) for a, b in large),
        )


Observation = namedtuple(
    "Observation", "past post before after clear_before clear_after immediate same_113 tag"
)


def tabulate(out, clock, control, tag, arm_name, rows_in):
    keys = "clock control tag arm "
    prefix = [clock, control, tag, arm_name]
    for clear in (False, True):
        for i, source in enumerate(["human", "automatic", "agreement"]):
            before = [v.before[i] for v in rows_in if not clear or v.clear_before]
            after = [v.after[i] for v in rows_in if not clear or v.clear_after]
            seen = [v for v in rows_in if v.after[i] and (not clear or v.clear_after)]
            paired = [v for v in seen if v.before[i] and (not clear or v.clear_before)]
            fives = [v for v in paired if v.same_113]
            out.put(
                "spectra",
                keys
                + "clear method n post_calls labeled post_i immediate_labeled immediate_i earlier_labeled earlier_i pairs before_i after_i switches to_i to_a paired_113 switches_113",
                *prefix,
                clear,
                source,
                len(rows_in),
                sum(bool(v.post) for v in rows_in),
                sum(bool(y) for y in after),
                after.count("i"),
                sum(bool(v.immediate) for v in seen),
                sum(bool(v.immediate) and v.after[i] == "i" for v in seen),
                sum(bool(x) for x in before),
                before.count("i"),
                len(paired),
                sum(v.before[i] == "i" for v in paired),
                sum(v.after[i] == "i" for v in paired),
                sum(v.before[i] != v.after[i] for v in paired),
                sum(v.before[i] == "a" and v.after[i] == "i" for v in paired),
                sum(v.before[i] == "i" and v.after[i] == "a" for v in paired),
                len(fives),
                sum(v.before[i] != v.after[i] for v in fives),
            )
        for j, when in enumerate(["earlier", "answer"]):
            if j:
                which = [v for v in rows_in if v.post]
                obj = [v.after for v in which if not clear or v.clear_after]
            else:
                which = [v for v in rows_in if v.past]
                obj = [v.before for v in which if not clear or v.clear_before]
            both = [v for v in obj if v[0] and v[1]]
            out.put(
                "spectral_coverage",
                keys
                + "clear when n available clean_if_requested human automatic both hand_a_auto_i hand_i_auto_a agree",
                *prefix,
                clear,
                when,
                len(rows_in),
                len(which),
                len(obj),
                sum(bool(v[0]) for v in obj),
                sum(bool(v[1]) for v in obj),
                len(both),
                sum(v[:2] == ("a", "i") for v in both),
                sum(v[:2] == ("i", "a") for v in both),
                sum(bool(v[2]) for v in obj),
            )


def analyze(out, p, path, spectral):
    labels = join(path, spectral)
    code = reader(path)
    blind = fixed.choose(p.tags, p.wear)
    for clock in ("wait", "common"):
        for control in ("stagger", "offset"):
            ws = p.retained["wearer", control] if clock == "wait" else first_windows(blind, control)
            sides = {}
            for kind in ("near", control):
                data = []
                for w in ws:
                    if w.kind != kind:
                        continue
                    tape = p.tags[w.tag]
                    old = previous(p.tags, w)
                    z = p.answers[w] if clock == "wait" else fixed.label(tape, p.wear, w)
                    new = z.c if z.c and z.c.t > w.b.t else None
                    nxt = bool(new and z.next_after_b)
                    tempo(out, clock, control, w, tape, p.wear, old, new, nxt, code)
                    repeat = all(x and x.n == 5 and code(x) == "1+1+3" for x in (old, new))
                    data.append(
                        Observation(
                            old,
                            new,
                            labels(old),
                            labels(new),
                            lone(tape, old),
                            lone(tape, new),
                            nxt,
                            repeat,
                            w.tag,
                        )
                    )
                sides[kind] = data
                for tag in ("all", "061b"):
                    tabulate(
                        out,
                        clock,
                        control,
                        tag,
                        kind,
                        [r for r in data if tag == "all" or r.tag == tag],
                    )
            for i, source in enumerate(["human", "automatic", "agreement"]):
                for clear in (False, True):
                    for paired in (False, True):
                        by = [
                            {
                                r.tag
                                for r in data
                                if r.after[i]
                                and (not clear or r.clear_after)
                                and (not paired or (r.before[i] and (not clear or r.clear_before)))
                            }
                            for data in sides.values()
                        ]
                        out.put(
                            "spectral_support",
                            "clock control method clear need_prior dates_near dates_control shared_dates",
                            clock,
                            control,
                            source,
                            clear,
                            paired,
                            len(by[0]),
                            len(by[1]),
                            len(by[0] & by[1]),
                        )
