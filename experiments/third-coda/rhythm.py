"""Same windows, direct type, shape and tempo checks. Exploratory, see rhythm.md."""

from collections import Counter
from types import SimpleNamespace

from scipy.stats import wasserstein_distance

from content import match_tier, previous
from forecast import evaluate, features
from records import rows, same_shape
from reports import Tables, avg, diff, span
from windows import nearest


def distance(x, y):
    def positions(v):
        return [(t - v.t) / v.duration for t in v.clicks]

    return float(wasserstein_distance(positions(x), positions(y)))


def reader(path):
    names = {}
    for i, r in enumerate(rows(path), 2):
        token = r["guy_coda_type"].strip()
        if token.lower() not in ("", "na", "nan", "unid", "unknown", "?"):
            names[i] = token

    def code(x):
        return names.get(x.line) if x else None

    return code


def analyze(out, p, path, depth, groups):
    code = reader(path)

    def response(w):
        return p.answers[w].c

    def before(w, sec):
        return previous(p.tags, w, sec)

    def between(w):
        return p.tags[w.tag].segment(w.b.t + 1, response(w).t - 1)

    def last(w):
        xs = between(w)
        return code(xs[-1]) if xs and not p.tags[w.tag].tied(xs[-1]) else None

    def full(w, sec):
        return all(code(x) for x in (w.a, w.b, before(w, sec), response(w)))

    def matches(w, x):
        return code(x) in (code(w.a), code(w.b))

    for (role, k), ws in p.retained.items():
        by = [[w for w in ws if w.kind == s] for s in ("near", k)]
        for kind, batch in zip(("near", k), by):
            valid = [w for w in batch if response(w)]
            for restriction in ("all", "five"):
                scored = [w for w in valid if restriction == "all" or response(w).n == 5]
                types = Counter(code(response(w)) or "missing" for w in scored)
                for name, n in sorted(types.items()):
                    out.put(
                        "code_counts",
                        "role control class subset code n",
                        role,
                        k,
                        kind,
                        restriction,
                        name,
                        n,
                    )

                def match_counts(f):
                    good = [w for w in scored if code(response(w)) and f(w) and all(f(w))]
                    return len(good), sum(code(response(w)) in f(w) for w in good)

                out.put(
                    "code_matches",
                    "role control class subset responses a_known a b_known b both_known either middle_known any_middle last_known last",
                    role,
                    k,
                    kind,
                    restriction,
                    len(scored),
                    *match_counts(lambda w: [code(w.a)]),
                    *match_counts(lambda w: [code(w.b)]),
                    *match_counts(lambda w: [code(w.a), code(w.b)]),
                    *match_counts(lambda w: list(map(code, between(w)))),
                    *match_counts(lambda w: [last(w)]),
                )
            for sec in (10, 30):
                for just5 in (False, True):
                    use = [
                        w
                        for w in valid
                        if before(w, sec) and (not just5 or before(w, sec).n == response(w).n == 5)
                    ]
                    known = [w for w in use if code(before(w, sec)) and code(response(w))]
                    all4 = [w for w in use if full(w, sec)]
                    same = [w for w in use if before(w, sec).n == response(w).n]
                    changed = [w for w in known if code(before(w, sec)) != code(response(w))]
                    pick = [
                        w
                        for w in all4
                        if not matches(w, before(w, sec)) and matches(w, response(w))
                    ]
                    lose = [
                        w
                        for w in all4
                        if matches(w, before(w, sec)) and not matches(w, response(w))
                    ]
                    out.put(
                        "turnover",
                        "role control class history_s only_fives pairs changed_count changed_rhythm same_count changed_duration typed changed_type immediate_typed immediate_changes all_typed gained lost gained_without_repeat immediately_gained",
                        role,
                        k,
                        kind,
                        sec,
                        just5,
                        len(use),
                        len(use) - len(same),
                        sum(not same_shape(before(w, sec), response(w)) for w in use),
                        len(same),
                        sum(
                            5 * abs(response(w).duration - before(w, sec).duration)
                            > before(w, sec).duration
                            for w in same
                        ),
                        len(known),
                        len(changed),
                        sum(p.answers[w].next_after_b for w in known),
                        sum(p.answers[w].next_after_b for w in changed),
                        len(all4),
                        len(pick),
                        len(lose),
                        sum(
                            all(code(x) and code(x) != code(response(w)) for x in between(w))
                            for w in pick
                        ),
                        sum(p.answers[w].next_after_b for w in pick),
                    )
        for sec in (10, 30):

            def comparable(w, z):
                return match_tier(p.tags, depth, w, z) == 6 and all(
                    code(u) and code(u) == code(v)
                    for u, v in [(w.a, z.a), (w.b, z.b), (before(w, sec), before(z, sec))]
                )

            eligible, pairs = nearest(*by, comparable)
            out.put(
                "type_support",
                "role control history_s near eligible pairs both_observed",
                role,
                k,
                sec,
                len(by[0]),
                eligible,
                len(pairs),
                sum(full(w, sec) and full(z, sec) for w, z in pairs),
            )
            shapes(out, role, k, p, by, sec, code, before, response)
        if role == "wearer":
            use = [w for w in ws if full(w, 10)]
            predictors = {w: features(p.tags[w.tag], w, k, depth) for w in use}
            for what in ("code_change", "shape_change", "new_match"):
                batch = (
                    use
                    if what != "new_match"
                    else [w for w in use if not matches(w, before(w, 10))]
                )

                def target(w):
                    a, b = before(w, 10), response(w)
                    return {
                        "code_change": code(a) != code(b),
                        "shape_change": not same_shape(a, b),
                        "new_match": matches(w, b),
                    }[what]

                outcomes = {w: SimpleNamespace(c=response(w), five=int(target(w))) for w in batch}
                store = Tables()
                for subset in ("full", "remove_061"):
                    evaluate(store, (role, k, what), batch, outcomes, predictors, groups, subset)
                for row in store.by["scores"][1:]:
                    out.put(
                        "type_forecasts",
                        "role control endpoint sample model rival n known_groups scored_n scored_groups scored_paired_groups gain low high",
                        *row,
                    )


def shapes(out, role, k, p, by, sec, code, before, response):
    def gap(w, x):
        return min(distance(x, t) for t in (w.a, w.b))

    for immediate in (False, True):
        for task in ("toward", "own"):
            cells = []
            for arm in by:
                metrics = {}
                for w in arm:
                    a, b = before(w, sec), response(w)
                    if code(a) and b and (not immediate or p.answers[w].next_after_b):
                        metrics[w] = gap(w, a) - gap(w, b) if task == "toward" else distance(a, b)
                cells.append(metrics)
            x, y = cells
            common = {w.group for w in x} & {z.group for z in y}

            def group(d, g):
                return [v for w, v in d.items() if w.group == g]

            paired = [diff(group(x, g), group(y, g)) for g in sorted(common)]
            out.put(
                "shape_distance",
                "role control history_s immediate metric near comparison near_mean comparison_mean groups mean_difference smallest largest",
                role,
                k,
                sec,
                immediate,
                task,
                len(x),
                len(y),
                avg(x.values()),
                avg(y.values()),
                len(paired),
                avg(paired),
                *span(paired),
            )
