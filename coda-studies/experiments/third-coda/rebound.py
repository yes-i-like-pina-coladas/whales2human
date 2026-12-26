"""Previous pace and the changing-pause alternative. Descriptive only."""

from collections import Counter, defaultdict
from math import log

import numpy as np

from quality import equal_gaps
from records import PRIMARY, S, same_shape
from reports import avg
from stretch import transitions


def kind(r):
    return r.classification("first")


def parts(x):
    return (x.duration, sum(x.gaps[:2]), sum(x.gaps[2:]))


def features(r, prev, retrospective):
    x = r.prev
    whole, first, last = parts(x)
    prior = prev[x.line] if x.line in prev else None
    vals = [
        log(whole / S),
        log(first / last),
        log(whole / prior.initial) if prior else 0.0,
        log(prior.elapsed / S) if prior else 0.0,
        float(prior is None),
        float(not r.clear_before),
    ]
    if retrospective:
        vals.extend((log(r.elapsed / S), log(1 + r.n), float(not r.clear_after)))
    return vals


def fit(X, Y, groups, Z):
    counts = Counter(groups)
    if len(counts) < 3 or len(groups) < 30:
        return None
    w = np.array([1 / (len(counts) * counts[g]) for g in groups])
    mu = w @ X
    sd = np.sqrt(w @ ((X - mu) ** 2))
    sd[sd < 1e-8] = 1.0

    def design(m):
        return np.column_stack((np.ones(len(m)), (m - mu) / sd))

    a = design(X)
    b = design(Z)
    pen = 0.1 * np.eye(a.shape[1])
    pen[0, 0] = 0
    coef = np.linalg.solve(a.T @ (w[:, None] * a) + pen, a.T @ (w[:, None] * Y))
    # Weighted augmented least squares through a separate decomposition.
    eq = np.vstack((np.sqrt(w)[:, None] * a, np.sqrt(pen)))
    targets = np.vstack((np.sqrt(w)[:, None] * Y, np.zeros((len(pen), Y.shape[1]))))
    check = np.linalg.lstsq(eq, targets, rcond=None)[0]
    if not np.allclose(b @ coef, b @ check, rtol=0, atol=1e-10):
        raise ArithmeticError("Disagreement on log-duration prediction")
    return b @ coef


def baseline(out, roster, repeats, prev):
    x = np.array([parts(r.prev) for r in repeats], dtype=float)
    y = np.array([parts(r.post) for r in repeats], dtype=float)
    log_change = np.log(y / x)
    p = np.array(
        [parts(prev[r.prev.line].prev) if r.prev.line in prev else [np.nan] * 3 for r in repeats]
    )
    models = {"persist": np.zeros_like(log_change), "restore": np.log(p / x)}
    nc = [r.classification("any") != "near" for r in repeats]
    for name in ("history", "pause"):
        a = np.array([features(r, prev, name == "pause") for r in repeats])
        pred = np.full_like(log_change, np.nan)
        for group in sorted({r.group for r in repeats}):
            test = [i for i, r in enumerate(repeats) if r.group == group]
            train = [i for i, r in enumerate(repeats) if r.group != group and nc[i]]
            est = fit(a[train], log_change[train], [repeats[i].group for i in train], a[test])
            if est is not None:
                pred[test] = est
            out.put(
                "rebound_folds",
                "roster model held train n_groups test fitted",
                roster,
                name,
                group,
                len(train),
                len({repeats[i].group for i in train}),
                len(test),
                est is not None,
            )
        models[name] = pred
    near_groups = {r.group for r in repeats if kind(r) == "near"}
    for m, pred in models.items():
        for j, part in enumerate(("total", "opening", "ending")):
            panels = defaultdict(list)
            for i, r in enumerate(repeats):
                if not np.isfinite(pred[i, j]):
                    continue
                err = log_change[i, j] - pred[i, j]
                if kind(r) == "near":
                    out.put(
                        "rebound_predictions",
                        "roster tag x y part model actual_log predicted_log residual",
                        roster,
                        r.tag,
                        r.prev.line,
                        r.post.line,
                        part,
                        m,
                        log_change[i, j],
                        pred[i, j],
                        err,
                    )
                    panels["near"].append((r.group, err))
                if nc[i]:
                    panels["control"].append((r.group, err))
                    if r.group in near_groups:
                        panels["same_groups"].append((r.group, err))
                    if kind(r) in ("offset", "stagger"):
                        panels[kind(r)].append((r.group, err))
            for subset, cases in sorted(panels.items()):
                by = defaultdict(list)
                for k, v in cases:
                    by[k].append(v)
                means = [avg(v) for v in by.values()]
                out.put(
                    "rebound_baselines",
                    "roster part model subset n groups longer_than_expected absolute_error mean_residual min_group max_group",
                    roster,
                    part,
                    m,
                    subset,
                    len(cases),
                    len(by),
                    sum(e > 0 for _, e in cases),
                    avg(avg(abs(t) for t in values) for values in by.values()),
                    avg(means),
                    min(means),
                    max(means),
                )


def controls(out, roster, repeats, prev):
    targets = [r for r in repeats if kind(r) == "near"]
    pool = [r for r in repeats if r.classification("any") != "near"]

    def signature(r):
        old = prev[r.prev.line].initial
        return (r.initial > old) - (r.initial < old)

    def lines(r, triple):
        return {r.prev.line, r.post.line} | ({prev[r.prev.line].prev.line} if triple else set())

    for t in targets:
        for triple in (False, True):
            if triple and t.prev.line not in prev:
                continue
            banned = set().union(
                *(
                    lines(r, triple)
                    for r in targets
                    if r.actor == t.actor and (not triple or r.prev.line in prev)
                )
            )
            comp = [
                r
                for r in pool
                if (not triple or (r.prev.line in prev and signature(r) == signature(t)))
                and lines(r, triple).isdisjoint(banned)
            ]
            for scope in ["scene", "tag", "outside"] if roster == "wearer" else ["scene"]:
                sample = [
                    r
                    for r in comp
                    if {
                        "scene": t.actor == r.actor,
                        "tag": t.tag == r.tag,
                        "outside": t.group != r.group,
                    }[scope]
                ]
                for tight in [False, True]:
                    vals = [
                        r
                        for r in sample
                        if not tight
                        or (
                            10 * abs(r.initial - t.initial) <= t.initial
                            and r.elapsed <= 2 * t.elapsed
                            and t.elapsed <= 2 * r.elapsed
                        )
                    ]
                    out.put(
                        "rebound_controls",
                        "roster tag x y same_previous_direction scope tight n dates longer as_large mean_log",
                        roster,
                        t.tag,
                        t.prev.line,
                        t.post.line,
                        triple,
                        scope,
                        tight,
                        len(vals),
                        len({r.tag for r in vals}),
                        sum(r.change > 0 for r in vals),
                        sum(
                            r.post.duration * t.initial >= t.post.duration * r.initial for r in vals
                        ),
                        avg(r.change for r in vals),
                    )


def measures(out, roster, repeats):
    cases = [r for r in repeats if r.classic]
    prev = {r.post.line: r for r in cases}
    future = {r.prev.line: r for r in cases}
    buckets = defaultdict(list)
    for r in cases:
        k = kind(r)
        p0 = prev.get(r.prev.line)
        z0 = future.get(r.post.line)
        subset = ["all"]
        if p0 and p0.initial > r.initial:
            subset.append("shorter")
        if p0 and p0.initial * 97 >= r.initial * 100:
            subset.append("shorter_3")
        if r.clear_before and r.clear_after:
            subset.append("clear")
        for j, part in enumerate(("total", "opening", "ending")):
            p = parts(p0.prev)[j] if p0 else None
            z = parts(z0.post)[j] if z0 else None
            x, y = parts(r.prev)[j], parts(r.post)[j]
            if k in ["near", "offset"]:
                out.put(
                    "rebound_paths",
                    "roster class tag x y part x_over_p y_over_x y_over_p z_over_y",
                    roster,
                    k,
                    r.tag,
                    r.prev.line,
                    r.post.line,
                    part,
                    x / p if p else None,
                    y / x,
                    y / p if p else None,
                    z / y if z else None,
                )
            for key in subset:
                buckets[part, key, k].append((r.tag, p, x, y, z))
                if r.classification("any") != "near":
                    buckets[part, key, "control"].append((r.tag, p, x, y, z))
    for (part, key, k), seq in sorted(buckets.items()):
        paired = [(p, x, y) for _, p, x, y, _ in seq if p]
        out.put(
            "rebound_directions",
            "roster part subset kind n dates longer above_1 above_5 above_10 above_20 mean_log_change with_p prior_drop rebound above_p prior_mean_log change_with_p mean_log_vs_p with_z z_longer",
            roster,
            part,
            key,
            k,
            len(seq),
            len({s[0] for s in seq}),
            *(sum(y * 100 > x * (100 + q) for _, _, x, y, _ in seq) for q in (0, 1, 5, 10, 20)),
            avg(log(y / x) for _, _, x, y, _ in seq),
            len(paired),
            sum(p > x for p, x, y in paired),
            sum(p > x and y > x for p, x, y in paired),
            sum(y > p for p, x, y in paired),
            avg(log(x / p) for p, x, y in paired),
            avg(log(y / x) for p, x, y in paired),
            avg(log(y / p) for p, x, y in paired),
            sum(bool(z) for _, _, _, _, z in seq),
            sum(z > y for _, _, _, y, z in seq if z),
        )
    controls(out, roster, cases, prev)
    baseline(out, roster, cases, prev)


def replayed(r, primary):
    xs = [x for x in primary.calls if equal_gaps(x, r.prev)]
    ys = [y for y in primary.calls if equal_gaps(y, r.post)]
    return any(x != y and x.t < y.t and abs(y.t - x.t - r.elapsed) <= S for x in xs for y in ys)


def second(out, p, code, check, other):
    first = {tag[:3]: tag for tag in PRIMARY}
    for source, data in [("S19A", p.tags), ("S01", other)]:
        for tag, tl in sorted(data.items()):
            key = first.get(tag[:3])
            if not key or tag not in p.wear:
                continue
            if tag == key and source == "S19A":
                continue
            if any(x.focal is None for x in tl.calls):
                out.put(
                    "rebound_coverage",
                    "source tag subset status n near offset stagger",
                    source,
                    tag,
                    "all",
                    "missing_role",
                    0,
                    0,
                    0,
                    0,
                )
                continue
            raw = source == "S01"
            seq = list(
                transitions(
                    tl,
                    p.wear[tag],
                    1,
                    (lambda r: "five") if raw else code,
                    (lambda r: False) if raw else check,
                )
            )
            if raw:
                subsets = [
                    ("five", [r for r in seq if r.prev.n == 5]),
                    ("shape", [r for r in seq if r.prev.n == 5 and same_shape(r.prev, r.post)]),
                ]
            else:
                subsets = [("typed", seq), ("113", [r for r in seq if r.classic])]
            for subset, batch in subsets:
                out.put(
                    "rebound_coverage",
                    "source tag subset status n near offset stagger",
                    source,
                    tag,
                    subset,
                    "primary" if key == tag else "other",
                    len(batch),
                    *(sum(kind(r) == k for r in batch) for k in ("near", "offset", "stagger")),
                )
                for r in batch:
                    if not r.cues:
                        continue
                    c = r.cues[0]
                    out.put(
                        "rebound_other",
                        "source tag subset primary x y kind A B strong ratio longer possible_repeat",
                        source,
                        tag,
                        subset,
                        key == tag,
                        r.prev.line,
                        r.post.line,
                        kind(r),
                        c.a.line,
                        c.b.line,
                        c.strong if not raw else None,
                        r.post.duration / r.initial,
                        r.change > 0,
                        replayed(r, data[key]) if tag != key and key in data else None,
                    )
