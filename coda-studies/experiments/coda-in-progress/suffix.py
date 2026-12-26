"""Prospective distributions over continuations. See suffix-plan.md."""

import argparse
from collections import Counter, defaultdict
from functools import lru_cache
from math import fsum, log
from pathlib import Path
from statistics import mean
from typing import NamedTuple

import numpy as np

from archive import sheets, scene_set
from context import flag_table, similar_gaps
from inside import Window, Library, prefix, order, distance, mid, flow
from news import select, history, clip, median4, U
from pending import MS, S, GROUP, read, scenes, summary, wear, write

RES = 10**10
LABELS = ("later", "first", "second", "third", "fourth")


class Timing(NamedTuple):
    group: str
    w: Window
    h: int
    m: int = 0

    @property
    def x(self):
        return 4 * self.w.x


class Query(NamedTuple):
    t: Timing
    references: tuple
    solo: tuple


def h_estimator(by, masks):
    base = Library(by, masks, [], GROUP).base

    @lru_cache(maxsize=6000)
    def predict(w, ignored):
        known = prefix(w.b, w.j)
        rows = [
            (order(known, v), b.line, y - w.lag)
            for b, v, y, room in base[False, w.j]
            if room >= w.lag + 150 * MS
            and 35 * MS < y - w.lag <= 150 * MS
            and GROUP[b.tag] not in ignored
        ]
        return mid(v for _, _, v in sorted(rows)[:21]) if rows else None

    def alone(w, held):
        p = prefix(w.c, w.k)
        rows = [
            (order(p, v), x.line, x)
            for x, v, _, room in base[True, w.k]
            if room >= 1150 * MS and GROUP[x.tag] != held
        ]
        return tuple(x for _, _, x in sorted(rows)[:21])

    return predict, alone


def available(by, masks, opening=False, may=False):
    for value in select(by, masks, {}) if opening else flow(by, masks):
        if opening:
            if history(value) != "eligible" or not value.through:
                continue
            w = Window(value.c, 1, value.b, 1)
            m = clip(median4(value.h_c))
            h = clip(median4(value.h_b), 4 * w.lag + 35 * U, 4 * w.lag + 200 * U) - 4 * w.lag
        elif isinstance(value, Window):
            w = value
            m = h = 0
        else:
            continue
        if w.t + (1200 if opening else 1150) * MS <= masks[w.c.tag][1]:
            yield Timing("May" if may else GROUP[w.c.tag], w, h, m)


def opener(target, z):
    a = target.w.lag
    b = z.w.lag
    value = fsum(
        (log(a / b) ** 2, log(target.m / z.m) ** 2, log((4 * a + target.h) / (4 * b + z.h)) ** 2)
    )
    w = z.w
    return round(value, 12), w.c.line, w.k, w.b.line, w.j


def queries(targets, library, estimators, opening=False):
    predict, alone = estimators
    for target in targets:
        held = target.group
        choices = []
        if not opening:
            h = predict(target.w, frozenset([held]))
            if h is None:
                continue
            target = target._replace(h=h)
        for ref in library:
            if ref.group == held:
                continue
            if opening:
                rank = opener(target, ref)
            else:
                h = predict(ref.w, frozenset([held, ref.group]))
                if h is None:
                    continue
                rank = distance(target.w, ref.w)
                ref = ref._replace(h=h)
            choices.append((rank, ref))
        refs = tuple(r for _, r in sorted(choices, key=lambda p: p[0])[:21])
        if len(refs) >= 5:
            yield Query(target, refs, () if opening else alone(target.w, held))


def times(c, k, cut, edit=0):
    """Output measured times, in ms after decision, clipped as specified."""
    marks = c.marks
    t = marks[k - 1] + cut * MS
    return [
        max(136, min(1000, (marks[k + i] - t) / MS + (edit if i else 0)))
        if k + i < len(marks)
        else 1000
        for i in range(4)
    ]


def path(z, edit=0):
    w = z.w
    return times(w.c, w.k, 200 if w.k == 1 else 150, edit if z.x >= U * 185 // 2 else 0)


def weights(q, method):
    def quantity(z):
        return {"X": z.x, "H": z.h, "D": z.x - z.h}[method]

    v = quantity(q.t)
    w = np.array([1 / (1 + ((quantity(z) - v) / (20 * U)) ** 2) for z in q.references])
    return w / w.sum()


def expected(distances, between, p):
    return (p @ distances - 0.5 * np.einsum("i,ijk,j->k", p, between, p)) / 864


def scores(target, neighbors, options):
    ref = np.array(neighbors)
    a = abs(ref - np.array(target))
    b = abs(ref[:, None, :] - ref[None, :, :])
    u = np.ones(len(neighbors)) / len(neighbors)
    initial = expected(a, b, u)
    result = {"uniform": (initial, initial)}
    for label, v in options.items():
        result[label] = (expected(a, b, (u + v) / 2), expected(a, b, v))
    return result


def summarize(v):
    return float(v[1:].mean()), *map(float, v)


def evaluate(q, edit=0):
    target = path(q.t, edit)
    methods = ("D", "X") if edit else ("D", "X", "H")
    ans = scores(target, [path(z, edit) for z in q.references], {m: weights(q, m) for m in methods})
    if not edit and q.solo:
        ans["own"] = scores(target, [times(x, q.t.w.k, 150) for x in q.solo], {})["uniform"]
    return {k: tuple(map(summarize, v)) for k, v in ans.items()}


def emit(q, result):
    w = q.t.w
    inputs = dict(
        group=q.t.group,
        C=w.c.line,
        k=w.k,
        B=w.b.line,
        j=w.j,
        neighborhood=len(q.references),
        solo=len(q.solo),
        D=(q.t.x - q.t.h) / U,
    )
    for name in ("D", "H", "X", "own"):
        if name not in result:
            continue
        base = result["uniform"][0][0]
        half, full = result[name]
        yield dict(
            **inputs,
            method=name,
            baseline=base,
            error=half[0],
            gain=base - half[0],
            full=full[0],
            **{key: result["uniform"][0][j] - half[j] for j, key in enumerate(LABELS) if j},
        )


def aggregate(data, key, idx, by_row=False):
    # Recover the linear and quadratic terms of the mixture loss without a grid.
    scores_by = defaultdict(list)
    by_recipient = defaultdict(list)
    for q, r in data:
        if key not in r:
            continue
        base = r["uniform"][0][idx]
        half, full = (v[idx] for v in r[key])
        row = (base, half, full)
        if by_row:
            by_recipient[q.t.group, q.t.w.c.line].append(row)
        else:
            scores_by[q.t.group].append(row)
    for (g, i), seq in by_recipient.items():
        scores_by[g].append(tuple(mean(v) for v in zip(*seq)))
    gains = {g: [60 * round((x - y) * RES) for x, y, _ in rows] for g, rows in scores_by.items()}
    stats = summary(gains, RES, 0.002)

    def avg(j):
        return mean(mean(z[j] for z in seq) for seq in scores_by.values())

    base, half, full = map(avg, (0, 1, 2))
    if key == "own":
        return dict(**stats, uniform=base, error=half, full=None, best_gain=None, best_weight=None)
    quad = 2 * (full - 2 * half + base)
    linear = full - base - quad
    if quad < -1e-12:
        raise ArithmeticError("nonconvex forecast loss")
    options = [0.0, 1.0]
    if quad > 0 and 0 < -linear < 2 * quad:
        options.append(-linear / (2 * quad))
    loss, w = min(((quad * t + linear) * t, t) for t in options)
    return dict(**stats, uniform=base, error=half, full=full, best_gain=-loss, best_weight=w)


def subsets(data, flags):
    yield "all", data
    bad = flags["ms2"] | flags["review"] | flags["old"]
    yield (
        "joint",
        [
            (q, r)
            for q, r in data
            if bad.isdisjoint([q.t.w.c.line, q.t.w.b.line])
            and not (
                abs(q.t.w.b.start - q.t.w.c.start) <= 2 * S and similar_gaps(q.t.w.c, q.t.w.b, 10)
            )
        ],
    )
    yield "row", data
    for g in sorted({q.t.group for q, _ in data}):
        yield "only_" + g, [(q, r) for q, r in data if q.t.group == g]


def run(root, out):
    calls, broken = read(root)
    flags = flag_table(root, calls, broken)[0]
    by = scenes(calls)
    masks = wear()
    estimators = h_estimator(by, masks)
    other, mask = scene_set(
        {r["name"]: (seq, span) for r, seq, span in sheets(root, "S04") if r["panel"] == "core"},
        False,
    )
    interior = list(available(by, masks))
    opening = list(available(by, masks, True))
    may = list(available(other, mask, may=True))
    stats, counts, details = [], [], []
    for name, pool, library in [
        ("inside", interior, interior),
        ("opening", opening, opening),
        ("May", may, interior),
    ]:
        qs = list(queries(pool, library, estimators, name == "opening"))
        size = Counter(len(q.references) for q in qs)
        assert name == "opening" or all(q.solo for q in qs)
        counts.append(
            dict(
                panel=name,
                covered=len(pool),
                qualified=len(qs),
                ref_min=min(size),
                ref_max=max(size),
                own_min=min(len(q.solo) for q in qs),
            )
        )
        for edit in [0, 60, 180, 1000] if name == "inside" else [0]:
            data = [(q, evaluate(q, edit)) for q in qs]
            if not edit:
                details.extend(dict(panel=name, **z) for q, r in data for z in emit(q, r))
            for sub, used in (
                subsets(data, flags) if not edit and name == "inside" else [("all", data)]
            ):
                for i, key in enumerate(LABELS if sub == "all" and not edit else LABELS[:1]):
                    answers = {
                        m: aggregate(used, m, i, sub == "row") for m in data[0][1] if m != "uniform"
                    }
                    for method, ans in answers.items():
                        if (name, sub, method, i, edit) != ("inside", "all", "D", 0, 0):
                            ans["verdict"] = "descriptive"
                        elif ans["verdict"] == "lead" and ans["error"] >= min(
                            answers[m]["error"] for m in ("own", "H")
                        ):
                            ans["verdict"] = "inconclusive"
                        stats.append(
                            dict(
                                panel=name, edit=edit, subset=sub, target=key, method=method, **ans
                            )
                        )
    write(out, "suffix", stats)
    write(out, "suffix_support", counts)
    write(out, "suffix_cases", details)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
