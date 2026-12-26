"""Mutation tests for the point at which each forecast is made.

These tests condition on the files' retrospective scene, marks through each
decision and row labels. They do not prove that those labels can be obtained live.
"""

from fractions import Fraction
from pathlib import Path
import sys
import numpy as np

from context import pressure, context, depth, setting
import early
from inside import flow, Window, Library, distance
import news
from pending import (
    Call,
    GROUP,
    MS,
    read,
    scenes,
    wear,
    controls,
    find_entry,
    match_key,
    panel,
    wait,
    area,
)
import suffix
from tiny import alter
import usual


def at(seq, cut, mode, force=None):
    """Truncate, invent an arbitrary later mark per row, or hit the boundary."""
    revised = []
    for x in seq:
        v = tuple(z for z in x.marks if z <= cut)
        if not v:
            continue
        if mode and x.line == force:
            assert v[-1] < cut
            v = (*v, cut)
        elif mode:
            v = (*v, cut + 1, cut + 700 * MS + x.line)
        revised.append(x._replace(marks=v))
    return revised


def by_id(seq, i):
    return next(x for x in seq if x.line == i)


def entry(seq, ident, bounds):
    j = next(i for i, v in enumerate(seq) if v.line == ident)
    return find_entry(seq, j, bounds, (2, 3, 4), False)


def check_matched(by, mask):
    total = nall = 0
    for p in panel(by, mask):
        total += 1
        data = sorted(by[p.c.scene], key=lambda x: (x.start, x.line))
        limits = mask[p.c.tag]
        end = p.b.start
        expected = controls(p, data, limits)
        for mode in (False, True):
            kept = at(data, end, mode)
            q = entry(kept, p.c.line, limits)
            assert (q.c.line, q.b.line, q.k, q.u) == (p.c.line, p.b.line, p.k, p.u)
            assert wait(q.c, p.k, p.u) == (1 if mode else None)
        assert isinstance(entry(at(data, end, True, p.c.line), p.c.line, limits), str)
        # Compare *each* candidate under its own elapsed-time clock. A later
        # control is not required to exist at the case's absolute cutoff.
        for x in data:
            if x.line == p.c.line or x.role != p.c.role or len(x.marks) < p.k:
                continue
            t = x.marks[p.k - 1] + p.u
            if t < x.start:
                continue
            exp = x in expected
            if exp:
                nall += 1
            for mode in (False, True):
                seq = at(data, t, mode)
                opts = controls(p, seq, limits)
                ids = [c.line for c in opts]
                assert (x.line in ids) == exp
                if exp:
                    assert match_key(p.c, x, p.k) == match_key(p.c, by_id(opts, x.line), p.k)
            if exp:
                assert all(c.line != x.line for c in controls(p, at(data, t, True, x.line), limits))
    print(
        "Exposure and individual candidate cutoffs",
        total,
        "entries,",
        nall,
        "possible controls checked.",
    )


def comparable(v):
    return v._replace(y=None)


def openings(by, mask):
    n = 0
    for o in news.select(by, mask, {}):
        if news.history(o) != "eligible":
            continue
        n += 1
        seq = by[o.c.scene]
        cut = o.c.start + 200 * MS

        def get(rows):
            return news.open_case(rows, by_id(rows, o.c.line), mask[o.c.tag])

        for mode in (False, True):
            q = get(at(seq, cut, mode))
            assert o.involved == q.involved and o.through == q.through
            assert tuple(x.line for x in o.a) == tuple(x.line for x in q.a)
            assert comparable(news.forecast(o)) == comparable(news.forecast(q))
            for g in (0, 36, 86, 136, 165):
                rows = at(seq, cut - g * MS, mode)
                # C eligibility is checked at 200, but the partner timing
                # is withheld after the earlier guard even if it is in the file.
                censored = q._replace(b=by_id(rows, o.b.line))
                assert comparable(news.forecast(o, guard=g)) == comparable(
                    news.forecast(censored, guard=g)
                )
        assert get(at(seq, cut, True, o.c.line)) == "C2 observed"
    print(n, "opening decisions and five guards stable.")


def lookup(by, mask, w, cut, mode, force=False):
    key = w.c.scene
    rows = at(by[key], w.t + cut * MS, mode, w.c.line if force else None)
    tests = flow({key: rows}, mask, decision=cut, require_b=cut == 150)
    hits = [q for q in tests if isinstance(q, Window) and (q.c.line, q.k) == (w.c.line, w.k)]
    if force:
        assert not hits
        return None
    (q,) = hits
    assert (q.b.line, q.j, q.lag) == (w.b.line, w.j, w.lag)
    return q


def interiors(by, mask):
    points = [q for q in flow(by, mask) if isinstance(q, Window)]
    fit = Library(by, mask, points, GROUP)
    for w in points:
        group = GROUP[w.c.tag]
        for mode in (False, True):
            q = lookup(by, mask, w, 150, mode)
            assert q.x == w.x
            for model in (fit.shared, fit.separate):
                assert comparable(model(q, group).v) == comparable(model(w, group).v)
        lookup(by, mask, w, 150, True, True)
    print(len(points), "interior decisions, separate and joint histories stable.")


def fast(by, mask):
    pts = early.cases(by, mask)
    for w, pool in early.selection(pts, pts):
        group = GROUP[w.c.tag]
        choices = [v for v in pts if GROUP[v.c.tag] != group]
        test = early.forecast(w, pool)
        for mode in (False, True):
            q = lookup(by, mask, w, 69, mode)
            assert early.event(q) == early.event(w)
            refs = tuple(sorted(choices, key=lambda z: distance(q, z))[:41])
            assert refs == pool
            pred = early.forecast(q, refs)
            assert test._replace(w=q, target=pred.target) == pred
        lookup(by, mask, w, 69, True, True)
    print(len(pts), "early decisions, arrival bits, predictions and reference order stable.")


def future(by, mask, opening):
    ref = list(suffix.available(by, mask, opening=opening))
    predictors = suffix.h_estimator(by, mask)
    n = 0
    for query in suffix.queries(ref, ref, predictors, opening):
        w = query.t.w
        cut = 200 if opening else 150
        key = w.c.scene
        n += 1
        for mode in (False, True):
            rows = {key: at(by[key], w.t + cut * MS, mode)}
            targets = [
                x
                for x in suffix.available(rows, mask, opening=opening)
                if (x.w.c.line, x.w.k) == (w.c.line, w.k)
            ]
            (q,) = suffix.queries(targets, ref, predictors, opening)
            assert (q.t.h, q.t.m, q.t.x) == (query.t.h, query.t.m, query.t.x)
            assert q.references == query.references and q.solo == query.solo
            assert all(x.group != query.t.group for x in q.references)
            for label in ("D", "X", "H"):
                assert np.array_equal(suffix.weights(q, label), suffix.weights(query, label))
    print(n, "suffix probability forecasts stable at", 200 if opening else 150, "ms.")


def movement(root, by, mask):
    signals = pressure(root)
    state = usual.helper(signals, mask)
    n = 0
    for data in [by] + [usual.shifted(by, i, width) for width in (0, 200, 1000) for i in range(5)]:
        ordered = usual.ordered(data)
        for p in panel(ordered, mask):
            seq = ordered[p.c.scene]
            eligible, details = usual.select(p, seq, mask, state)
            normal = context(p, seq, signals, mask)
            assert eligible[:5] == normal.controls
            for i, fast in details.items():
                c = by_id(seq, i)
                prior = depth(signals, mask, c, c.start)
                exposed = depth(signals, mask, c, c.marks[p.k - 1] + p.u)
                assert fast == (prior, exposed, *setting(seq, c)), (fast, i, p.u)
                n += 1
    print(n, "cached pressure and activity descriptions agree with a raw recount.")


def endpoints():
    scene = ("061b", "test", "one")

    def item(j, values, wearer):
        return Call(j, scene, 1 if wearer else 2, wearer, tuple(values))

    def example(u):
        a = item(1, [0, 100 * MS], True)
        b = item(2, [100 * MS + u], False)
        return a, b

    limit = (0, 3000 * MS)
    for u in (35 * MS, 350 * MS):
        a, b = example(u)
        assert not isinstance(entry([a, b], 1, limit), str)
        assert isinstance(entry([a, b, b._replace(line=3)], 1, limit), str)
        assert isinstance(entry([a, b], 1, (0, b.start + 400 * MS - 1)), str)
        assert not isinstance(entry([a, b], 1, (0, b.start + 400 * MS)), str)
    for u in (35 * MS - 1, 350 * MS + 1):
        assert isinstance(entry(list(example(u)), 1, limit), str)
    assert match_key(a, item(3, [0, 120 * MS], True), 2)[0] == Fraction(6, 5)
    assert match_key(a, item(3, [0, 120 * MS + 1], True), 2) is None
    assert [area(v) for v in (None, 0, 100 * MS, 100 * MS + 1, 400 * MS, 401 * MS)] == [
        300 * MS,
        0,
        0,
        1,
        300 * MS,
        300 * MS,
    ]
    c = item(1, [0, 200 * MS], True)
    for v in (35 * MS, 35 * MS + 1, 69 * MS, 69 * MS + 1, 150 * MS, 150 * MS + 1):
        b = item(2, [20 * MS, 140 * MS, 200 * MS + v], False)
        seq = {scene: [b, c]}
        f = [q for q in flow(seq, {scene[0]: limit}) if isinstance(q, Window)]
        assert bool(f) == (35 * MS < v <= 150 * MS)
        e = early.cases(seq, {scene[0]: limit})
        assert bool(e) == (v > 35 * MS)
        if e:
            assert early.event(e[0]) == (v <= 69 * MS)
    print("Inclusive, exclusive, tie, frame and risk endpoints checked.")


def run(root):
    endpoints()
    seq = read(root)[0]
    by = scenes(seq)
    mask = wear()
    check_matched(by, mask)
    openings(by, mask)
    interiors(by, mask)
    future(by, mask, False)
    future(by, mask, True)
    fast(scenes(alter(x, "first") for x in seq), mask)
    movement(root, by, mask)


if __name__ == "__main__":
    run(Path(sys.argv[1]))
