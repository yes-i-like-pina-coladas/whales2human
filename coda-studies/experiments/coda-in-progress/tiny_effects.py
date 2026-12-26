"""Rebuild decisions and reference populations in each tiny-gap sensitivity."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path

from clock import lead
from continuum import evaluate
from credit import both
from familiar import Trial, previous
from inside import Window, flow, Library
from inside_score import assess, losses
from joint_time import triples, evaluator, limits, opt
from later import legal, measures, report
from news import U, compare, forecast, losses as opening_losses
from pending import MS, GROUP, MAIN, MAIN_SHA, difference, read, records, scenes, wear, write
from score import compare as waiting
from spectra import dbs, linked, compare as spectral
import suffix
from tiny import alter, tiny


def versions(calls):
    yield "raw", calls
    for name in ("first", "last", "interval", "omit"):
        yield name, [y for x in calls if (y := alter(x, name)) is not None]
    for ms, threshold in [("0.1", MS // 10), ("1", MS)]:
        yield "first_" + ms + "ms", [alter(x, "first", threshold) for x in calls]
    yield "just3415", [alter(x, "first") if x.line == 3415 else x for x in calls]


def bundle(data, key, rule, label, ans):
    data[key].append(
        dict(
            rule=rule,
            test=label,
            **{
                k: ans[k]
                for k in (
                    "cases",
                    "groups",
                    "mean",
                    "pooled",
                    "lower",
                    "upper",
                    "omit_min",
                    "omit_max",
                    "tail",
                )
            },
            optimum=ans.get("best_gain"),
            weight=ans.get("weight", ans.get("best_weight")),
        )
    )


def tracking(data, rule, origin, pairs, updates, inside, excess):
    now = defaultdict(dict)
    for p in pairs:
        key = (p.c.line, p.k, p.b.line, 1)
        now["entry"][key] = difference(p) / (60 * MS)
        if p.c.line in excess:
            now["path"][key] = excess[p.c.line]
    for o in updates:
        a, b = opening_losses(forecast(o))[:2]
        now["opening"][o.c.line, 1, o.b.line, 2] = (a - b) / U
    for e in inside:
        a, b = losses(e.v)[:2]
        w = e.w
        now["inside"][w.c.line, w.k, w.b.line, w.j + 1] = (a - b) / U
    if rule == "raw":
        origin.update(now)
        return
    for test, pool in now.items():
        stats = Counter()
        old = origin[test]
        for k in sorted(pool.keys() | old.keys()):
            before, after = old.get(k), pool.get(k)
            if before == after:
                continue
            label = "added" if before is None else "lost" if after is None else "changed"
            stats[label] += 1
            data["changes"].append(
                dict(
                    rule=rule,
                    test=test,
                    C=k[0],
                    k=k[1],
                    B=k[2],
                    cue=k[3],
                    status=label,
                    original=before,
                    new=after,
                )
            )
        data["edits"].append(
            dict(
                rule=rule,
                test=test,
                original=len(old),
                new=len(pool),
                **{k: stats[k] for k in ("added", "lost", "changed")},
            )
        )


def patterns(data, rule, seq, broken, masks, pairs, excess):
    rows = defaultdict(list)
    for x in seq:
        rows[x.tag].append(x)
    marked = {k: sorted((t, x.line) for x in v for t in x.marks) for k, v in rows.items()}
    distinct = []
    for p in pairs:
        tag = p.c.tag
        trial = Trial(
            "entry", Window(p.c, p.k, p.b, 0), p.b.start, difference(p) / (60 * MS), GROUP[tag]
        )
        checks = [
            z
            for z in previous(trial, rows[tag], marked[tag], broken, masks[tag])
            if z["scope"] == "tag"
        ]
        distinct.extend(z for z in checks if z["clear"])
        if p.c.line in (3415, 3246):
            for z in checks:
                data["named"].append(
                    dict(
                        rule=rule,
                        C=p.c.line,
                        n=len(p.c.marks),
                        wait=(p.c.marks[p.k] - p.b.start) / MS,
                        score=trial.score,
                        path=excess.get(p.c.line),
                        **z,
                    )
                )
    data["prior"].append(
        dict(
            rule=rule,
            cases=len(distinct),
            **{
                k: sum(z[k] > 0 for z in distinct)
                for k in ("earlier", "same_length", "similar", "within10", "within25")
            },
        )
    )


def joint(data, rule, seq, masks):
    for a, b, c in triples(scenes(seq, None), masks):
        ev = evaluator(c.tag, None)
        for label in ("onset", "interval", "two_intervals", "all"):
            spans = ev(a, b, c, label)
            x = limits(spans, 1)
            data["joint"].append(
                dict(
                    rule=rule,
                    A=a.line,
                    B=b.line,
                    C=c.line,
                    feature=label,
                    max_wait=opt(x[0][0]),
                    at=x[0][1],
                    max_both=opt(x[2][0]),
                    both_at=x[2][1],
                    A_marks=len(a.marks),
                    B_marks=len(b.marks),
                    C_marks=len(c.marks),
                )
            )


def run(root, out):
    calls, broken = read(root)
    masks = wear()
    data = defaultdict(list)
    origin = {}
    for rule, seq in versions(calls):
        by = scenes(seq)
        pairs, updates = both(by, masks)
        windows = [w for w in flow(by, masks) if isinstance(w, Window)]
        lib = Library(by, masks, windows, GROUP)
        interior = lib.score(windows, GROUP)
        bundle(data, "effects", rule, "entry", waiting(rule, pairs))
        bundle(data, "effects", rule, "opening", compare(rule, [forecast(o) for o in updates]))
        bundle(data, "effects", rule, "inside", assess(interior))
        bundle(data, "effects", rule, "inside_joint", assess(lib.score(windows, GROUP, True)))
        later = defaultdict(list)
        report("main", pairs, by, masks, GROUP, later)
        path = next(r for r in later["later"] if r["measure"] == "excess")
        bundle(data, "effects", rule, "path", path)
        excess = {
            p.c.line: (a - b) / (60 * MS)
            for p in pairs
            if legal(p, masks[p.c.tag]) and len(p.controls) >= 2
            for label, (a, b) in measures(p, by[p.c.scene])
            if label == "excess"
        }
        tracking(data, rule, origin, pairs, updates, interior, excess)
        patterns(data, rule, seq, broken, masks, pairs, excess)
        spans = [
            (GROUP[p.c.tag], p.c.line, *lead(p.b.start, p.c.marks[p.k]))
            for p in pairs
            if p.k < len(p.c.marks)
        ]
        data["limits"].extend(evaluate("direct", rule, spans, 0, 200)[0])
        joint(data, rule, seq, masks)
        if rule in ("first", "interval"):
            targets = list(suffix.available(by, masks))
            qs = suffix.queries(targets, targets, suffix.h_estimator(by, masks))
            pool = [(q, suffix.evaluate(q)) for q in qs]
            for k in ("D", "X", "H", "own"):
                bundle(data, "effects", rule, "later_" + k, suffix.aggregate(pool, k, 0))
        print(rule, len(pairs), len(updates), len(windows), flush=True)
    flagged = {x.line for x in calls if tiny(x)}
    clean = [
        p
        for p in both(scenes(calls), masks)[0]
        if flagged.isdisjoint([x.line for x in (p.c, p.b, *p.controls)])
    ]
    bands = linked(calls, broken, dict(enumerate(records(root / MAIN, MAIN_SHA), 2)), dbs(root))[0]
    bundle(data, "effects", "sets", "spectrum", spectral(clean, bands)[0]["across"])
    for k, values in data.items():
        write(out, "tiny_" + k, values)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
