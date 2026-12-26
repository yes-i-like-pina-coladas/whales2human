"""Trace tiny intervals in both directions and test single positions in the largest examples."""

import argparse
from collections import defaultdict
from decimal import Decimal
from pathlib import Path
from statistics import mean

from credit import S01, S01_SHA, both, earlier_version
from familiar import Trial, previous
from inside import Window
from later import legal, measures, relative, report
from pending import GROUP, MS, MAIN, MAIN_SHA, difference, read, records, scenes, ticks, wear, write
from score import compare
from spectra import dbs, linked, parse_id
from tiny import TINY, alter, gaps, match, tiny

NAMED = (411, 1695, 3415)


def align(a, b):
    b_index = defaultdict(list)
    for x in b:
        b_index[x.tag, x.role].append(x)
    return {x.line: match(x, b_index[x.tag, x.role])[1] for x in a}


def full(record, nmax):
    requested = int(Decimal(record["nClicks"])) - 1
    v = [Decimal(record[f"ICI{j}"] or 0) for j in range(1, 1 + min(requested, nmax))]
    gaps = [ticks(d) for d in v if d.is_finite() and d > 0]
    return gaps, requested > nmax, len(gaps) < min(requested, nmax)


def detail(x, y, mutual, r, s):
    a = full(r, 40)
    b = full(s, 28) if s else (None, None, None)

    def drop(seq):
        return [v for v in seq if v >= TINY]

    total = sum(v for v in gaps(x) if v < TINY)
    residual = ticks(s["Duration"]) - sum(gaps(y)) if y else None
    return dict(
        tag=x.tag,
        line=x.line,
        old=y.line if y else None,
        mutual=int(mutual),
        tiny=int(tiny(x)),
        old_tiny=int(tiny(y)) if y else None,
        overflow=int(a[1]),
        breaks=int(a[2]),
        old_overflow=int(b[1]) if y else None,
        old_breaks=int(b[2]) if y else None,
        original=int(gaps(x) == gaps(y)) if y else None,
        drop_new=int(drop(gaps(x)) == gaps(y)) if y else None,
        drop_both=int(drop(gaps(x)) == drop(gaps(y))) if y else None,
        positive=int(drop(a[0]) == drop(b[0])) if y else None,
        removed_us=total * 1000 / MS,
        old_residual_us=(residual * 1000 / MS if y else None),
        matches_residual=int(abs(total - residual) * 10000 <= MS) if y else None,
    )


def cross(root, calls, old, meta, broken, all_tables):
    old_rows = dict(enumerate(records(root / S01, S01_SHA), 2))
    forward = align(calls, old)
    reverse = align(old, calls)
    for x in old:
        if tiny(x):
            z = reverse[x.line]
            all_tables["reverse"].append(
                dict(
                    tag=x.tag,
                    S01=x.line,
                    linked=z.line if z else None,
                    tiny_in_both=int(tiny(z)) if z else None,
                    mutual=int(forward[z.line] == x) if z else None,
                )
            )
    groups = defaultdict(list)
    for x in calls:
        y = forward[x.line]
        mutual = y is not None and reverse[y.line] == x
        entry = detail(x, y, mutual, meta[x.line], old_rows[y.line] if y else None)
        groups["all"].append(entry)
        if tiny(x):
            groups["S19A"].append(entry)
            if entry["drop_new"]:
                groups["single_release_match"].append(entry)
        if mutual:
            key = "affected" if tiny(x) or tiny(y) else "ordinary"
            groups[key].append(entry)
        if tiny(x) or y and tiny(y) or x.line in NAMED:
            all_tables["trace"].append(entry)
    for name, rows in groups.items():
        all_tables["trace_counts"].append(
            dict(
                subset=name,
                n=len(rows),
                linked=sum(r["old"] is not None for r in rows),
                **{
                    k: sum(r[k] or 0 for r in rows)
                    for k in (
                        "mutual",
                        "overflow",
                        "breaks",
                        "old_overflow",
                        "old_breaks",
                        "original",
                        "drop_new",
                        "drop_both",
                        "positive",
                        "matches_residual",
                    )
                },
            )
        )
    db = dbs(root)
    rows = [x for x in calls if x.focal and (tiny(x) or x.line in NAMED)]
    for rule in ("raw", "interval"):
        seq = [alter(x, rule) for x in rows]
        _, _, status = linked(seq, broken, meta, db)
        for x in seq:
            key = parse_id(meta[x.line]["codaNUM2018"])
            n = len(x.marks)
            ids = sorted(j for j, _ in db[2][key])
            same = ids == list(range(1, n + 1))
            flag, label = status[x.line]
            all_tables["positions"].append(
                dict(
                    tag=x.tag,
                    line=x.line,
                    rule=rule,
                    marks=n,
                    metadata=len(db[0][key]),
                    indices=len(ids),
                    agree=int(same),
                    status=flag,
                    label=label,
                )
            )


def selected(pairs):
    return [p for p in pairs if all(not tiny(x) for x in [p.b, p.c, *p.controls])]


def distance_sets(by, masks, data):
    samples = both(by, masks)[0]
    pool = selected(samples)
    for key, pairs in [("original", samples), ("intact", pool)]:
        summary = defaultdict(list)
        report("main", pairs, by, masks, GROUP, summary)
        for name, result in [
            ("entry", compare(key, pairs)),
            ("path", next(r for r in summary["later"] if r["measure"] == "excess")),
        ]:
            data["intact"].append(
                dict(
                    test=name,
                    rule=key,
                    **{
                        v: result[v]
                        for v in (
                            "cases",
                            "groups",
                            "mean",
                            "lower",
                            "upper",
                            "omit_min",
                            "omit_max",
                            "tail",
                        )
                    },
                )
            )


def examples(calls, masks, broken, data):
    original = both(scenes(calls), masks)[0]

    def readings():
        for rule in ("raw", "first", "last", "interval"):
            yield rule, [alter(x, rule) for x in calls], None
        for p in original:
            if p.c.line not in NAMED:
                continue
            for x in [p.c, p.b, *p.controls]:
                remove = set()
                for j, d in enumerate(gaps(x)):
                    if d < TINY:
                        remove.update([j, j + 1])
                for j in sorted(remove):
                    alt = x._replace(marks=x.marks[:j] + x.marks[j + 1 :])
                    yield (
                        f"omit_{x.line}_{j + 1}",
                        [alt if z.line == x.line else z for z in calls],
                        p.c.line,
                    )

    for rule, seq, only in readings():
        by = scenes(seq)
        for p in both(by, masks)[0]:
            if p.c.line not in NAMED or (only and p.c.line != only):
                continue
            if len(p.controls) < 2 or not legal(p, masks[p.c.tag]):
                raise ValueError(p.c.line)
            a, b = dict(measures(p, by[p.c.scene]))["excess"]
            case = relative(p.c, p.k, p.u)
            others = [relative(x, p.k, p.u) for x in p.controls]
            d = dict(
                rule=rule,
                C=p.c.line,
                B=p.b.line,
                k=p.k,
                n=len(p.c.marks),
                controls=",".join(str(x.line) for x in p.controls),
                after=len(case),
                control_mean=mean(map(len, others)),
                path=(a - b) / (60 * MS),
                score=difference(p) / (60 * MS),
            )
            data["extreme"].append(d)
            for j in range(max(len(case), max(map(len, others)))):

                def at(v):
                    return v[j] / MS if j < len(v) else 1000.0

                data["successors"].append(
                    dict(
                        rule=rule,
                        C=p.c.line,
                        j=j + 1,
                        listed=int(j < len(case)),
                        mark_ms=at(case),
                        control_ms=mean(map(at, others)),
                        listed_controls=sum(len(v) > j for v in others),
                    )
                )
            if rule in ("raw", "interval"):
                tag = p.c.tag
                rows = [x for x in seq if x.tag == tag]
                marks = sorted((t, x.line) for x in rows for t in x.marks)
                trial = Trial("entry", Window(p.c, p.k, p.b, 0), p.b.start, d["score"], GROUP[tag])
                data["previous"].extend(
                    dict(rule=rule, C=p.c.line, **r)
                    for r in previous(trial, rows, marks, broken, masks[tag])
                    if r["scope"] == "tag"
                )


def run(root, out):
    calls, broken = read(root)
    old = list(earlier_version(root))
    data = defaultdict(list)
    meta = dict(enumerate(records(root / MAIN, MAIN_SHA), 2))
    cross(root, calls, old, meta, broken, data)
    distance_sets(scenes(calls), wear(), data)
    examples(calls, wear(), broken, data)
    for key, values in data.items():
        write(out, "tiny_" + key, values)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
