"""Forecast C's suffix at C2, including separate and joint timing updates."""

import argparse
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from statistics import median

from context import pressure, level
from credit import earlier_version, S01, S01_SHA
from flags import contact
from joint_time import evaluator
from pending import MS, S, read, scenes, wear, write, records

LIMITS = (550 * MS, S)


def versions(root):
    yield "S19A", *read(root)
    rows = list(earlier_version(root))
    count = (int(float(r["nClicks"])) for r in records(root / S01, S01_SHA))
    yield "S01", rows, {x.line for n, x in zip(count, rows, strict=True) if len(x.marks) != n}


def cases(rows, mask):
    lo, hi = mask
    known = [r for r in rows if r.focal is not None and r.role > 0 and len(r.marks) >= 2]
    partners = sorted((x for x in known if not x.focal), key=lambda x: (x.start, x.line))
    for a, b in combinations(partners, 2):
        if b.start - a.start > 500 * MS or a.role == b.role:
            continue
        for c in known:
            if not c.focal or max(a.marks[1], b.marks[1]) > c.marks[1]:
                continue
            if (
                lo <= min(a.start, c.start)
                and c.marks[1] + S <= hi
                and max(b.start, c.start) - min(a.start, c.start) <= 2 * S
            ):
                yield a, b, c


def gap(x):
    return x.marks[1] - x.start


def ratio(x, c):
    return Fraction(max(gap(x), gap(c)), min(gap(x), gap(c)))


def middle(values):
    return median(Fraction(v) for v in values)


def ms(x):
    return float(x / MS) if x is not None else None


def ids(choices):
    return ",".join(str(x.line) for x in choices)


def library(abc, rows, tag_marks, broken, mask):
    """No suffix of the three rows enters this calculation."""
    a, b, c = abc
    start = min(a.start, c.start)
    old = [
        x
        for x in rows
        if x.line not in broken
        and len(x.marks) >= 2
        and max(mask[0], start - 60 * S) <= x.start
        and x.marks[-1] < start
    ]
    prior = {
        p.line: sorted(
            [x for x in old if x.role == p.role and x.focal == p.focal],
            key=lambda x: (-x.start, -x.line),
        )[:3]
        for p in (a, b)
    }
    selves = sorted(
        (x for x in old if x.focal and x.role == c.role and ratio(x, c) <= Fraction(6, 5)),
        key=lambda x: (ratio(x, c), -x.start, x.line),
    )
    alone = [
        x
        for x in selves
        if not any(j != x.line and x.start <= t <= x.marks[-1] for j, t in tag_marks)
    ]
    return prior[a.line], prior[b.line], alone, selves


def past(times):
    return tuple(t - times[1] for t in times[2:] if t - times[1] <= S)


def target(times):
    seq = past(times)
    return tuple(min(cap, seq[j]) if j < len(seq) else cap for j, cap in enumerate(LIMITS))


def adjust(x, floor, cap):
    return max(floor, min(cap, x))


def timing(a, b, n, m, decision):
    if not n or not m:
        return
    q = a.start + middle(gap(r) for r in n)
    r = b.start + middle(gap(y) for y in m)
    x = a.marks[1]
    y = b.marks[1]
    for name in ("separation", "overlap150"):

        def d(u, v):
            diff = abs(u - v)
            return diff if name == "separation" else max(0, 150 * MS - diff)

        prior = d(q, r)
        change_a = d(x, r) - prior
        change_b = d(q, y) - prior
        change = d(x, y) - prior
        interaction = change - change_a - change_b
        details = dict(
            feature=name,
            a_pred_rel_C2_ms=ms(q - decision),
            b_pred_rel_C2_ms=ms(r - decision),
            a_rel_C2_ms=ms(x - decision),
            b_rel_C2_ms=ms(y - decision),
            expected_ms=ms(prior),
            measured_feature_ms=ms(d(x, y)),
            interaction_ms=ms(interaction),
        )
        yield (
            details,
            dict(
                own=0,
                A=change_a / 2,
                B=change_b / 2,
                add=(change_a + change_b) / 2,
                joint=change / 2,
            ),
        )


def windows(key, abc, times, signals):
    a, b, c = abc
    for label, source in (("direct", None), ("surface", signals)):
        if source is not None and any(
            level(source, c.tag, t) is None for t in (*a.marks[:2], *b.marks[:2], *times[:2])
        ):
            continue
        ev = evaluator(c.tag, source)
        first, second = ev(a, b, c._replace(marks=times[:2]), "interval")
        i = 0
        detected = None
        for j, t in enumerate(times[2:], 3):
            if t - times[1] > S:
                break
            if source is not None and level(source, c.tag, t) is None:
                continue
            bounds = ev(a, b, c._replace(marks=(t,)), "interval")[0]
            if bounds[0] >= 100:
                i = j
                detected = t, bounds
                break
        new = first[3] < 0 <= second[0]
        yield dict(
            **key,
            path=label,
            early_lo_C1_ms=first[2],
            early_hi_C1_ms=first[3],
            joint_lo_C2_ms=second[0],
            joint_hi_C2_ms=second[1],
            both_new=int(new),
            too_fast_at_100=int(second[1] < 100),
            first_late_ordinal=i or None,
            after_C2_ms=ms(detected[0] - times[1]) if detected else None,
            joint_lo_late_ms=detected[1][0] if detected else None,
            joint_hi_late_ms=detected[1][1] if detected else None,
            rejects_cancel=int(new and second[1] < 100 and detected is not None),
        )


def check_prefix(abc, rows, marks, broken, mask, ref):
    cutoff = abc[2].marks[1]

    def interfere(x):
        if x not in abc:
            return x
        return x._replace(marks=x.marks[:2] + (cutoff + MS, cutoff + 2 * S))

    changed = [interfere(x) for x in rows]
    altered = [(i, t) for i, t in marks if i not in {x.line for x in abc} or t <= cutoff]
    altered.extend((x.line, cutoff + MS) for x in abc)
    changed_abc = tuple(interfere(x) for x in abc)
    assert changed_abc in list(cases(changed, mask))
    assert library(changed_abc, changed, altered, broken, mask) == ref
    assert list(timing(*changed_abc[:2], *ref[:2], cutoff)) == list(
        timing(*abc[:2], *ref[:2], cutoff)
    )


def analyze(abc, rows, marks, broken, mask, conflict, signals, version):
    a, b, c = abc
    key = dict(
        source=version,
        tag=c.tag,
        A=a.line,
        B=b.line,
        C=c.line,
        starts="near" if b.start - a.start < 150 * MS else "offset",
    )
    ref = library(abc, rows, marks, broken, mask)
    check_prefix(abc, rows, marks, broken, mask, ref)
    n, m, alone, selves = ref
    baseline = target(alone[0].marks) if alone else None
    age = c.marks[1] - max(a.marks[1], b.marks[1])
    floor = max(0, 136 * MS - age)

    def hits(x):
        return conflict.get(x.line, set())

    yield (
        "after_triples",
        dict(
            **key,
            ab_ms=ms(b.start - a.start),
            cb_ms=ms(c.start - b.start),
            first_C_ms=ms(gap(c)),
            age_ms=ms(age),
            floor_ms=ms(floor),
            prefix_contact=",".join(
                f"{r}{i}" for r, x in zip("ABC", abc) for i in sorted(hits(x)) if i <= 2
            ),
            suffix_contact=",".join(str(i) for i in sorted(hits(c)) if i > 2),
            history_A=ids(n),
            history_B=ids(m),
            isolated=ids(alone),
            earlier=ids(selves),
            joint_forecast=int(bool(n and m and alone)),
        ),
    )
    for reading in ("listed", "omit"):
        times = tuple(
            t for j, t in enumerate(c.marks, 1) if j <= 2 or reading == "listed" or j not in hits(c)
        )
        obs = target(times)
        actual = past(times)
        spec = dict(**key, reading=reading)
        yield from (("after_bounds", r) for r in windows(spec, abc, times, signals))
        for rank, x in enumerate(selves, 1):
            pred = past(x.marks)
            yield (
                "after_donors",
                dict(
                    **spec,
                    rank=rank,
                    row=x.line,
                    isolated_rank=alone.index(x) + 1 if x in alone else None,
                    ratio=float(ratio(x, c)),
                    before_ms=ms(min(a.start, c.start) - x.start),
                    forecast_tail=len(pred),
                    actual_tail=len(actual),
                    same_count=int(len(pred) == len(actual)),
                    common_positions=min(len(pred), len(actual)),
                    largest_error_ms=ms(
                        max((abs(u - v) for u, v in zip(pred, actual)), default=None)
                    ),
                ),
            )
        for j, limit in enumerate(LIMITS):
            y = adjust(obs[j], floor, limit)
            part = dict(**spec, ordinal=j + 3, observed_ms=ms(obs[j]), scored_ms=ms(y))
            for pool, options in (("isolated", alone), ("all", selves)):
                for k in (1, 3):
                    donors = options[:k]
                    if donors:
                        raw = middle(target(x.marks)[j] for x in donors)
                        fitted = adjust(raw, floor, limit)
                        yield (
                            "after_forecast",
                            dict(
                                **part,
                                pool=pool,
                                k=k,
                                rows=ids(donors),
                                raw_ms=ms(raw),
                                forecast_ms=ms(fitted),
                                error_ms=ms(fitted - y),
                            ),
                        )
            if baseline:
                for detail, changes in timing(a, b, n, m, c.marks[1]):
                    preds = {r: adjust(baseline[j] + v, floor, limit) for r, v in changes.items()}
                    errors = {r: v - y for r, v in preds.items()}
                    margin = min(abs(x) for name, x in errors.items() if name != "joint") - abs(
                        errors["joint"]
                    )
                    yield (
                        "after_pair",
                        dict(
                            **part,
                            **detail,
                            **{r + "_ms": ms(x) for r, x in preds.items()},
                            **{r + "_error_ms": ms(x) for r, x in errors.items()},
                            best_rival_minus_joint_ms=ms(margin),
                        ),
                    )


def main(root, out):
    signals = pressure(root)
    masks = wear()
    reports = defaultdict(list)
    for version, seq, broken in versions(root):
        tagged = defaultdict(list)
        for x in seq:
            tagged[x.tag].extend((x.line, t) for t in x.marks)
        _, close = contact(seq, 10)
        for (tag, _, _), rows in scenes(seq).items():
            for abc in cases(rows, masks[tag]):
                for file, line in analyze(
                    abc, rows, tagged[tag], broken, masks[tag], close, signals, version
                ):
                    reports[file].append(line)
    for name, table in sorted(reports.items()):
        write(out, name, table)
        print(name, len(table))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("data", type=Path)
    cli.add_argument("out", type=Path)
    args = cli.parse_args()
    main(args.data, args.out)
