"""Can central matches themselves produce smaller distances to the exposed call?"""

import argparse
from bisect import bisect_left
from collections import defaultdict
import concurrent.futures as cf
from functools import lru_cache, partial
from itertools import combinations
from pathlib import Path
import random
from statistics import median, mean

import numpy as np

from context import (
    pressure,
    depth,
    matches,
    setting,
    similar,
    similar_gaps,
    flag_table,
    reblock,
    context,
)
from later import relative, distance, compare, legal
from pending import (
    TAGS,
    GROUP,
    S,
    MS,
    panel,
    read,
    scenes,
    controls,
    match_key,
    wear,
    summary,
    write,
)
from replay import move, shift_world


def covered(p, masks):
    return len(p.controls) >= 2 and legal(p, masks[p.c.tag])


def helper(signals, masks):
    @lru_cache(maxsize=180000)
    def measured(tag, r):
        # Snap up to a half-sample. Both ends of the half-open one-second
        # pressure window pick exactly the same samples at 10 or 12.5 Hz.
        fs = signals[tag][1]
        assert S % fs == 0
        t = r * S // fs
        return depth(signals, masks, Tag(tag), t)

    @lru_cache(maxsize=None)
    def own(x, constant_rows):
        a, b, h = setting(constant_rows, x)
        return a, h

    def describe(x, k, u, seq, starts):
        tag = x.tag

        def state(t):
            if t - 11 * S < masks[tag][0] or t > masks[tag][1] or tag == "091a" and t >= 6432 * S:
                return None
            fs = signals[tag][1]
            return measured(tag, -(-t * fs // S))

        # Rows of C's own role with known wearer status are held fixed
        # in every shifted scene. All other row starts are recounted.
        a, h = own(x, tuple(v for v in seq if v.role == x.role and v.focal == x.focal))
        n = bisect_left(starts, x.start) - bisect_left(starts, x.start - 10 * S)
        return state(x.start), state(x.marks[k - 1] + u), a, n - a, h

    return describe


class Tag:
    def __init__(self, tag):
        self.tag = tag


def compatible(x, y):
    return (
        matches(x[0], y[0])
        and matches(x[1], y[1])
        and abs(x[2] - y[2]) <= 1
        and abs(x[3] - y[3]) <= 1
        and similar(x[4], y[4])
    )


def select(p, seq, masks, describe):
    starts = [v.start for v in seq]
    opts = controls(p, seq, masks[p.c.tag])
    details = {v.line: describe(v, p.k, p.u, seq, starts) for v in (p.c, *opts)}
    return tuple(x for x in opts if compatible(details[p.c.line], details[x.line])), details


def symmetric(p, details):
    for n in range(len(p.controls), 1, -1):
        for subset in combinations(p.controls, n):
            if all(
                match_key(x, y, p.k) is not None and compatible(details[x.line], details[y.line])
                for x, y in combinations(subset, 2)
            ):
                return p._replace(controls=subset)
    return p._replace(controls=())


def discrepancy(p):
    rows = [relative(x, p.k, p.u) for x in (p.c, *p.controls)]
    u, v = compare(rows, distance)
    return u - v


def nuisance(p, prior=False, med=False):
    if prior:
        rows = [tuple(b - a for a, b in zip(x.marks, x.marks[1 : p.k])) for x in (p.c, *p.controls)]

        def d(a, b):
            return sum(abs(u - v) for u, v in zip(a, b, strict=True))
    else:
        d = distance
        rows = [relative(x, p.k, p.u) for x in (p.c, *p.controls)]
    if not med:
        u, v = compare(rows, d)
        return u - v

    def middle(seq):
        return median([60 * z for z in seq])

    return middle(d(rows[0], x) for x in rows[1:]) - middle(
        d(x, y) for x, y in combinations(rows[1:], 2)
    )


def ordered(by):
    return {scene: sorted(seq, key=lambda x: (x.start, x.line)) for scene, seq in by.items()}


def build(by, masks, describe):
    seqs = ordered(by)
    for p in panel(seqs, masks):
        if len(p.controls) < 2:
            continue
        seq = seqs[p.c.scene]
        all_ok, details = select(p, seq, masks, describe)
        q = p._replace(controls=all_ok[:5])
        if covered(q, masks):
            yield q, seq, all_ok, symmetric(q, details)


def central(by, masks, signals, flags, meta, data):
    describe = helper(signals, masks)
    results = defaultdict(list)
    bad = flags["review"] | flags["old"] | flags["ms2"]
    for p, seq, every, subset in build(by, masks, describe):
        assert context(p, seq, signals, masks) == p
        c = p.c
        base = discrepancy(p)
        for k in (
            "primary",
            "early" if GROUP[c.tag] in {GROUP[t] for t in TAGS[:7]} else "later",
            "k" + str(p.k),
            "n" + str(len(p.controls)),
            "date_" + c.tag,
            "group_" + GROUP[c.tag],
        ):
            results[k].append((c, base))
        for key in ("median", "prior_mean", "prior_median"):
            results[key].append((c, nuisance(p, key.startswith("prior"), key.endswith("median"))))
        row = dict(
            C=c.line,
            tag=c.tag,
            k=p.k,
            n=len(p.controls),
            all_controls=len(every),
            observed=base / (60 * MS),
        )
        for key, alt in [
            ("symmetric", subset),
            ("two", p._replace(controls=p.controls[:2])),
            ("earlier", p._replace(controls=tuple(v for v in every if v.start < c.start)[:5])),
            (
                "past",
                p._replace(
                    controls=tuple(v for v in every if v.marks[p.k - 1] + p.u + S < c.start)[:5]
                ),
            ),
            (
                "same_count",
                p._replace(controls=tuple(v for v in p.controls if len(v.marks) == len(c.marks))),
            ),
        ]:
            row[key] = None
            if covered(alt, masks):
                val = discrepancy(alt)
                row[key] = val / (60 * MS)
                results[key].append((c, val))
        if not similar_gaps(c, p.b, 10) and bad.isdisjoint([x.line for x in (c, p.b, *p.controls)]):
            results["assigned"].append((c, base))
        shams = []
        for x in every:
            false = p._replace(c=x)
            opts, _ = select(false, seq, masks, describe)
            assert c not in opts
            q = false._replace(controls=opts[:5])
            assert context(false, seq, signals, masks) == q
            if covered(q, masks):
                shams.append((x, discrepancy(q)))
        for key, shifts in (
            ("chosen", [s for x, s in shams if x in p.controls]),
            ("all", [s for _, s in shams]),
        ):
            row[key + "_shams"] = len(shifts)
            row[key + "_mean"] = mean(shifts) / (60 * MS) if shifts else None
            if shifts:
                from fractions import Fraction

                value = Fraction(sum(shifts), len(shifts))
                results[key + "_sham"].append((c, value))
                results[key + "_original"].append((c, base))
                results[key + "_minus_sham"].append((c, base - value))
        data["usual_cases"].append(row)
    for h in (
        "assigned",
        "earlier",
        "past",
        "symmetric",
        "same_count",
        "chosen_minus_sham",
        "all_minus_sham",
    ):
        results.setdefault(h, [])
    for x, _ in results["primary"]:
        results["omit_" + str(x.line)] = [(c, v) for c, v in results["primary"] if x != c]
    for key in ("IDN", "IDN_all"):
        results[key] = results["primary"]
    for key, observations in results.items():
        labels = reblock(meta, key == "IDN_all") if key.startswith("IDN") else GROUP
        stat = defaultdict(list)
        for c, v in observations:
            stat[labels[c.tag]].append(v)
        val = summary(stat, threshold=40)
        val["verdict"] = "descriptive"
        data["usual"].append(
            dict(
                variant=key,
                negative=sum(sum(v) < 0 for v in stat.values()),
                **{
                    k: float(v) if k in ("mean", "pooled") and v is not None else v
                    for k, v in val.items()
                },
            )
        )


def shifted(by, i, width):
    if not width:
        return shift_world(by, i)
    gen = random.Random(25122612 + i)
    result = {}
    for s, seq in by.items():
        dt = gen.randint(-width * MS, width * MS)
        result[s] = [v if v.focal is True else move(v, dt) for v in seq]
    return result


def summarize(by, masks, describe):
    values = [defaultdict(list), defaultdict(list)]
    for p, _, _, q in build(by, masks, describe):
        for table, pair in zip(values, (p, q), strict=True):
            if covered(pair, masks):
                table[GROUP[pair.c.tag]].append(discrepancy(pair))
    return [
        (
            sum(map(len, d.values())),
            len(d),
            mean(mean(z) for z in d.values()) / (60 * MS) if d else None,
            sum(sum(z) < 0 for z in d.values()),
        )
        for d in values
    ]


def chunk(batch, root):
    by, masks = scenes(read(root)[0]), wear()
    assert not any(v.role == 1 and v.focal is not True for seq in by.values() for v in seq)
    describe = helper(pressure(root), masks)
    out = []
    for i in batch:
        for w in (0, 200, 1000):
            out.append((w, i, summarize(shifted(by, i, w), masks, describe)))
    return out


def run(root, out, jobs):
    data = defaultdict(list)
    calls, broken = read(root)
    flags, _, meta = flag_table(root, calls, broken)
    by, masks = scenes(calls), wear()
    signals = pressure(root)
    central(by, masks, signals, flags, meta, data)
    actual = summarize(by, masks, helper(signals, masks))
    print("observed", actual, flush=True)
    del signals
    for name in ("usual_cases", "usual"):
        write(out, name, data[name])
    with cf.ProcessPoolExecutor(max_workers=jobs) as pool:
        trials = sorted(
            item
            for xs in pool.map(
                partial(chunk, root=root), (range(j, 1999, jobs) for j in range(jobs))
            )
            for item in xs
        )
    for w in (0, 200, 1000):
        for index, label in enumerate(("primary", "symmetric")):
            n, g, avg, neg = actual[index]
            for restricted in (0, 1):
                subset = [
                    result[index]
                    for width, i, result in trials
                    if w == width
                    and result[index][1]
                    and (not restricted or result[index][0] >= 48 and result[index][1] >= 8)
                ]
                vals = [s for _, _, s, _ in subset]
                cutoff = neg / g if g else 1
                q = np.quantile(vals, [0.025, 0.50, 0.975]) if vals else [None] * 3
                data["usual_shifts"].append(
                    dict(
                        width=w,
                        method=label,
                        min_48_8=restricted,
                        obs_n=n,
                        obs_groups=g,
                        obs_neg=neg,
                        observed=avg,
                        n=len(vals),
                        mean_n=mean(z[0] for z in subset) if subset else None,
                        low=q[0],
                        median=q[1],
                        high=q[2],
                        as_low=sum(x <= avg for x in vals),
                        all_neg=sum(m >= 8 and v == m for _, m, s, v in subset),
                        fraction=sum(v / m >= cutoff for _, m, s, v in subset),
                        joint=sum(s <= avg and v / m >= cutoff for _, m, s, v in subset),
                        joint_eight=sum(s <= avg and m >= 8 and v == m for _, m, s, v in subset),
                    )
                )
    write(out, "usual_shifts", data["usual_shifts"])


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    cmd.add_argument("--jobs", type=int, default=3)
    args = cmd.parse_args()
    run(args.data, args.out, args.jobs)
