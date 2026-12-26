"""Click-count paths beyond the first mark, with scene-shift calibration."""

import argparse
from collections import defaultdict
import concurrent.futures as cf
from functools import partial
from itertools import combinations, zip_longest
from pathlib import Path
from statistics import mean

import numpy as np

from archive import sheets, scene_set
from context import pressure, flag_table, context, similar_gaps
from pending import TAGS, GROUP, S, MS, panel, read, scenes, summary, wear, write
from replay import shift_world, rebuild


def relative(x, k, u):
    t = x.marks[k - 1] + u
    return tuple(v - t for v in x.marks[k:] if v <= t + S)


def distance(left, right, start=100 * MS, end=S):
    def clamp(t):
        return min(end, max(start, t))

    return sum(abs(clamp(a) - clamp(b)) for a, b in zip_longest(left, right, fillvalue=end))


def compare(values, d):
    count = len(values) - 1
    ref = count * (count - 1) // 2
    observed = sum(d(values[0], x) for x in values[1:]) * (60 // count)
    ordinary = sum(d(a, b) for a, b in combinations(values[1:], 2)) * (60 // ref)
    return observed, ordinary


def legal(p, bounds):
    return p.controls and all(v.marks[p.k - 1] + p.u + S <= bounds[1] for v in (p.c, *p.controls))


def vector(x, k, u, others):
    t = x.marks[k - 1] + u
    path = relative(x, k, u)
    result = {"delay_area": -sum(S - max(100 * MS, v) for v in path)}
    for j in (1, 2, 3):
        result[f"time_{j}"] = max(100 * MS, path[j - 1]) if len(path) >= j else S
        if j > 1:
            result[f"reach_{j}"] = int(len(path) >= j) * MS
    for limit in (100, 400, 700, 1000):
        n = sum(t <= limit * MS for t in path)
        result[f"n_{limit}"] = n * MS
        result[f"pending_{limit}"] = int(n == 0) * MS
    result["role_n"] = MS * sum(
        1
        for y in others
        if y.focal == x.focal and y.role == x.role
        for v in y.marks
        if t < v <= t + S
    )
    return result


def measures(p, seq):
    rows = (p.c, *p.controls)
    if len(rows) >= 3:
        paths = [relative(x, p.k, p.u) for x in rows]
        prior = [tuple(b - a for a, b in zip(x.marks, x.marks[1 : p.k])) for x in rows]
        yield "excess", compare(paths, distance)
        yield "initial", compare(paths, lambda a, b: distance(a, b, 0, 100 * MS))
        yield (
            "prefix",
            compare(prior, lambda a, b: sum(abs(u - v) for u, v in zip(a, b, strict=True))),
        )
    metrics = [vector(x, p.k, p.u, seq) for x in rows]
    for label, v in metrics[0].items():
        yield label, (60 * v, (60 // len(p.controls)) * sum(x[label] for x in metrics[1:]))


def report(name, pairs, by, masks, groups, data):
    results = defaultdict(lambda: defaultdict(list))
    for p in pairs:
        if not legal(p, masks[p.c.tag]):
            continue
        row = dict(
            panel=name,
            tag=p.c.tag,
            C=p.c.line,
            B=p.b.line,
            k=p.k,
            n=len(p.controls),
            excess=None,
            initial=None,
            prefix=None,
        )
        for label, (observed, reference) in measures(p, by[p.c.scene]):
            results[label][groups[p.c.tag]].append((observed, reference))
            row[label] = (observed - reference) / (60 * MS)
        if name in ("main", "may", "history", "joint", "k1"):
            data["later_cases"].append(row)
    for label, values in results.items():
        by_group = {g: [a - b for a, b in seq] for g, seq in values.items()}
        s = summary(by_group, threshold=40)
        if label != "excess" or name != "main":
            s["verdict"] = "descriptive"
        arms = [
            mean(mean(v[j] for v in seq) for seq in values.values()) / (60 * MS) for j in (0, 1)
        ]
        data["later"].append(
            dict(panel=name, measure=label, observed=arms[0], comparison=arms[1], **s)
        )


def insert(pairs, method):
    changes = {}
    for p in pairs:
        times = p.c.marks
        j = next((k for k, t in enumerate(times) if t >= p.b.start + 100 * MS), None)
        if j is None:
            continue
        if method == "erase":
            times = times[:j] + times[j + 1 :]
        elif method == "stop":
            times = times[:j]
        else:
            times = times[:j] + tuple(t + int(method) * MS for t in times[j:])
        changes[p.c.line] = (
            None if len(times) < 3 and method == "stop" else p.c._replace(marks=times)
        )
    return changes


def eval_shape(pairs, masks):
    by = defaultdict(list)
    for p in pairs:
        if len(p.controls) < 2 or not legal(p, masks[p.c.tag]):
            continue
        d, r = compare([relative(x, p.k, p.u) for x in (p.c, *p.controls)], distance)
        by[GROUP[p.c.tag]].append(d - r)
    return summary(by, threshold=40)


def replay(i, by, masks):
    shifted = shift_world(by, i)
    raw = [p for p in panel(shifted, masks) if p.b.start + S <= masks[p.c.tag][1]]
    out = []
    for method in ("reference", "40", "80", "erase", "stop"):
        changes = insert(raw, method) if method != "reference" else {}
        new = panel(rebuild(shifted, changes), masks) if changes else raw
        stat = eval_shape(new, masks)
        out.append((method, len(changes), stat["cases"], stat["mean"], stat["verdict"]))
    return out


def calibrate(by, masks, data, jobs):
    actual = next(z for z in data["later"] if z["panel"] == "main" and z["measure"] == "excess")
    with cf.ProcessPoolExecutor(max_workers=jobs) as pool:
        worlds = list(pool.map(partial(replay, by=by, masks=masks), range(999), chunksize=10))
    ref = np.array([v[0][3] for v in worlds if v[0][3] is not None])
    cutoff = float(np.quantile(ref, 0.975))
    for rows in zip(*worlds, strict=True):
        values = [x[3] for x in rows if x[3] is not None]
        lo, med, hi = map(float, np.quantile(values, [0.025, 0.50, 0.975]))
        leads = [v for v in rows if v[4] == "lead"]
        data["later_shifts"].append(
            dict(
                method=rows[0][0],
                worlds=len(rows),
                scored=len(values),
                mean_changes=mean(v[1] for v in rows),
                mean_n=mean(v[2] for v in rows),
                low=lo,
                median=med,
                high=hi,
                as_high=sum(v >= actual["mean"] for v in values),
                leads=len(leads),
                over_both=sum(v[3] > cutoff for v in leads),
            )
        )
    if actual["verdict"] == "lead" and actual["mean"] <= cutoff:
        actual["verdict"] = "inconclusive"


def run(root, out, jobs):
    data = defaultdict(list)
    calls, broken = read(root)
    flags = flag_table(root, calls, broken)[0]
    bad = flags["review"] | flags["old"] | flags["ms2"]
    by, masks = scenes(calls), wear()
    rows = [p for p in panel(by, masks) if p.controls]
    ordered = {s: sorted(xs, key=lambda z: (z.start, z.line)) for s, xs in by.items()}
    signals = pressure(root)
    matched = [context(p, ordered[p.c.scene], signals, masks) for p in rows]
    del signals
    clean = [
        p
        for p in rows
        if not similar_gaps(p.c, p.b, 10)
        and not bad.intersection(x.line for x in (p.c, p.b, *p.controls))
    ]
    for name, pairs in [
        ("main", rows),
        ("history", matched),
        ("joint", clean),
        ("k1", panel(by, masks, ks=(1,))),
    ]:
        report(name, pairs, by, masks, GROUP, data)
    for k in (2, 3, 4):
        report(f"main_k{k}", [p for p in rows if p.k == k], by, masks, GROUP, data)
    for g in dict.fromkeys(GROUP[t] for t in TAGS):
        report(f"group_{g}", [p for p in rows if GROUP[p.c.tag] == g], by, masks, GROUP, data)
    may = {
        info["name"]: (xs, limits)
        for info, xs, limits in sheets(root, "S04")
        if info["panel"] == "core"
    }
    b2, m2 = scene_set(may, False)
    report("may", panel(b2, m2), b2, m2, {k: "May" for k in m2}, data)
    calibrate(by, masks, data, jobs)
    for key, rows in data.items():
        write(out, key, rows)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    cmd.add_argument("--jobs", type=int, default=3)
    args = cmd.parse_args()
    run(args.data, args.out, args.jobs)
