"""Bounds on the first possible use of two partial trains within another one."""

import argparse
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
from statistics import median

from clock import LATENCIES, extra, span
from context import pressure, level
from credit import earlier_version, link
from flags import contact
from pending import TAGS, MS, S, MAIN, MAIN_SHA, read, records, scenes, wear, write

EXAMPLES = [(478, 479, 477), (1173, 1174, 1175)]
FEATURES = ("onset", "interval", "two_intervals", "all")
KINDS = ("sure", "possible", "both_new", "both_possible")
MIN = -1e30


def triples(by, masks):
    for (tag, _, _), seq in by.items():
        low, high = masks[tag]
        legal = [x for x in seq if x.start >= low and x.marks[-1] <= high]
        entrants = sorted(
            (x for x in legal if x.focal is False and x.role > 0), key=lambda x: (x.start, x.line)
        )
        for a, b in combinations(entrants, 2):
            if a.role == b.role or b.start - a.start >= 150 * MS:
                continue
            for c in legal:
                if c.focal and max(c.start, b.start) - min(c.start, a.start) <= 2 * S:
                    yield a, b, c


def readings(x, marked):
    removable = sorted(marked.get(x.line, ()))
    for i in range(min(len(removable), len(x.marks) - 3) + 1):
        for omit in combinations(removable, i):
            yield x._replace(marks=tuple(t for j, t in enumerate(x.marks, 1) if j not in omit))


def evaluator(tag, signals):
    @lru_cache(maxsize=None)
    def one(t, u):
        return span(tag, t, u, signals)

    def complete(x, j, t):
        vals = [one(q, t) for q in x.marks[:j]]
        return tuple(min(u[i] for u in vals) for i in (0, 1))

    def windows(a, b, c, feature):
        j = FEATURES.index(feature) + 1 if feature != "all" else None
        if j and min(len(a.marks), len(b.marks)) < j:
            return []
        rows = []
        for t in c.marks:
            x, y = complete(a, j, t), complete(b, j, t)
            rows.append((min(x[0], y[0]), min(x[1], y[1]), max(x[0], y[0]), max(x[1], y[1])))
        return rows

    return windows


def limits(w, steps, first=False):
    # lo, hi refer to the later completion. early_lo and early_hi
    # refer to the earlier completion. A negative lead means after C.
    out = [(MIN, None)] * 4
    for j in range(min(1 if first else len(w), len(w) - steps)):
        lo, hi, early_lo, early_hi = w[j]
        later_low, later_high = w[j + steps][:2]
        for k, (time, result) in enumerate(
            ((hi, later_low), (lo, later_high), (early_hi, later_low), (early_lo, later_high))
        ):
            if time < 0 and result > out[k][0]:
                out[k] = (result, j + 1)
    return out


def opt(value):
    return value if value != MIN else None


def analyze(abc, signals, near, shared, broken):
    a, b, c = abc
    view = "primary" if c.tag in TAGS else "alternate"
    abc_sets = list(product(*(tuple(readings(x, near)) for x in abc)))
    kept = sum(abs(y.start - x.start) < 150 * MS for x, y, z in abc_sets)
    all_marks = [t for x in abc for t in x.marks]
    has_depth = view == "primary" and all(level(signals, c.tag, t) is not None for t in all_marks)
    spec = dict(
        view=view,
        tag=c.tag,
        A=a.line,
        B=b.line,
        C=c.line,
        ab_ms=(b.start - a.start) / MS,
        cb_ms=(c.start - b.start) / MS,
        shared=int(any(x.line in shared for x in abc)),
        readings=len(abc_sets),
        near_readings=kept,
        depth=int(has_depth),
    )
    yield "joint_triples", spec
    for path in ("direct", "surface"):
        if path == "surface" and not has_depth:
            continue
        ev = evaluator(c.tag, signals if path == "surface" else None)
        for f in FEATURES:
            if f == "all" and any(v.line in broken for v in abc):
                continue
            original = ev(a, b, c, f)
            variants = [ev(*item, f) for item in abc_sets]
            for steps, where in [(1, "any"), (1, "first"), (2, "any")]:
                detail = dict(**spec, path=path, feature=f, steps=steps, where=where)
                for k in range(2):
                    detail[f"C{k + 1}_lo"] = original[k][0] if k < len(original) else None
                    detail[f"C{k + 1}_hi"] = original[k][1] if k < len(original) else None
                scores = limits(original, steps, where == "first")
                table = [limits(w, steps, where == "first") for w in variants]
                for i, label in enumerate(KINDS):
                    detail[label] = opt(scores[i][0])
                    detail[label + "_k"] = scores[i][1]
                    reduction = min if i in (0, 2) else max
                    detail[label + "_edits"] = opt(
                        reduction((row[i][0] for row in table), default=MIN)
                    )
                yield "joint_margins", detail


def aggregate(records):
    by = defaultdict(list)
    for r in records:
        by[r["view"], r["path"], r["feature"], r["steps"], r["where"]].append(r)
    for (view, path, feat, k, window), rows in sorted(by.items()):
        for screen in ("original", "clean", "edits"):
            keep = rows
            if screen == "clean":
                keep = [r for r in rows if not r["shared"]]
            elif screen == "edits":
                keep = [r for r in rows if r["readings"]]
            for t in LATENCIES:
                spec = dict(
                    view=view,
                    path=path,
                    feature=feat,
                    steps=k,
                    where=window,
                    screen=screen,
                    ms=t,
                    n=len(keep),
                    dates=len({v["tag"][:3] for v in keep}),
                )
                for label in KINDS:
                    col = label + ("_edits" if screen == "edits" else "")
                    spec[label] = sum(r[col] is not None and r[col] >= t for r in keep)
                yield spec


def examples(root, calls, signals, data):
    r = {x.line: x for x in calls}
    raw = dict(enumerate(records(root / MAIN, MAIN_SHA), 2))
    old = list(earlier_version(root))
    for ids in EXAMPLES:
        a, b, c = [r[i] for i in ids]
        for i in ids:
            row = r[i]
            z = link(row, old)
            vals = [float(raw[i].get("IPI" + str(k)) or 0.0) for k in range(1, len(row.marks) + 1)]
            vals = [v for v in vals if v > 0]
            t = row.marks[0]
            data["joint_sources"].append(
                dict(
                    line=i,
                    role=row.role,
                    n=len(row.marks),
                    s01=z[0],
                    agrees=z[1],
                    ipi_n=len(vals),
                    median=median(vals),
                    low=min(vals),
                    high=max(vals),
                    depth=level(signals, row.tag, t),
                )
            )
        for x, y in combinations([a, b, c], 2):
            for j, u in enumerate(x.marks, 1):
                for h, v in enumerate(y.marks, 1):
                    if abs(v - u) <= 10 * MS:
                        data["joint_credit"].append(
                            dict(X=x.line, click_x=j, Y=y.line, click_y=h, d_ms=(v - u) / MS)
                        )
            if len(x.marks) != len(y.marks):
                continue
            for u, v in [(x, y), (y, x)]:
                gaps = [(t - s) / MS for s, t in zip(u.marks, v.marks, strict=True)]
                floor = max(gaps) - 10
                cap = min(gaps) + 10
                surf = min(extra(level(signals, u.tag, t)) for t in u.marks)
                data["joint_path"].append(
                    dict(
                        X=u.line,
                        Y=v.line,
                        spread=max(gaps) - min(gaps),
                        floor=floor,
                        cap=cap,
                        surface_bound=surf,
                        fixed=int(max(0, floor) <= cap),
                        surface=int(max(0, floor) <= min(cap, surf)),
                    )
                )
    a, b, c = [r[i] for i in EXAMPLES[1]]
    for keep in (None, a.line, b.line, c.line):
        z = [
            x
            if keep is None or x.line == keep
            else x._replace(marks=x.marks[:j] + x.marks[j + 1 :])
            for x, j in zip((a, b, c), (3, 2, 2), strict=True)
        ]
        u, v, w = z
        ev = evaluator(c.tag, None)
        for feature in FEATURES:
            reading = ev(u, v, w, feature)
            data["joint_changes"].append(
                dict(
                    keep=keep,
                    feature=feature,
                    C_second_ms=(w.marks[2] - w.marks[1]) / MS,
                    C_third_ms=(w.marks[3] - w.marks[2]) / MS,
                    **{
                        f"C{k + 1}_{label}": reading[k][j]
                        for k in range(4)
                        for j, label in enumerate(("lo", "hi"))
                    },
                )
            )
    c = r[477]
    for x in calls:
        if (
            x.scene == c.scene
            and x.focal
            and c.start - 60 * S <= x.start <= c.start
            and len(x.marks) >= 18
        ):
            data["joint_history"].append(
                dict(
                    C=x.line,
                    n=len(x.marks),
                    g17=(x.marks[17] - x.marks[16]) / MS,
                    g18=(x.marks[18] - x.marks[17]) / MS if len(x.marks) > 18 else None,
                    penult=(x.marks[-2] - x.marks[-3]) / MS,
                    final=(x.marks[-1] - x.marks[-2]) / MS,
                )
            )


def run(root, out):
    calls, broken = read(root)
    near = contact(calls, 10)[1]
    shared = contact(calls, 2)[0]
    signals = pressure(root)
    data = defaultdict(list)
    for abc in triples(scenes(calls, None), wear()):
        for name, row in analyze(abc, signals, near, shared, broken):
            data[name].append(row)
    data["joint_summary"] = list(aggregate(data["joint_margins"]))
    examples(root, calls, signals, data)
    for name, rows in data.items():
        write(out, name, rows)
        print(name, len(rows))


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
