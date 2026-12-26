"""Check local role continuity, same-row collisions, and sensitivity to a single reference."""

import argparse
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from statistics import median


from context import pressure, level
from direction import frame, detect, pairs, split
from pending import MS, S, read, scenes, records, MAIN, MAIN_SHA, write
from stereo import bank, FS

FOCUS = {23, 116}


def audit(seq, raw, all_marks, inclusive):
    tables = {}
    for name in ("strong", "early"):
        table = {}
        for x in seq:
            row = []
            for j, t in enumerate(x.marks):
                lo = bisect_left(all_marks, (t - 10 * MS,))
                hi = bisect_right(all_marks, (t + 10 * MS, float("inf")))
                near = any(c != x.line or inclusive and k != j for _, c, k in all_marks[lo:hi])
                row.append(
                    detect(
                        raw[x.line],
                        FS // 2 + frame(t - x.start),
                        near,
                        name == "early",
                    )
                )
            table[x.line] = row
        tables[name] = table
    return tables


def earlier(x, cutoff, seq, table):
    known = []
    for z in seq:
        if (
            z.role != x.role
            or z.focal != x.focal
            or z.scene != x.scene
            or not cutoff - 60 * S <= z.start < cutoff
        ):
            continue
        delays = [
            r.lag
            for t, r in zip(z.marks, table[z.line], strict=True)
            if t + 20 * MS < cutoff and r.lag is not None
        ]
        if len(delays) >= 3:
            known.append((-z.start, z.line, median(delays)))
    return sorted(known)[:3]


def classify(c, b, left, right):
    if not left or not right or any(v is None for v in c + b):
        return "missing", None, None
    x, y = median(left), median(right)
    diff = x - y
    advantage = [abs(t - y) - abs(t - x) for t in c] + [abs(t - x) - abs(t - y) for t in b]
    status = "ambiguous"
    if abs(diff) > 4:
        if min(advantage) > 0:
            status = "own"
        if max(advantage) < 0:
            status = "reverse"
    return status, diff, min(advantage)


def combine(a, b):
    if "missing" in (a[0], b[0]):
        return "missing"
    if a[0] == b[0] and a[1] * b[1] > 0:
        return a[0]
    return "ambiguous"


def preceding(c, b, k, j, seq, tables, limit):
    t = min(c.start, b.start)
    outcomes = []
    info = {}
    for name, table in tables.items():
        h, g = earlier(c, t, seq, table)[:limit], earlier(b, t, seq, table)[:limit]
        left = [v.lag for v in table[c.line][k - 1 : k + 1]]
        right = [v.lag for v in table[b.line][: j + 1]]
        if len(left) < 2 or len(right) < j + 1:
            left = [None]
        verdict = classify(left, right, [v[2] for v in h], [v[2] for v in g])
        outcomes.append(verdict)
        info[name + "_C"] = ",".join(str(z[1]) for z in h)
        info[name + "_B"] = ",".join(str(z[1]) for z in g)
        info[name + "_delta"] = verdict[1]
        info[name + "_margin"] = verdict[2]
    return dict(result=combine(*outcomes), **info)


def held(c, b, k, j, tables, omit=None, need=2):
    outcomes = []
    record = {}
    for name, table in tables.items():
        left, right = table[c.line], table[b.line]
        ca = [v.lag for v in left[k - 1 : k + 1]]
        ba = [v.lag for v in right[: j + 1]]
        h = [
            v.lag
            for r, v in enumerate(left, 1)
            if r not in (k, k + 1) and v.lag is not None and (c.line, r) != omit
        ]
        g = [
            v.lag
            for r, v in enumerate(right, 1)
            if r > j + 1 and v.lag is not None and (b.line, r) != omit
        ]
        verdict = (
            classify(ca, ba, h, g) if len(h) >= need and len(g) >= need else ("missing", None, None)
        )
        outcomes.append(verdict)
        record[name + "_C"] = len(h)
        record[name + "_B"] = len(g)
        record[name + "_delta"] = verdict[1]
        record[name + "_margin"] = verdict[2]
        record[name + "_each"] = int(
            bool(h and g and len(ca) == 2 and len(ba) == j + 1)
            and all(classify(ca, ba, [u], [v])[0] == "own" for u in h for v in g)
        )
    return dict(verdict=combine(*outcomes), **record)


def run(root, out):
    seq, raw, index = bank(root)
    calls = read(root)[0]
    by = scenes(calls)
    marks = sorted((t, x.line, k) for x in calls if x.tag == "061b" for k, t in enumerate(x.marks))
    rows = defaultdict(list)
    signals = pressure(root)
    meta = dict(enumerate(records(root / MAIN, MAIN_SHA), 2))
    controls = [
        (x, z)
        for x, z in combinations(sorted(seq, key=lambda x: (x.start, x.line)), 2)
        if x.scene == z.scene
        and z.start - x.start <= S
        and x.role > 0
        and z.role > 0
        and x.role != z.role
        and x.focal is not None
        and z.focal is not None
        and x.focal != z.focal
    ]
    for inclusive in (False, True):
        tables = audit(seq, raw, marks, inclusive)
        for name, table in tables.items():
            total = Counter(v.reason for values in table.values() for v in values)
            rows["source_vetoes"].append(
                dict(
                    internal=int(inclusive),
                    method=name,
                    **{
                        k: total[k]
                        for k in ("ok", "near", "earlier", "clip", "weak", "correlation")
                    },
                )
            )
        if inclusive:
            for n in (1, 3):
                pool = [preceding(c, b, 1, 1, seq, tables, n) for c, b in controls]
                counts = Counter(z["result"] for z in pool)
                rows["source_controls"].append(
                    dict(
                        prior=n,
                        n=len(controls),
                        **{s: counts[s] for s in ("own", "reverse", "missing", "ambiguous")},
                    )
                )
            for h in (2, 3):
                readings = [
                    tuple(split(tab[x.line], h) for tab in tables.values())
                    for x in seq
                    if len(x.marks) >= 2 * h
                ]
                rows["source_splits"].append(
                    dict(
                        block=h,
                        n=len(readings),
                        valid=sum(None not in z for z in readings),
                        alarms=sum(u == v and u not in (None, 0) for u, v in readings),
                    )
                )
        for kind, p, s in pairs(by, index):
            c, b = p.c, p.b
            k, j = (1, 1) if kind == "news" else (p.k, 0)
            spec = dict(panel=kind, C=c.line, B=b.line, internal=int(inclusive))
            rows["source_held"].append(dict(**spec, **held(c, b, k, j, tables)))
            if inclusive:
                for n in (1, 3):
                    rec = preceding(c, b, k, j, seq, tables, n)
                    rows["source_prior"].append(dict(**spec, n=n, **rec))
            if c.line not in FOCUS:
                continue
            for role, x in (("C", c), ("B", b)):
                for num, t in enumerate(x.marks, 1):
                    tested = (role == "C" and num in (k, k + 1)) or (role == "B" and num <= j + 1)
                    if not tested:
                        drop = (x.line, num)
                        rows["source_drops"].append(
                            dict(
                                **spec, line=x.line, click=num, **held(c, b, k, j, tables, drop, 1)
                            )
                        )
                    if inclusive:
                        nearest = min(abs(t - v) for v, line, i in marks if line != x.line)
                        a, r = tables["strong"][x.line][num - 1], tables["early"][x.line][num - 1]
                        j0 = FS // 2 + frame(t - x.start)
                        clipped = abs(raw[x.line][j0 - 240 : j0 + 241].astype(int)).max() >= 32767
                        rows["source_marks"].append(
                            dict(
                                line=x.line,
                                click=num,
                                held_out=int(tested),
                                strong_reason=a.reason,
                                strong_lag=a.lag,
                                early_reason=r.reason,
                                early_lag=r.lag,
                                level_m=level(signals, x.tag, t),
                                other_ms=nearest / MS,
                                clipped=int(clipped),
                                ipi=float(meta[x.line].get("IPI" + str(num)) or 0),
                            )
                        )
            rows["source_four"].append(dict(**spec, **held(c, b, 1, 1, tables)))
    for key, items in rows.items():
        write(out, key, items)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
