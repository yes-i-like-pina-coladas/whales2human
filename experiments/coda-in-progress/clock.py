"""Physical admissibility, deterministic laws, and prediction with guarded cutoffs."""

import argparse
from collections import defaultdict, Counter
from pathlib import Path
from statistics import mean

from context import pressure, level, flag_table, similar_gaps
from news import U, clip, forecast, gap, losses, select, history, compare as compare_news, median4
from pending import MS, GROUP, read, scenes, panel, wear, write

LATENCIES = (0, 50, 100, 150, 200)
SHIFTS = (20, 40, 80, 150)


def lead(received, target):
    d = (target - received) / MS
    ends = (d / 0.9999, d / 1.0001)
    return min(ends) - 15 - 30 / 1.435, max(ends) + 15 + 20 / 1.435


def extra(depth):
    return 2 * (max(0, depth) + 20) / 1.435


def span(tag, a, c, signals=None):
    lo, hi = lead(a, c)
    if signals is None:
        return lo, hi
    za, zc = level(signals, tag, a), level(signals, tag, c)
    if za is None or zc is None:
        return None, None
    return lo - extra(zc), hi + extra(za)


def bounds(p, signals):
    update = hasattr(p, "h_c")
    i, k = (1, 1) if update else (0, p.k)
    if len(p.b.marks) <= i:
        return (None,) * 4
    a = p.b.marks[i]
    earlier = span(p.c.tag, a, p.c.marks[k - 1], signals)
    later = span(p.c.tag, a, p.c.marks[k], signals) if k < len(p.c.marks) else (None, None)
    return (*earlier, *later)


def classify(p, lo, hi, r):
    k = p.k if hasattr(p, "k") else 1
    if len(p.c.marks) <= k:
        return "missing_next"
    if lo is None:
        return "unknown"
    if hi < r:
        return "too_early"
    return "enough" if lo >= r else "uncertain"


def qualifying(p, flags, ipi):
    involved = (
        p.involved if hasattr(p, "h_c") else {p.b.line, p.c.line, *(x.line for x in p.controls)}
    )
    clean = not (
        similar_gaps(p.c, p.b, 10) or (flags["ms2"] | flags["review"] | flags["old"]) & involved
    )
    apart = p.b.line in ipi and p.c.line in ipi and abs(ipi[p.c.line] - ipi[p.b.line]) >= 0.2
    return clean, apart


def law(seq, r, delta):
    # A true wait >= r but < r+delta violates a hard threshold law.
    ok = []
    for p, (a, b, lo, hi) in seq:
        if b is None or b >= 0 or lo is None or lo < r:
            continue
        if delta is not None and hi >= r + delta:
            continue
        slack = lo - r if delta is None else min(lo - r, r + delta - hi)
        ok.append((slack, p, lo, hi))
    out = dict(
        cases=len(ok),
        dates=len({p.c.tag for _, p, _, _ in ok}),
        groups=len({GROUP[p.c.tag] for _, p, _, _ in ok}),
    )
    if ok:
        margin, p, lo, hi = max(ok, key=lambda z: z[0])
        return dict(**out, C=p.c.line, B=p.b.line, low=lo, high=hi, slack=margin)
    return dict(**out, C=None, B=None, low=None, high=None, slack=None)


def profiles(pairs, updates, signals, flags, ipi, out):
    lead_rows, detail, errs, rules = [], [], [], []
    for name, pool in (("entry", pairs), ("news", updates)):
        for path, tracks in (("direct", None), ("surface", signals)):
            cases = [(p, bounds(p, tracks)) for p in pool]
            for p, (a, b, lo, hi) in cases:
                clean, apart = qualifying(p, flags, ipi)
                e = losses(forecast(p)) if name == "news" else None
                detail.append(
                    dict(
                        panel=name,
                        path=path,
                        C=p.c.line,
                        B=p.b.line,
                        k=p.k if name == "entry" else 1,
                        clean=int(clean),
                        apart=int(apart),
                        first_low=a,
                        first_high=b,
                        next_low=lo,
                        next_high=hi,
                        before_decision=int(p.through) if e else None,
                        savings_ms=(e[0] - e[1]) / U if e else None,
                    )
                )
            qual = {p.c.line: qualifying(p, flags, ipi) for p in pool}
            for restriction, keep in [
                ("all", lambda p: True),
                ("joint", lambda p: qual[p.c.line][0]),
                ("ipi", lambda p: qual[p.c.line][1]),
                ("both", lambda p: all(qual[p.c.line])),
            ]:
                seq = [(p, v) for p, v in cases if keep(p)]
                for r in LATENCIES:
                    cnt = Counter(classify(p, lo, hi, r) for p, (_, _, lo, hi) in seq)
                    lead_rows.append(
                        dict(
                            panel=name,
                            path=path,
                            subset=restriction,
                            r_ms=r,
                            n=len(seq),
                            after_prefix=sum(b is not None and b < 0 for p, (a, b, lo, hi) in seq),
                            after_prefix_and_enough=sum(
                                b is not None and b < 0 and lo is not None and lo >= r
                                for _, (a, b, lo, hi) in seq
                            ),
                            **{
                                k: cnt[k]
                                for k in (
                                    "missing_next",
                                    "unknown",
                                    "too_early",
                                    "uncertain",
                                    "enough",
                                )
                            },
                        )
                    )
                    if name == "entry":
                        for delta in (*SHIFTS, None):
                            rules.append(
                                dict(
                                    path=path,
                                    subset=restriction,
                                    r_ms=r,
                                    delay=delta or "stop",
                                    **law(seq, r, delta),
                                )
                            )
                    elif restriction == "all":
                        for status in ("too_early", "enough", "uncertain", "unknown"):
                            val = [
                                losses(forecast(p))
                                for p, (_, _, lo, hi) in seq
                                if p.through and classify(p, lo, hi, r) == status
                            ]
                            errs.append(
                                dict(
                                    path=path,
                                    r_ms=r,
                                    condition=status,
                                    n=len(val),
                                    win=sum(a > b for a, b, *_ in val),
                                    lose=sum(a < b for a, b, *_ in val),
                                    tie=sum(a == b for a, b, *_ in val),
                                    pooled=mean((a - b) / U for a, b, *_ in val) if val else None,
                                )
                            )
    for file, rows in [
        ("leads", lead_rows),
        ("margins", detail),
        ("vetoes", rules),
        ("news_time", errs),
    ]:
        write(out, file, rows)


def guarded(o, g):
    return forecast(o, guard=g)


def decoys(o):
    v = forecast(o)
    prev = [h for h in o.h_b if gap(h) > o.lag + 35 * MS]
    if not prev:
        return None
    h = clip(median4(o.h_b), 4 * o.lag + 35 * U, 4 * o.lag + 200 * U)
    old = [min(4 * gap(x), 4 * o.lag + 200 * U) - h for x in prev]

    def err(m, d):
        return abs(v.y - clip(m + d // 2)) / U

    vals = {}
    for title, m in [("median", v.m), ("last", v.last)]:
        vals[title + "_own"] = err(m, 0)
        vals[title + "_current"] = err(m, v.innovation)
        vals[title + "_recent"] = err(m, old[0])
        vals[title + "_decoy"] = mean(err(m, d) for d in old)
    return vals


def delayed(updates, flags, out):
    checks, prior = [], []
    for name, pool in (
        ("all", updates),
        ("no134", [o for o in updates if o.c.tag != "134a"]),
        ("no_overlap", [o for o in updates if not (flags["ms2"] | flags["review"]) & o.involved]),
    ):
        for g in (0, 36, 86, 136, 165):
            values = [guarded(o, g) for o in pool]
            checks.append(
                dict(
                    guard_ms=g,
                    informative=sum(v.innovation != 0 for v in values),
                    available=sum(o.through and gap(o.b) - o.lag <= (200 - g) * MS for o in pool),
                    **compare_news(name, values),
                )
            )
            if g == 0:
                checks.append(
                    dict(
                        guard_ms=0,
                        informative=sum(v.innovation != 0 for v in values),
                        available=sum(o.through for o in pool),
                        **compare_news(name + "_last", [v._replace(m=v.last) for v in values]),
                    )
                )
        rows = defaultdict(list)
        for o in pool:
            d = decoys(o)
            if d:
                rows[GROUP[o.c.tag]].append(d)
        keys = next(iter(rows.values()))[0]
        prior.append(
            dict(
                panel=name,
                cases=sum(map(len, rows.values())),
                groups=len(rows),
                **{k: mean(mean(v[k] for v in group) for group in rows.values()) for k in keys},
            )
        )
    write(out, "guard", checks)
    write(out, "decoys", prior)


def run(root, out):
    calls, broken = read(root)
    flags, ipi, _ = flag_table(root, calls, broken)
    by = scenes(calls)
    ps = [p for p in panel(by, wear()) if p.controls]
    os = [o for o in select(by, wear(), {}) if history(o) == "eligible"]
    profiles(ps, os, pressure(root), flags, ipi, out)
    delayed(os, flags, out)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
