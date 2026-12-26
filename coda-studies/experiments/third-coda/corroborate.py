"""Cross-pair and S28V checks, restricted to development recordings."""

from collections import Counter
from functools import cache
from itertools import combinations, product

import numpy as np

from records import MS, S
from windows import arm


def repeat(x, y, ms):
    return x.n == y.n and all(
        abs((a - x.t) - (b - y.t)) <= ms * MS for a, b in zip(x.clicks, y.clicks)
    )


def cross(out, panels):
    for name, (pool, trios, _) in sorted(panels.items()):
        other = name[:6] + ("34" if name.endswith("12") else "12")
        if other not in panels:
            continue
        candidates = panels[other][0]
        for ms in [2, 10]:
            hits = {x: [y for y in candidates if repeat(x, y, ms)] for x in pool}
            counts = Counter()
            for a, b, c in trios:
                yes = [
                    (x, y)
                    for x, y in product(hits[a], hits[b])
                    if x.who != y.who
                    and abs((x.t - a.t) - (y.t - b.t)) <= 50 * MS
                    and arm(x, y) == "near"
                ]
                counts["A"] += bool(hits[a])
                counts["B"] += bool(hits[b])
                counts["C"] += bool(hits[c])
                counts["shape"] += bool(hits[a] and hits[b])
                counts["pair"] += bool(yes)
                counts["three"] += any(
                    z.who not in (x.who, y.who)
                    and x.t - 30 * S <= z.t < x.t
                    and abs((z.t - c.t) - (x.t - a.t)) <= 250 * MS
                    for x, y in yes
                    for z in hits[c]
                )
            cols = "A B C shape pair three"
            out.put(
                "cross_pair",
                "origin tolerance_ms short repeated trios " + cols,
                name,
                ms,
                len(pool),
                sum(bool(v) for v in hits.values()),
                len(trios),
                *(counts[k] for k in cols.split()),
            )


@cache
def identities(book):
    from openpyxl import load_workbook

    out = {"90036": [], "90040": []}
    f = load_workbook(book, read_only=True)
    records = f["FULL"].iter_rows(values_only=True)
    header = list(next(records))
    r, n, g = [header.index(k) for k in ("REC", "NumClicks", "ICI1")]
    for x in records:
        if str(x[r]) in out and int(x[n]) >= 5:
            out[str(x[r])].append([float(y) for y in x[g : g + int(x[n]) - 1]])
    f.close()
    return out


def places(gaps, t, tol):
    # Vectorized, independent implementation of maxim-k's #2823 placement.
    ids = np.arange(len(t))
    clock = t.copy()
    matches = [ids]
    for gap in gaps:
        clock = clock + gap
        j = t.searchsorted(clock - tol)
        good = (j < len(t)) & (t[j.clip(max=len(t) - 1)] <= clock + tol)
        matches = [a[good] for a in matches] + [j[good]]
        clock = clock[good]
        if not len(clock):
            return []
    out = []
    for found in zip(*matches):
        if not out or t[found[0]] - t[out[-1][0]] > 0.01:
            out.append(found)
    return out


def locate(all_rows, codas, details=None):
    ticks = sorted((t / S, x.who) for x in all_rows for t in x.clicks)
    times = np.array([v[0] for v in ticks])
    anchors = []
    for j, g in enumerate(codas):
        fits = places(g, times, 0.0005)
        if len(fits) == 1:
            t = times[fits[0][0]]
            prev = [seq for seq in anchors if times[seq[-1][1][0]] <= t + 20]
            anchors.append(max(prev, key=len, default=[]) + [(j, fits[0])])
    chain = dict(max(anchors, key=len, default=[]))
    keep = chain.copy()
    for j, g in enumerate(codas):
        if j in chain or not chain:
            continue
        low = max((k for k in chain if k < j), default=None)
        high = min((k for k in chain if k > j), default=None)
        lo = times[chain[low][0]] - 20 if low is not None else -np.inf
        hi = times[chain[high][0]] + 20 if high is not None else np.inf
        ok = [x for x in places(g, times, 0.001) if lo <= times[x[0]] <= hi]
        if len(ok) == 1:
            keep[j] = ok[0]
    held = 0
    table = []
    for j, inds in sorted(keep.items()):
        t, s = ticks[inds[0]]
        majority, n = Counter(ticks[i][1] for i in inds).most_common(1)[0]
        if majority == s and n >= 0.75 * len(inds):
            held += not any(
                who == s and t - start < 0.3
                for start, who in ticks[max(0, times.searchsorted(t - 0.3) - 1) : inds[0]]
            )
        table.append((t, np.r_[0, np.cumsum(codas[j])]))
        if details is not None:
            details[j] = (t, table[-1][1], [ticks[i] for i in inds], n >= 0.75 * len(inds))
    return table, held


def manual(out, panels, book):
    annotations = identities(book)
    for name, (pool, trios, all_rows) in sorted(panels.items()):
        if name[:5] not in annotations:
            continue
        codas = annotations[name[:5]]
        placed, held = locate(all_rows, codas)
        rows = sorted(placed, key=lambda z: z[0])
        mark_pairs = sum(
            0 < b - a < 0.15 and min(a + x[-1], b + y[-1]) - b >= 0.1
            for (a, x), (b, y) in combinations(rows, 2)
        )
        nstart = nshape = 0
        for t, dt in rows:
            at = [v for v in pool if abs(v.t / S - t) <= 0.05]
            nstart += bool(at)
            nshape += any(
                v.n == len(dt)
                and all(abs((b - v.t) / S - h) <= 0.002 for b, h in zip(v.clicks, dt))
                for v in at
            )
        out.put(
            "manual",
            "tape_pair annotated placed retained short_start short_shape near_annotated_pairs",
            name,
            len(codas),
            len(rows),
            held,
            nstart,
            nshape,
            mark_pairs,
        )
        for shift in [0, -5, -2, -1, 1, 2, 5]:
            n = Counter()
            for trio in trios:
                a, b, c = (
                    [i for i, (t, _) in enumerate(rows) if abs(t + shift - v.t / S) <= 0.05]
                    for v in trio
                )
                n["A"] += bool(a)
                n["B"] += bool(b)
                n["prior"] += bool(c)
                n["both"] += any(i != j for i, j in product(a, b))
                n["all"] += any(len(set(z)) == 3 for z in product(a, b, c))
            cols = "A B prior both all"
            out.put(
                "annotations",
                "tape_pair shift_s trios " + cols,
                name,
                shift,
                len(trios),
                *(n[k] for k in cols.split()),
            )
