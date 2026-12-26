"""Third tag's next feeding-buzz onset conditional on two observed donor trains."""

import sys
import io
import csv
import zipfile
from decimal import Decimal
from collections import Counter
from itertools import product, combinations
from pathlib import Path
import numpy as np
from common import verified
from norway import read, PINS, ORIGIN, MIN


def load(root):
    f, h = PINS[2]
    with zipfile.ZipFile(verified(root / f, h)) as z:
        stream = io.StringIO(z.read("IsojunnoMiller_2018_btab.csv").decode())
    times = {key: [] for key in ORIGIN}
    for r in csv.DictReader(stream):
        k = r["ind"]
        if k in times:
            a = (Decimal(r["sfromtot"]) + ORIGIN[k]) * 10
            b = a + 10 * Decimal(r["duration"])
            assert abs(a - round(a)) < 0.00001 and abs(b - round(b)) < 0.00001
            times[k].append((round(a), round(b)))
    return {k: np.array(sorted(q)) for k, q in times.items()}


def support(tr, events):
    bad = []
    lo, hi = [], []
    for k, (ticks, flags, _) in tr.items():
        valid = np.isfinite(flags)
        z = (
            ticks[valid]
            - int(np.datetime64("2005-07-18T00:00:00", "s").astype(int)) * 10
        )
        assert np.all(np.diff(z) == MIN)
        lo.append(z[0] + MIN)
        hi.append(z[-1])
        starts = events[k][:, 0]
        for t, flag in zip(z, flags[valid]):
            n = np.sum((t <= starts) & (starts < t + MIN))
            if bool(n) != bool(flag):
                bad.append((t, t + MIN))
                print(
                    "minute mismatch",
                    k,
                    "flag",
                    int(flag),
                    "nearest onset seconds relative to bin",
                    ((starts[np.argmin(abs(starts - t - MIN / 2))] - t) / 10),
                )
    return max(lo), min(hi), bad


def find(events, limits, shift=0, receiver=0, strict=False, trim=False, disjoint=False):
    lo, hi, bad = limits
    count = Counter()
    pairs = []
    for a, b in combinations(sorted(events), 2):
        c = next(k for k in events if k not in (a, b))
        for i, (x, e) in enumerate(events[a]):
            for j, (y, f) in enumerate(events[b]):
                if min(x, y - 20) < lo or max(e, f + 20) > hi:
                    continue
                g = [min(e, f + d) - max(x, y + d) for d in (-20, 0, 20)]
                if min(g) >= 10:
                    kind = "overlap"
                elif -100 <= g[1] <= 0 and (not strict or max(g) <= 0):
                    kind = "near"
                else:
                    continue
                start = min(x, y + shift)
                end = max(e, f + shift)
                if trim and any(
                    start - 300 < r + 600 and end + 300 > lft - 600 for lft, r in bad
                ):
                    continue
                pairs.append((end, start, a, i, b, j, c, kind))
    used = set()
    last = {}
    scored = []
    for end, start, a, i, b, j, c, kind in sorted(pairs):
        q = events[c] + receiver
        if disjoint and (
            (a, i) in used or (b, j) in used or end - last.get(c, 0) < 300
        ):
            continue
        used.update([(a, i), (b, j)])
        last[c] = end
        if np.any((q[:, 0] <= end) & (q[:, 1] >= end)):
            count[kind, "underway"] += 1
            continue
        if np.any((end < q[:, 0]) & (q[:, 0] <= end + 20)):
            count[kind, "guard"] += 1
            continue
        post = np.any((end + 20 < q[:, 0]) & (q[:, 0] <= end + 300))
        pre = np.any((start - 300 < q[:, 0]) & (q[:, 0] <= start - 20))
        scored.append((kind, c, int(post), int(pre)))
    return scored, count


def show(label, rows, excluded, detail=False):
    print(label, "excluded", dict(excluded))
    for k in ["overlap", "near"]:
        sub = [r for r in rows if r[0] == k]
        print(k, "n,post,pre", len(sub), sum(r[2] for r in sub), sum(r[3] for r in sub))
        if detail:
            for c in sorted(ORIGIN):
                q = [r for r in sub if r[1] == c]
                print(c, len(q), sum(r[2] for r in q), sum(r[3] for r in q))


def independent(events, limits):
    lo, hi, _ = limits
    result = []
    for c in sorted(ORIGIN):
        a, b = sorted(set(ORIGIN) - {c})
        x = events[a] / 10
        y = events[b] / 10
        front = np.maximum(x[:, None, 0], y[None, :, 0])
        back = np.minimum(x[:, None, 1], y[None, :, 1])
        keep = (np.minimum(x[:, None, 0], y[None, :, 0] - 2) >= lo / 10) & (
            np.maximum(x[:, None, 1], y[None, :, 1] + 2) <= hi / 10
        )
        for i, j in zip(*np.where(keep & (back - front >= -10 - 1e-8))):
            if back[i, j] <= front[i, j]:
                kind = "near"
            elif (
                x[i, 1] - x[i, 0] >= 0.99999
                and y[j, 1] - y[j, 0] >= 0.99999
                and min(x[i, 1] - y[j, 0], y[j, 1] - x[i, 0]) >= 2.99999
            ):
                kind = "overlap"
            else:
                continue
            end = round(max(x[i, 1], y[j, 1]) * 10)
            start = round(min(x[i, 0], y[j, 0]) * 10)
            if any(u <= end + 20 and v >= end for u, v in events[c]):
                continue
            hits = []
            for t in (end + 20, start - 300):
                hits.append(
                    int(
                        np.searchsorted(events[c][:, 0], t + 280, "right")
                        > np.searchsorted(events[c][:, 0], t, "right")
                    )
                )
            result.append((kind, c, *hits))
    return sorted(result)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    q = load(root)
    limits = support(read(root, 0), q)
    primary, exc = find(q, limits)
    show("primary", primary, exc, True)
    assert sorted(primary) == independent(q, limits)
    print("Independent event check passed")
    for kw in ("trim", "disjoint", "strict"):
        show(kw, *find(q, limits, **{kw: True}))
    for shift, recv in product([-20, 0, 20], repeat=2):
        show(
            f"strict clock {(shift / 10, recv / 10)}",
            *find(q, limits, shift, recv, True),
        )
