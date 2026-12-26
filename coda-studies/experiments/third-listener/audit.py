"""Rejoin the minute clocks and refit with different solvers. Check censoring windows."""

import sys
from pathlib import Path
from dataclasses import replace
from itertools import combinations
from collections import Counter
import numpy as np
from scipy.special import expit
from common import predict, fmt
from norway import read, cases, MIN
from events import load, support
from social import assess, read as mark_read, sensors, build


def minute_check(tracks, guard, trim):
    original = cases(tracks, guard, trim)
    saved = {(c, t): np.r_[x, j, f, y] for c, t, x, j, f, y in original}
    for c, (times, flags, depth) in tracks.items():
        if depth is None:
            continue
        for i in range(5, len(times) - 1):
            t = times[i]
            if (
                not np.isfinite(depth[i - 5 : i + 2]).all()
                or not np.isfinite(flags[i - 5 : i + 1]).all()
            ):
                continue
            sources = []
            for key, (other, buzz, _) in tracks.items():
                if key == c:
                    continue
                gap = t - (other + MIN)
                rows = np.where((gap >= guard * 10) & (gap < guard * 10 + 4 * MIN))[0]
                if len(rows) != 4 or not np.isfinite(buzz[rows]).all():
                    break
                if (
                    key == "sw19_255d"
                    and rows[-1] > np.flatnonzero(np.isfinite(buzz))[-1] - trim
                ):
                    break
                sources.append(buzz[rows])
            if len(sources) != 2:
                continue
            a, b = sources
            d = depth[i - 5 : i + 2]
            fields = np.r_[
                flags[i - 5 : i],
                d[5],
                np.diff(d)[4],
                d[5] - d[0],
                a + b,
                min(a[-1], b[-1]),
                flags[i],
                np.diff(d)[5],
            ]
            assert np.array_equal(fields, saved.pop((c, t)))
    assert not saved
    return original


def refit(train, test):
    train_n = len(train)
    c, t, x, j, f, y = map(np.asarray, zip(*(train + test)))
    for label, binary in [(f, True), (y, False)]:
        for inputs in [x[:, :-1], x, np.c_[x, j]]:
            train_x = inputs[:train_n]
            sd = train_x.std(0)
            use = sd > 1e-10
            a = np.c_[
                np.ones(len(inputs)), (inputs[:, use] - train_x.mean(0)[use]) / sd[use]
            ]
            z = a[:train_n]
            penalty = np.sqrt(10) * np.eye(z.shape[1])[1:]
            beta = np.zeros(z.shape[1])
            target = label[:train_n]
            for _ in range(100):
                eta = z @ beta
                mu = expit(eta) if binary else eta
                var = mu * (1 - mu) if binary else np.ones(len(z))
                w = np.sqrt(var)
                lhs = np.vstack((z * w[:, None], penalty))
                rhs = np.r_[w * eta + (target - mu) / w, np.zeros(len(beta) - 1)]
                sol = np.linalg.lstsq(lhs, rhs, rcond=None)[0]
                if np.max(abs(sol - beta)) < 1e-10:
                    break
                beta = sol
            q = a[train_n:] @ sol
            if binary:
                q = expit(q)
            p = predict(train_x, target, inputs[train_n:], binary)
            assert max(abs(p - q)) < 1e-6
    print("minute endpoints and fits passed", train_n, len(test))


def symmetric(events, limits):
    lo, hi, bad = limits
    for horizon in (15, 30, 60):
        for exclude in (False, True):
            stats = Counter()
            hits = set()
            for a, b in combinations(sorted(events), 2):
                c = next(k for k in events if k not in [a, b])
                s, e = events[c].T
                for x, r in events[a]:
                    for y, t in events[b]:
                        if min(x, y - 20) < lo or max(r, t + 20) > hi:
                            continue
                        gaps = [min(r, t + d) - max(x, y + d) for d in (-20, 0, 20)]
                        if min(gaps) >= 10:
                            k = 1
                        elif -100 <= gaps[1] <= 0:
                            k = 0
                        else:
                            continue
                        start = min(x, y)
                        end = max(r, t)
                        if exclude and (
                            np.any((e >= start - 20) & (s <= start))
                            or np.any((e >= end) & (s <= end + 20))
                        ):
                            continue
                        before = (s > start - 10 * horizon) & (s <= start - 20)
                        after = (s > end + 20) & (s <= end + 10 * horizon)
                        stats[k, "n"] += 1
                        stats[k, "pre"] += int(before.any())
                        stats[k, "post"] += int(after.any())
                        hits.update((c, u) for u in s[after])
            values = np.array(
                [[stats[k, "n"], stats[k, "pre"], stats[k, "post"]] for k in (1, 0)]
            )
            contrast = np.diff(values[:, 1:], axis=1).ravel() / values[:, 0]
            print(
                "horizon",
                horizon,
                "symmetric exclusion",
                exclude,
                "overlap,near n,pre,post",
                values.tolist(),
                "different post onsets",
                len(hits),
                "change gap pp",
                fmt((contrast[0] - contrast[1]) * 100),
            )


if __name__ == "__main__":
    root = Path(sys.argv[1])
    early, late = [read(root, k) for k in (0, 1)]
    for gap in (30, 90):
        train = minute_check(early, gap, 0)
        for trim in (0, 60):
            refit(train, minute_check(late, gap, trim))
    q = load(root)
    symmetric(q, support(early, q))
    rows = build(mark_read(root, 2), sensors(root))
    print("SYNTHETIC +5 m")
    assess([replace(r, y=r.y + 5 * r.j[0]) for r in rows], False, False)
