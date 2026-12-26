"""One opportunity per wearer call. See within.md for the plan."""

import sys
from bisect import bisect_right
from collections import Counter
from math import cos, log, pi, sin
from pathlib import Path

import numpy as np
from forecast import boot
from records import PANELS, S, read


def select(b, others, guard):
    for i, t in enumerate(b[1:4], 1):
        choices = []
        for a in others:
            if a.t > t:
                break
            j = bisect_right(a.clicks, t) - 1
            if j < 1:
                continue
            u = a.clicks[j]
            if u > b[0] and guard < t - u <= u - a.clicks[j - 1] <= 500000:
                choices.append((-u, a.line, i, a))
        if choices:
            return min(choices)[2:]


def verify(b, marks, guard):
    for i, t in enumerate(b[1:4], 1):
        for u, _, prev, end, a in marks:
            if u <= b[0] or u < t - 500000:
                break
            if t < end and u + guard < t <= 2 * u - prev and u - prev <= 500000:
                return i, a


def features(b, i, a, prev):
    t = b[i]
    prefix = a[: bisect_right(a, t)]
    period = prefix[-1] - prefix[-2]
    age = t - prefix[-1]
    gaps = [b[k] - b[k - 1] for k in range(1, i + 1)]
    last = gaps[-1]
    missing = len(prev) <= i + 1 or prev[i + 1] > t
    prior = last if missing else prev[i + 1] - prev[i]
    x = [int(i == k) for k in (1, 2, 3)]
    x += [log(g / S) for g in [gaps[0]] * (3 - i) + gaps]
    x += [
        log(period / S),
        min(5, len(prefix)),
        log(prior / S),
        missing,
        age * 2 > period,
    ]
    phi = 2 * pi * age / period
    future = 2 * pi * (age + last) / period
    return x, [sin(phi), cos(phi), sin(future), cos(future)], log(prior / last)


def collect(inp, bad, guard):
    rows = []
    counts = Counter()
    for calls, _, _ in inp.values():
        others = [a for a in calls if not a.b and a not in bad]
        # Independent check using the time ranges when each A mark is latest.
        marks = sorted(
            (
                (u, a.line, a.clicks[j - 1], (a.clicks + (10**16,))[j + 1], a)
                for a in others
                for j, u in enumerate(a.clicks)
                if j
            ),
            key=lambda z: (-z[0], z[1]),
        )
        prev = ()
        for c in calls:
            if not c.b or c in bad:
                continue
            b = c.clicks
            d = c.tag[:3]
            counts[d, "B"] += 1
            r = select(b, others, guard)
            assert r == verify(b, marks, guard)
            if r:
                i, a = r
                t = b[i]
                counts[d, "selected"] += 1
                f = features(b, i, a.clicks, prev)
                assert f == features(
                    b[: i + 1],
                    i,
                    tuple(u for u in a.clicks if u <= t),
                    tuple(u for u in prev if u <= t),
                )
                if i + 1 < len(b):
                    rows.append((d, *f, log((b[i + 1] - t) / (t - b[i - 1]))))
                else:
                    counts[d, "unknown"] += 1
            prev = b
    for panel in PANELS:
        print(
            "guard",
            guard,
            panel[0],
            "wearer, selected, unknown",
            [sum(counts[d, k] for d in panel) for k in ("B", "selected", "unknown")],
        )
    return tuple(map(np.asarray, zip(*rows)))


def score(d, x, phase, prior, y, artificial=False):
    if artificial:
        y = y + 0.1 * phase[:, 0]
    train = np.isin(d, PANELS[0])

    def fit(a):
        sd = a[train].std(0)
        z = (a - a[train].mean(0)) / np.where(sd > 1e-10, sd, 1)
        m = y[train].mean()
        w = np.linalg.solve(
            z[train].T @ z[train] + 10 * np.eye(z.shape[1]), z[train].T @ (y[train] - m)
        )
        return m + z @ w

    err = abs(np.c_[y * 0, prior, fit(x), fit(np.c_[x, phase])] - y[:, None])
    for panel in PANELS:
        vals = []
        for day in panel:
            mask = d == day
            if mask.any():
                vals.append(err[mask].mean(0))
                if not artificial:
                    print("day", day, mask.sum(), vals[-1].round(5).tolist())
        if len(vals) < 2:
            print("too few dates", panel[0])
            continue
        v = np.array(vals)
        m = v.mean(0)
        o = v.sum(0) - v
        omit = 100 * (1 - o[:, 3] / o[:, 2])
        print(
            "injected" if artificial else "observed",
            panel[0],
            "n,dates",
            np.isin(d, panel).sum(),
            len(v),
            "last,prior,base,phase",
            m.round(6).tolist(),
            "gain %",
            round(float(100 * (1 - m[3] / m[2])), 4),
            "wins",
            sum(v[:, 3] < v[:, 2]),
            "omit %",
            np.round([omit.min(), omit.max()], 4).tolist(),
            "bootstrap absolute gain",
            boot(v[:, 2] - v[:, 3]) if len(v) > 2 else "-",
        )


if __name__ == "__main__":
    series, bad, inp = read(Path(sys.argv[1]))
    for guard in (2000, 10000):
        data = collect(inp, bad, guard)
        score(*data)
        score(*data, artificial=True)
