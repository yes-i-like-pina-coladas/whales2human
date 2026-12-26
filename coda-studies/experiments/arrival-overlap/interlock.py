"""One opposite start per wearer coda, exact local relative timing controls."""

from bisect import bisect_left
from collections import Counter, defaultdict
from itertools import product

import numpy as np
from forecast import boot
from records import PANELS, S, sound


def overlap(a, b):
    return min(a[-1], b[-1]) - max(a[0], b[0])


def fit(a, b, shared, guard=2000):
    if overlap(a, b) < 100000 or (
        not shared and any(abs(x - y) <= guard for x in a for y in b)
    ):
        return None
    vals = []
    for xs, ys in [(a, b), (b, a)]:
        for x in xs:
            j = bisect_left(ys, x)
            if 0 < j < len(ys) and ys[j] != x:
                left, right = ys[j - 1], ys[j]
                vals.append(2 * min(right - x, x - left) / (right - left))
    return sum(vals) / len(vals) if vals else 0.0


def compare(a, b, stop, width, shared, guard=2000):
    lag = a.t - b.t
    base = lag // width * width
    shifts = range((base - lag + 999) // 1000 * 1000, base + width - lag, 1000)
    vals = []
    for shift in shifts:
        if a.t + shift < 0 or a.end + shift >= stop:
            continue
        x = fit(tuple(u + shift for u in a.clicks), b.clicks, shared, guard)
        if x is not None:
            vals.append(x)
    return vals


def pairs(inputs, bad, width=100000, shared=False, guard=2000):
    results = []
    omitted = Counter()
    for view, (seq, stop, sensor) in inputs.items():
        group = [c for c in seq if c not in bad]
        own = [c for c in group if c.b]
        others = [c for c in group if not c.b and len(c.clicks) >= 3]
        for j, b in enumerate(own):
            if len(b.clicks) < 3:
                omitted["short B"] += 1
                continue
            options = [a for a in others if overlap(a.clicks, b.clicks) >= 100000]
            valid = [
                a for a in options if fit(a.clicks, b.clicks, shared, guard) is not None
            ]
            if not valid:
                omitted["collision only" if options else "no eligible overlap"] += 1
                continue
            a = min(valid, key=lambda a: (abs(a.t - b.t), a.line))
            vals = compare(a, b, stop, width, shared, guard)
            if len(vals) < 25:
                omitted["under 25 positions"] += 1
                continue
            actual = fit(a.clicks, b.clicks, shared, guard)
            ctrl = float(np.mean(vals))
            prior = min((b.t - own[j - 1].t) / S, 10) if j else 10
            bound = min(a.t, b.t)
            hist = [
                sum(bound - 8 * S < x.t < bound and x.b == flag for x in group)
                for flag in (1, 0)
            ]
            h = [
                prior,
                *hist,
                (a.end - a.t) / S,
                (b.end - b.t) / S,
                len(a.clicks),
                len(b.clicks),
                a.gaps[0] / S,
                b.gaps[0] / S,
                (a.t - b.t) / S,
                overlap(a.clicks, b.clicks) / S,
            ]
            y = None
            if j + 1 == len(own) or own[j + 1].t - b.t > 8 * S:
                omitted["no marked return by 8s"] += 1
            elif own[j + 1].t - max(a.end, b.end) < 200000:
                omitted["early return"] += 1
            else:
                y = (own[j + 1].t - b.t) / S
            results.append((b.tag[:3], a, b, actual, ctrl, len(vals), h, y))
    print("pairs", width, "shared", shared, "N", len(results), "omitted", dict(omitted))
    return results


def describe(rows, detail=False):
    delta = np.array([v[3] - v[4] for v in rows])
    days = np.array([v[0] for v in rows])
    for panel in PANELS:
        vals = []
        n = 0
        for day in panel:
            mask = days == day
            n += int(mask.sum())
            if mask.any():
                vals.append(float(np.mean(delta[mask])))
            if detail:
                print(
                    "fit",
                    day,
                    "n",
                    mask.sum(),
                    "above",
                    sum(delta[mask] > 0),
                    "delta",
                    round(vals[-1], 5) if mask.any() else "-",
                )
        if not len(vals):
            continue
        v = np.asarray(vals)
        signs = np.array(list(product([-1, 1], repeat=len(v))))
        tail = float(((signs @ v) >= v.sum() - 1e-10).mean())
        omit = (v.sum() - v) / (len(v) - 1) if len(v) > 1 else [np.nan]
        print(
            "gap fit",
            panel[0],
            "pairs",
            n,
            "days",
            len(vals),
            "mean",
            round(float(v.mean()), 6),
            "date tail",
            round(tail, 5),
            "bootstrap",
            boot(vals) if len(v) > 2 else "-",
            "omit",
            np.round([min(omit), max(omit)], 5).tolist(),
        )


def timing(rows, detail=False):
    good = [r for r in rows if r[-1] is not None]
    d = np.array([r[0] for r in good])
    x = np.array([r[6] for r in good])
    centred = np.array([r[3] - r[4] for r in good])
    y = np.log([r[7] for r in good])
    s = np.isin(d, PANELS[0])

    def pred(features):
        sd = features[s].std(axis=0)
        z = (features - features[s].mean(axis=0)) / np.where(sd > 1e-9, sd, 1)
        m = y[s].mean()
        theta = np.linalg.solve(
            z[s].T @ z[s] + 10 * np.eye(z.shape[1]), z[s].T @ (y[s] - m)
        )
        return m + z @ theta

    loss = np.abs(np.c_[np.log(x[:, 0]), pred(x), pred(np.c_[x, centred])] - y[:, None])
    for panel in PANELS:
        vals = []
        for day in panel:
            if (d == day).any():
                vals.append(loss[d == day].mean(axis=0))
                if detail:
                    print(
                        "returns",
                        day,
                        "n",
                        sum(d == day),
                        "errors",
                        vals[-1].round(5).tolist(),
                    )
        if not vals:
            continue
        v = np.array(vals)
        means = v.mean(axis=0)
        o = v.sum(axis=0) - v
        omit = 100 * (1 - o[:, 2] / o[:, 1]) if len(vals) > 1 else [np.nan]
        print(
            "timing",
            panel[0],
            "N",
            np.isin(d, panel).sum(),
            "days",
            len(v),
            "means",
            means.round(6).tolist(),
            "gain %",
            round(float(100 * (1 - means[2] / means[1])), 4),
            "omit %",
            np.round([min(omit), max(omit)], 4).tolist(),
            "bootstrap difference",
            boot(v[:, 1] - v[:, 2]) if len(vals) > 2 else "-",
        )


def wavecheck(rows, root):
    per_view = defaultdict(set)
    for day, a, b, *rest in rows:
        if day in PANELS[2]:
            per_view[b.view].update([a, b])
    results = defaultdict(Counter)
    for view, cs in sorted(per_view.items()):
        dif = np.abs(np.diff(sound(root, view)))
        for c in cs:
            score = results[c.tag[:3], int(c.b)]
            for t in c.clicks:
                i = round(t * 60000 / S)
                if i < 1620 or i + 1620 >= len(dif):
                    score["edge"] += 1
                    continue
                peaks = [
                    float(max(dif[i + k - 120 : i + k + 121])) for k in (-1500, 0, 1500)
                ]
                score["inside"] += 1
                score["larger"] += int(peaks[1] > max(peaks[0], peaks[2]))
    for k in sorted(results):
        print("wave check", k, dict(results[k]))
