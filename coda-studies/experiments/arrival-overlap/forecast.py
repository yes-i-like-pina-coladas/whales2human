"""Marked-start benchmark. No complete annotations or real-time labels are assumed."""

from bisect import bisect_right

import numpy as np
from records import PANELS, S
from scipy.optimize import minimize
from scipy.special import expit

STEP = 200000
MODELS = ["base", "opening", "older", "future", "third", "isolated"]


def count(seq, lo, hi):
    return bisect_right(seq, hi) - bisect_right(seq, lo)


def movement(sensor, t):
    if sensor is None:
        return [0, 0, 0, 0, 1]
    fs, p, pitch = sensor
    i = int((t - S) * fs // S)
    if i < 10 * fs or i >= len(p):
        return [0, 0, 0, 0, 1]
    out = [
        np.clip(p[i] / 100, -1, 5),
        (p[i] - p[i - int(2 * fs)]) / 2,
        (p[i] - p[i - int(10 * fs)]) / 10,
        pitch[i],
        0,
    ]
    return out if np.isfinite(out).all() else [0, 0, 0, 0, 1]


def clocks(calls, stop, sensor, offset=0):
    b = [c.t for c in calls if c.b]
    a = [c.t for c in calls if not c.b]
    third = sorted((c.t, c.clicks[2]) for c in calls if not c.b and len(c.clicks) >= 3)
    clicks = [
        sorted(z for c in calls if c.b == flag for z in c.clicks)
        for flag in [True, False]
    ]
    isolated = [
        z
        for i, z in enumerate(clicks[1])
        if z >= 600000 and (not i or z - clicks[1][i - 1] >= 600000)
    ]
    for i, origin in enumerate(b):
        last = b[i + 1] if i + 1 < len(b) else stop + 1
        period = min(origin - b[i - 1], 10 * S) if i else 10 * S
        lo = (origin + S - offset + STEP - 1) // STEP * STEP + offset
        for t in range(lo, min(origin + 8 * S + 1, last, stop - STEP + 1), STEP):
            age = t - origin
            features = [int(min((age - S) // 500000, 13) == k) for k in range(14)]
            features += [
                period / (10 * S),
                abs(age - period) <= S // 2,
                min(5, count(b, t - 8 * S, t)),
                min(5, count(a, t - 8 * S, t - 800000)),
            ]
            for seq in clicks:
                for left, right in ((0, STEP), (STEP, 800000), (800000, 2 * S)):
                    features.append(min(10, count(seq, t - right, t - left)) / 5)
            features.append(count(clicks[1], t - 800000, t - STEP) > 0)
            cue = count(a, t - 800000, t - STEP) > 0
            extra = [
                cue,
                count(a, t - 1800000, t - 1200000) > 0,
                count(a, t + STEP, t + 800000) > 0,
                cue and any(t - 800000 < x <= t - STEP and y <= t for x, y in third),
                count(isolated, t - 800000, t - STEP) > 0,
            ]
            yield t, int(last <= t + STEP), features, movement(sensor, t), extra


def logistic(x, y):
    # Intercept is column 0.
    def fun(theta):
        z = x @ theta
        grad = x.T @ (expit(z) - y)
        grad[1:] += theta[1:]
        return (np.logaddexp(0, z) - y * z).sum() + theta[1:] @ theta[1:] / 2, grad

    opt = minimize(
        fun,
        np.zeros(x.shape[1]),
        method="L-BFGS-B",
        jac=True,
        options=dict(ftol=1e-14, maxiter=1000, gtol=1e-8),
    )
    if not opt.success or np.max(np.abs(opt.jac)) > 0.005:
        raise ValueError(opt.message, opt.jac)
    return opt.x


def boot(v):
    v = np.asarray(v)
    rng = np.random.default_rng(864)
    means = rng.choice(v, (20000, len(v))).mean(axis=1)
    return np.percentile(means, [2.5, 97.5]).round(4).tolist()


def forecasts(inputs, bad, mode="", offset=0):
    records = []
    for view, (calls, stop, sensor) in inputs.items():
        valid = [c for c in calls if c not in bad]
        for t, y, feat, mov, extra in clocks(valid, stop, sensor, offset):
            records.append((view, calls[0].tag[:3], t, y, feat, mov, extra))
    view, d, t, y, f, m, ex = map(np.asarray, zip(*records))
    s = np.isin(d, PANELS[0])
    all_predictions = []
    for motion in (False, True):
        if motion and mode:
            continue
        base = np.c_[np.ones(len(y)), f, m] if motion else np.c_[np.ones(len(y)), f]
        scores = []
        print("grid", mode or "primary", "motion", motion)
        for k, name in enumerate(MODELS):
            x = base if not k else np.c_[base, ex[:, k - 1]]
            theta = logistic(x[s], y[s])
            logit = x @ theta
            scores.append(np.logaddexp(0, logit) - y * logit)
            if k == 1:
                print("onset coefficient", round(theta[-1], 5))
                prob = expit(logit)
        loss = 1000 * np.column_stack(scores)
        gain = loss[:, [0]] - loss
        if not mode and not motion:
            for i in range(len(d)):
                all_predictions.append(
                    (view[i], d[i], t[i], y[i], int(ex[i, 0]), prob[i], *loss[i, :2])
                )
        for days in PANELS[: 2 if motion else 3]:
            vals = []
            for day in days:
                ix = d == day
                if not ix.any():
                    continue
                gains = gain[ix, 1:].mean(axis=0)
                vals.append(gains)
                if not mode:
                    print(
                        "day",
                        day,
                        "N/starts/flags/hits/missed/fp",
                        ix.sum(),
                        y[ix].sum(),
                        ex[ix, 0].sum(),
                        y[ix & ex[:, 0]].sum(),
                        y[ix & ~ex[:, 0]].sum(),
                        (1 - y[ix & ex[:, 0]]).sum(),
                        "base",
                        round(float(loss[ix, 0].mean()), 4),
                        "gains",
                        gains.round(4).tolist(),
                    )
            if days == PANELS[0]:
                continue
            v = np.array(vals)
            omit = (sum(v[:, 0]) - v[:, 0]) / (len(v) - 1)
            print(
                "panel",
                days[0],
                "means",
                v.mean(axis=0).round(5).tolist(),
                "wins",
                sum(v[:, 0] > 0),
                "of",
                len(v),
                "omit",
                np.round([min(omit), max(omit)], 4).tolist(),
                "bootstrap",
                boot(v[:, 0]) if len(v) > 2 else "2 dates",
            )
    return all_predictions
