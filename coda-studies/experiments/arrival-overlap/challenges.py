"""Specificity and sensitivity checks after the primary test."""

import sys
from collections import Counter
from itertools import groupby
from pathlib import Path

import numpy as np
from forecast import clocks
from interlock import fit, pairs
from records import PANELS, S, read


def aliases(inputs, bad):
    tab = Counter()
    for calls, stop, sensor in inputs.values():
        day = calls[0].tag[:3]
        p = next(p[0] for p in PANELS if day in p)
        for t, y, feat, mov, extra in clocks(
            [c for c in calls if c not in bad], stop, sensor
        ):
            tab[p, extra[0], extra[-1], y] += 1
    for p, *rest in PANELS:
        for x, z in [(1, 1), (1, 0), (0, 1), (0, 0)]:
            print(
                "alias",
                p,
                "opening,postgap",
                x,
                z,
                "clocks,hits",
                tab[p, x, z, 1] + tab[p, x, z, 0],
                tab[p, x, z, 1],
            )


def position_features(a, b, control, stop):
    options = []
    for k in range(-99, 100):
        shift = k * 1000
        if (
            (a.t + shift - b.t) // 100000 != (a.t - b.t) // 100000
            or a.t + shift < 0
            or a.end + shift >= stop
        ):
            continue
        moved = tuple(i + shift for i in a.clicks)
        score = fit(moved, b.clicks, False)
        if score is None:
            continue
        order = [
            i for _, i in sorted([(t, 0) for t in moved] + [(t, 1) for t in b.clicks])
        ]
        switches = sum(u != v for u, v in zip(order, order[1:])) / (len(order) - 1)
        longest = max(len(list(g)) for _, g in groupby(order)) / len(order)
        if k == 0:
            actual = len(options)
        options.append([score - control, switches, longest])
    return np.array(options), actual


def simulate(ps, day):
    rng = np.random.default_rng(22013)
    for panel in PANELS:
        metrics = np.zeros((2, 5000))
        for d in panel:
            seq = [p[:, 0] for p, k in zip(ps, day) if k == d]
            for a in seq:
                null = rng.choice(a, size=5000)
                better = np.where(rng.random(5000) < 0.25, a.max(), null)
                metrics += np.array([null, better]) / (len(seq) * len(panel))
        for label, v in zip(["random", "25% forced"], metrics):
            print(
                "calibration",
                panel[0],
                label,
                "mean,interval,P(>=.05)",
                np.round(
                    [v.mean(), *np.percentile(v, [2.5, 97.5]), (v >= 0.05).mean()], 5
                ).tolist(),
            )


def substitute(primary, inputs, bad):
    ps = []
    cases = []
    for d, a, b, obs, control, n, h, y in primary:
        seq, stop, _ = inputs[b.view]
        mat, j = position_features(a, b, control, stop)
        assert (
            len(mat) == n
            and abs(mat[:, 0].mean()) < 1e-8
            and abs(mat[j, 0] - obs + control) < 1e-8
        )
        ps.append(mat)
        if y is None:
            continue
        nxt = next(c for c in seq if c.b and c.t > b.t and c not in bad)
        x = h.copy()
        for c in [a, b]:
            x.extend(np.log(c.gaps[min(k, len(c.gaps) - 1)] / S) for k in range(4))
        cases.append(
            (d, x, np.log(nxt.gaps[0] / S), np.log(b.gaps[0] / S), mat[j], mat)
        )
    simulate(ps, [r[0] for r in primary])
    day, x, y, prior, actual, mats = zip(*cases)
    day, x, y, prior, actual = map(np.asarray, (day, x, y, prior, actual))
    s = np.isin(day, PANELS[0])
    targets = np.c_[y, y - prior]

    def errs(z):
        sd = z[s].std(axis=0)
        z = (z - z[s].mean(axis=0)) / np.where(sd < 1e-9, 1, sd)
        avg = targets[s].mean(axis=0)
        b = np.linalg.solve(
            z[s].T @ z[s] + 10 * np.eye(z.shape[1]), z[s].T @ (targets[s] - avg)
        )
        return abs(targets - avg - z @ b)

    ctrl = errs(x)
    observed = errs(np.c_[x, actual])
    rng = np.random.default_rng(22012)
    lengths = np.array(list(map(len, mats)))
    starts = np.cumsum(lengths) - lengths
    allz = np.vstack(mats)
    draws = np.array(
        [errs(np.c_[x, allz[starts + rng.integers(0, lengths)]]) for _ in range(999)]
    )
    for panel in PANELS[1:]:

        def mean(z):
            return np.mean([z[..., day == d, :].mean(axis=-2) for d in panel], axis=0)

        singles = mean(ctrl)
        both = mean(observed)
        fake = mean(draws)
        print(
            "substitution",
            panel[0],
            "single,joint,relative %,fake median,tail",
            *(
                z.round(6).tolist()
                for z in [
                    singles,
                    both,
                    100 * (1 - both / singles),
                    np.median(fake, axis=0),
                    (1 + (fake <= both).sum(axis=0)) / 1000,
                ]
            ),
        )


if __name__ == "__main__":
    series, bad, inputs = read(Path(sys.argv[1]))
    aliases(inputs, bad)
    substitute(pairs(inputs, bad), inputs, bad)
