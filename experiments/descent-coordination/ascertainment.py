"""Selection by a deliberately imperfect detector on catalogued onset geometry."""

import sys
from pathlib import Path
import numpy as np
from field import Audio
from records import SEVEN, roster
from acoustics import FS, assess, extract, filtered, group_key, measure
from detection import detect, library, scene
from local import local
from fragility import CONTROLS, slice_table
from onset import fit

N = 12
ARMS = ["stage", "equal", "pooled", "supplied"]
CHECKS = [
    "two peaks",
    "accepted",
    "both onsets",
    "exact",
    "read as near",
    "read as far",
]


def recover(x, y, marks, target, gold, actual):
    m0 = marks[abs(marks - actual[0]) <= 240]
    m1 = marks[abs(marks - actual[1]) <= 240]
    two = len(m0) > 0 and len(m1) > 0 and len(np.unique(np.r_[m0, m1])) > 1
    n = len(marks)
    accepted = both = exact = near = far = False
    if 6 <= n <= 16:
        p = measure([extract(x, y, int(i)) for i in marks])
        t = marks / FS
        out = assess(p, t, [])
        if min(np.diff(t)) < 0.003 or min(np.diff(marks + p.peak)) < 1:
            out["flags"] = ["collision"]
        z = local(p, t, out, gold)
        if z["pair"]:
            accepted = True
            starts = marks[[0, z["first"].index(1)]]
            both = max(abs(starts - actual)) <= 240
            exact = (
                z["success"] and n == len(target) and max(abs(marks - target)) <= 240
            )
            near = starts[1] - starts[0] < 0.15 * FS
            far = not near
            assert two or not both
            assert both or not exact
    return np.array([two, accepted, both, exact, near, far], bool)


def draw(rng, marks, w, o, choice, equal):
    j, k, _ = choice
    a, flank = marks[j]
    b = marks[k][0]
    cycle = w.n > len(a) or o.n > len(b)
    waves = np.concatenate([a[np.arange(w.n) % len(a)], b[np.arange(o.n) % len(b)]])
    if equal:
        scale = np.max(np.abs(waves), axis=(1, 2))
        waves *= np.median(scale) / scale[:, None, None]
    times = np.array(w.t + o.t)
    order = np.argsort(times, kind="stable")
    gold = group_key(order < w.n)
    x, target = scene(rng, waves[order], times[order], flank)
    y = filtered(x)
    actual = target[[0, gold.index(1)]]
    return (x, y, target, gold, actual), cycle


def cases(data):
    st = data.st
    base = np.zeros((len(SEVEN), len(CONTROLS), 4))
    cols = []
    rows = []
    for s in roster(data.by, SEVEN):
        i = SEVEN.index(s.tag)
        tab = slice_table(s, st)
        base[i] += tab.sum(axis=0)
        for w, o in s.close(0.5):
            phase = st.stage(s.tag, w.start)
            assert w.complete and o.complete and phase != "unknown"
            rows.append((w, o, phase == "descent", abs(w.start - o.start) < 0.15))
            col = np.zeros_like(base)
            col[i] = tab[s.other.index(o)]
            cols.append(col)
    assert len({o.line for w, o, d, n in rows}) == len(rows) == 257
    cols = np.stack(cols)
    assert np.allclose(cols[:, :, :, :2].sum(axis=0), base[:, :, :2])
    return rows, base, cols


def simulate(data, rows):
    rng = np.random.default_rng(251206)
    marks, choices = library(data)
    stage = [
        data.st.stage("061b", data.cs[j].start) == "descent" for j, k, q in choices
    ]
    res = np.empty((len(rows), N, len(ARMS), len(CHECKS)), bool)
    cycle = np.empty((len(rows), N, len(ARMS)), bool)
    for i, (w, o, d, near) in enumerate(rows):
        eligible = [c for c, g in zip(choices, stage) if d == g]
        for j in range(N):
            a = eligible[rng.integers(len(eligible))]
            for k in range(3):
                choice = a if k < 2 else choices[rng.integers(len(choices))]
                (x, y, t, g, start), c = draw(rng, marks, w, o, choice, k == 1)
                res[i, j, k] = recover(x, y, detect(y, 20), t, g, start)
                cycle[i, j, k] = c
                if k == 0:
                    res[i, j, 3] = recover(x, y, t, t, g, start)
                    cycle[i, j, 3] = c
    return res, cycle


def rates(z):
    """Batched conditional rate ratio, including zero and infinite limits."""
    a, b, u, v = np.moveaxis(z, -1, 0)
    keep = (u > 1e-10) & (v > 1e-10)
    a, b, u, v = [
        np.where(keep, x, k) for x, k in zip([a, b, u, v], [0.0, 0.0, 1.0, 1.0])
    ]
    left = np.full(len(z), -22.0)
    right = -left
    for _ in range(56):
        mid = (left + right) / 2
        q = np.exp(mid)[:, None]
        s = np.sum((a * v - b * q * u) / (q * u + v), axis=1)
        left = np.where(s > 0, mid, left)
        right = np.where(s > 0, right, mid)
    r = np.exp(0.5 * (left + right))
    r[b.sum(axis=1) <= 1e-10] = np.inf
    r[a.sum(axis=1) <= 1e-10] = 0
    r[(a + b).sum(axis=1) <= 1e-10] = np.nan
    return r, keep.sum(axis=1)


def stress(gates, base, cols, ix):
    gate = gates[np.arange(len(cols))[None, :], ix]
    counts = np.vstack([gates.mean(axis=1), gate])
    trials = base[None] - np.einsum("ij,jklm->iklm", 1.0 - counts, cols, optimize=True)
    trials[abs(trials) < 1e-10] = 0
    assert trials.min() >= 0
    for i, name in enumerate(CONTROLS):
        x = trials[:, :, i, :]
        rate, dates = rates(x)
        for a, b in zip(x[:5], rate[:5]):
            v = a[(a[:, 2] > 0) & (a[:, 3] > 0)]
            if 0 < b < np.inf:
                assert np.isclose(fit(v), b)
        q = rate[1:]
        known = q[~np.isnan(q)]
        print(
            "  ",
            name,
            "weighted counts + ratio",
            x[0, :, :2].sum(axis=0).round(2),
            round(rate[0], 4),
            "draws 2.5/50/97.5 pct",
            np.percentile(known, [2.5, 50, 97.5], method="nearest").round(4)
            if len(known)
            else "-",
            "≤1/≥2.2",
            np.round([np.mean(known <= 1), np.mean(known >= 2.2)], 4)
            if len(known)
            else "-",
            "dates min/max",
            int(dates[1:].min()),
            int(dates[1:].max()),
            "nan,0,inf",
            int(np.isnan(q).sum()),
            int(sum(q == 0)),
            int(np.isinf(q).sum()),
        )


def main(root):
    data = Audio(root)
    rows, base, cols = cases(data)
    print("gate all 1", *[round(fit(base[:, k]), 5) for k in range(len(CONTROLS))])
    res, cycle = simulate(data, rows)
    near = np.array([r[3] for r in rows])
    down = np.array([r[2] for r in rows])
    unsupported = np.array([w.n + o.n > 16 for w, o, _, _ in rows])
    print(
        "per event draws",
        N,
        "cases",
        len(rows),
        "unique wearers",
        len({w.line for w, o, _, _ in rows}),
    )
    print("arm down near N unsupported>16 N draws cycled and counts", *CHECKS)
    ix = np.random.default_rng(2506225).integers(N, size=(5000, len(rows)))
    for k, key in enumerate(ARMS):
        for d in (1, 0):
            for n in (1, 0):
                sel = (near == n) & (down == d)
                print(
                    key,
                    d,
                    n,
                    sum(sel),
                    sum(sel & unsupported),
                    N * sum(sel),
                    cycle[sel, :, k].sum(),
                    res[sel, :, k].sum(axis=(0, 1)),
                )
        for j in [2, 0, 1, 3]:
            print(key, CHECKS[j])
            stress(res[:, :, k, j], base, cols, ix)
        if k == 0:
            print(key, "gate close only", CHECKS[2])
            stress(res[:, :, k, 2] | ~near[:, None], base, cols, ix)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
