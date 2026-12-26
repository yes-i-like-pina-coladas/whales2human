"""Exploratory phase correction to the directly repeated same-position gap."""

import sys
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from forecast import boot
from records import PANELS, read
from within import collect


def lad(x, y):
    # Minimize sum of absolute residuals by bounding both signs.
    n, k = x.shape
    neg = -np.eye(n)
    ans = linprog(
        np.r_[np.zeros(k), np.ones(n)],
        A_ub=np.block([[x, neg], [-x, neg]]),
        b_ub=np.r_[y, -y],
        bounds=[(None, None)] * k + [(0, None)] * n,
        method="highs",
    )
    assert ans.success, ans.message
    w = ans.x[:k]
    assert abs(abs(x @ w - y).sum() - ans.fun) < 1e-6
    return w


def score(d, x, phase, prior, y):
    train = np.isin(d, PANELS[0])
    z = np.c_[np.ones(len(y)), phase[:, :2]]
    for amp in (0, 0.10):
        shift = amp * phase[:, 0]
        target = y - prior + shift
        w = lad(z[train], target[train])
        if amp == 0:
            control = w
        else:
            assert np.allclose(w - control, [0, amp, 0], atol=1e-6)
        print("injection", amp, "intercept, sine, cosine", w.round(6).tolist())
        median = np.median(target[train])
        err = abs(
            np.c_[target * 0, target * 0 + median, z @ w, shift] - target[:, None]
        )
        for panel in PANELS:
            vals = []
            for day in panel:
                select = d == day
                if select.any():
                    vals.append(err[select].mean(0))
                    if not amp:
                        print("day", day, select.sum(), vals[-1].round(5).tolist())
            if len(vals) < 2:
                continue
            v = np.array(vals)
            m = v.mean(0)
            o = v.sum(0) - v
            omit = 100 * (1 - o[:, 2, None] / o[:, :2])
            print(
                "panel",
                panel[0],
                "last matched,median,fit,known shift",
                m.round(6).tolist(),
                "gain vs each %",
                np.round(100 * (1 - m[2] / m[:2]), 4).tolist(),
                "wins",
                sum(v[:, 2] < v[:, 0]),
                "omit vs each %",
                np.round([omit.min(0), omit.max(0)], 4).tolist(),
                "bootstrap vs repeat",
                boot(v[:, 0] - v[:, 2]) if len(v) > 2 else "-",
            )


if __name__ == "__main__":
    series, bad, inp = read(Path(sys.argv[1]))
    for guard in (2000, 10000):
        score(*collect(inp, bad, guard))
