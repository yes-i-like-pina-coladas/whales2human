"""Refit the original training panel at perturbed phases. See followup.md."""

import sys
from pathlib import Path

import numpy as np
from forecast import clocks, logistic
from records import PANELS, read


def evaluate(inputs, bad, offset, include_gap):
    records = []
    for view, (calls, stop, sensor) in inputs.items():
        valid = [x for x in calls if x not in bad]
        for t, y, feat, mov, extra in clocks(valid, stop, sensor, offset):
            records.append(
                (
                    calls[0].tag[:3],
                    y,
                    [1, *feat] + ([extra[-1]] if include_gap else []),
                    extra[0],
                )
            )
    d, y, x, c = map(np.asarray, zip(*records))
    s = np.isin(d, PANELS[0])

    def loss(a):
        logits = a @ logistic(a[s], y[s])
        return np.logaddexp(0, logits) - y * logits

    delta = 1000 * (loss(x) - loss(np.c_[x, c]))
    days = PANELS[1] + PANELS[2]
    gains = np.array([delta[d == day].mean() for day in days])
    return np.r_[gains[:6].mean(), gains[6:].mean(), gains]


if __name__ == "__main__":
    series, bad, inputs = read(Path(sys.argv[1]))
    for gap in (False, True):
        v = []
        for start in range(0, 200000, 10000):
            v.append(evaluate(inputs, bad, start, gap))
            print("offset", gap, start, v[-1].round(5).tolist(), flush=True)
        for label, nums in [
            ("min", np.min(v, 0)),
            ("mean", np.mean(v, 0)),
            ("max", np.max(v, 0)),
            ("wins", (np.array(v) > 0).sum(axis=0)),
        ]:
            print("phase", gap, label, nums.round(5).tolist())
