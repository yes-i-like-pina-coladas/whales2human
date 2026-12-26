"""Hold the training fit fixed. Exchange predicted adjustments in matched groups."""

import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from correction import lad
from records import PANELS, read
from within import collect

DRAWS = 9999


def compare(d, x, phase, prior, y):
    rng = np.random.default_rng(22014)
    train = np.isin(d, PANELS[0])
    z = np.c_[np.ones(len(y)), phase[:, :2]]
    target = y - prior
    w = lad(z[train], target[train])
    pred = z @ w
    for panel in PANELS[1:]:
        test = np.flatnonzero(np.isin(d, panel))
        weight = np.array([1 / (len(panel) * sum(d == day)) for day in d])
        assert abs(weight[test].sum() - 1) < 1e-10
        actual = abs(target[test] - pred[test]) @ weight[test]
        flat = abs(target[test] - w[0]) @ weight[test]
        print(
            "panel",
            panel[0],
            "observed,flat,gain %",
            np.round([actual, flat, 100 * (1 - actual / flat)], 6).tolist(),
        )
        for both in (False, True):
            groups = defaultdict(list)
            for i in test:
                groups[d[i], np.argmax(x[i, :3]), x[i, 7] if both else None].append(i)
            for rotate in (False, True):
                losses = np.zeros(DRAWS)
                movable = 0
                for ids in groups.values():
                    k = len(ids)
                    if k > 1:
                        movable += k
                    ii = np.asarray(ids)
                    if rotate:
                        perm = (np.arange(k) + rng.integers(k, size=(DRAWS, 1))) % k
                    else:
                        perm = rng.permuted(np.tile(np.arange(k), (DRAWS, 1)), axis=1)
                    assert (np.sort(perm, axis=1) == np.arange(k)).all()
                    losses += abs(target[ii] - pred[ii[perm]]) @ weight[ii]
                print(
                    "also A position",
                    both,
                    "rotate",
                    rotate,
                    "movable",
                    movable,
                    "of",
                    len(test),
                    "median,tail",
                    round(float(np.median(losses)), 6),
                    (1 + int(sum(losses <= actual + 1e-12))) / (1 + DRAWS),
                )


if __name__ == "__main__":
    series, bad, inp = read(Path(sys.argv[1]))
    for guard in (2000, 10000):
        compare(*collect(inp, bad, guard))
