"""Conditional sensitivity of recurring-shape comparisons on the fixed timing grids."""

from dataclasses import replace
from pathlib import Path
import sys
import numpy as np
from scipy.spatial.distance import cdist
from geometry import assemble, weights, TOL
from records import Stages, calls, check
from recurrence import choices, evaluate, row


def bounds(p, ref):
    u = p.merged()
    k = u.shape[1]
    d = cdist(u, u, "cityblock").mean(axis=1) / k
    v = cdist(u, np.array([q.merged()[q.actual] for q in ref]), "cityblock") / k
    dist = np.sort(v, axis=1)[:, :3].mean(axis=1)
    gain = dist.mean() - dist
    assert (gain <= d + TOL).all()
    return [gain[p.actual], d[p.actual], gain.max(), d.max()]


def examples(ps):
    rng = np.random.default_rng(250325)
    yield "actual", ps
    for label, target in [
        ("uniform", np.linspace(0, 1, 10)),
        ("double", np.repeat(np.linspace(0, 1, 5), 2)),
    ]:
        for prop in [1, 0.5]:
            out = []
            count = 0
            for p in ps:
                if not choices(ps, p, True):
                    out.append(p)
                    continue
                assert p.w.n == p.o.n == 5
                d = abs(p.merged() - target[1:-1]).mean(axis=1)
                if prop == 1 or rng.random() < prop:
                    i = int(np.flatnonzero(d <= d.min() + 1e-13)[0])
                    count += 1
                else:
                    i = int(rng.integers(len(d)))
                out.append(replace(p, actual=i))
            yield f"{label} {count}", out


def trial(ps):
    rng = np.random.default_rng(250324)
    examples_list = list(examples(ps))
    q = len(examples_list)
    random = {
        p.line: np.r_[
            [ep[i].actual for _, ep in examples_list],
            rng.integers(len(p.offsets), size=9999),
        ]
        for i, p in enumerate(ps)
    }
    sub = []
    controls = []
    gains = []
    for p in ps:
        ref = choices(ps, p, True)
        if ref:
            sub.append(p)
            controls.append(bounds(p, ref))
            d, c = row(p, ref, random)
            gains.append(c - d)
    groups, matrix = weights(sub)
    w = matrix.mean(axis=0)
    print("scorable, groups", len(sub), len(groups))
    summary = w @ np.array(controls)
    print(
        "gain, actual-placement ceiling, fixed-library maximum, any-placement ceiling",
        np.round(summary, 7),
    )
    mean = w @ np.array(gains)
    assert abs(mean[0] - summary[0]) < TOL
    assert max(mean) <= summary[3] + TOL
    for (name, data), g in zip(examples_list, mean[:q]):
        omission = [
            evaluate([p for p in data if p.group != k], True)[0]
            for k in sorted(set(p.group for p in data))
        ]
        tail = (1 + np.sum(mean[q:] >= g - TOL)) / 10000
        assert abs(evaluate(data, True)[0] - g) < TOL
        print(
            name,
            "gain, min omission, tail",
            round(g, 7),
            round(min(omission), 7),
            round(tail, 5),
            "three checks",
            bool(g >= 0.01 and min(omission) > 0 and tail < 0.05),
        )


def main(folder):
    check(folder)
    by, st = calls(folder), Stages()
    for band in [0.05, 0.15]:
        print("band", band)
        trial([p for p in assemble(by, st, band) if p.down])


if __name__ == "__main__":
    main(Path(sys.argv[1]))
