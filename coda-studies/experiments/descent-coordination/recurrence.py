"""Does actual ordering give unusually repeatable merged contours across encounters?"""

from pathlib import Path
import sys
import numpy as np
from scipy.spatial.distance import cdist
from geometry import assemble, weights, TOL
from records import Stages, calls, check


def choices(ps, p, exact):
    def kind(x):
        return sorted((x.w.n, x.o.n)) if exact else x.w.n + x.o.n

    ref = [q for q in ps if p.group != q.group and kind(p) == kind(q)]
    if len(ref) >= 3 and len(set(q.group for q in ref)) >= 2:
        return ref
    return []


def row(p, ref, random):
    """Mean distance to nearest three in the alternative contour data sets.

    The first column of the random-index table is the actual offset.
    Each draw recomputes the comparison for ALL the target's offsets.
    """
    u = p.merged()
    mats = [cdist(q.merged(), u, metric="cityblock") / u.shape[1] for q in ref]
    ids = random[p.line]
    n = len(ids)
    score = np.empty(n)
    control = np.empty(n)
    for L in range(0, n, 128):
        r = slice(L, L + 128)
        distances = np.stack([m[random[q.line][r]] for q, m in zip(ref, mats)], axis=2)
        distances.partition(2, axis=2)
        means = distances[:, :, :3].mean(axis=2)
        control[r] = means.mean(axis=1)
        score[r] = means[np.arange(len(means)), ids[r]]
    return score, control


def evaluate(ps, exact, draws=0, detail=False):
    rng = np.random.default_rng(250324)
    random = {
        p.line: np.r_[p.actual, rng.integers(len(p.offsets), size=draws)] for p in ps
    }
    kept = []
    raw = []
    control = []
    for p in ps:
        ref = choices(ps, p, exact)
        if not ref:
            continue
        d, c = row(p, ref, random)
        kept.append(p)
        raw.append(d)
        control.append(c)
    if not kept:
        if detail:
            print("no eligible pairs")
        return np.nan, [], np.nan
    groups, matrix = weights(kept, down=ps[0].down)
    x, y = matrix @ np.array(raw), matrix @ np.array(control)
    gains = y - x
    mean = gains.mean(axis=0)
    tail = (mean >= mean[0] - TOL).mean() if draws else np.nan
    if detail:
        print(
            "total",
            len(ps),
            "scored",
            len(kept),
            "groups",
            len(groups),
            "real",
            round(x[:, 0].mean(), 6),
            "displaced",
            round(y[:, 0].mean(), 6),
            "gain",
            round(mean[0], 6),
            "draws",
            draws,
            "tail",
            round(tail, 6),
        )
        print(
            "groups (rows, gain)",
            [
                (group, sum(p.group == group for p in kept), round(float(val), 5))
                for group, val in zip(groups, gains[:, 0])
            ],
        )
    return mean[0], list(zip(kept, np.array(control)[:, 0] - np.array(raw)[:, 0])), tail


def main(root):
    check(root)
    st = Stages()
    by = calls(root)
    for band, exact in [(0.05, True), (0.05, False), (0.15, True)]:
        print("bin", band, "same count pair" if exact else "same total")
        ps = assemble(by, st, band)
        down = [p for p in ps if p.down]
        other = [p for p in ps if not p.down]
        main, results, tail = evaluate(down, exact, 9999, True)
        omissions = []
        for g in sorted(set(p.group for p in down)):
            omissions.append(evaluate([p for p in down if p.group != g], exact)[0])
        print("group omissions with refit", np.round(omissions, 6))
        print("other stage descriptive check")
        _, alt, _ = evaluate(other, exact, 0, True)
        if results and alt:
            v = results + alt
            groups, m = weights([p for p, x in v], contrast=True)
            print(
                "within-date contrast groups",
                len(groups),
                "down minus other",
                round(float((m @ np.array([x for p, x in v])).mean()), 6)
                if groups
                else None,
            )
        print(
            "gain of .01?",
            main >= 0.01,
            "all omissions positive?",
            all(g > 0 for g in omissions),
            "tail below .05?",
            tail < 0.05,
        )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
