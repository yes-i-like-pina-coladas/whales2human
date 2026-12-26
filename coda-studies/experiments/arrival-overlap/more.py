"""Exploratory challenges defined after the primary measurements."""

import sys
from collections import Counter
from pathlib import Path

import numpy as np
from forecast import clocks, logistic
from interlock import compare, describe, fit, pairs, timing
from records import PANELS, Call, E, S, read


def stereo(rows, root):
    # Reuse the repository's #914 measurements with no threshold tuning.
    sys.path.insert(0, str(E))
    import stereo_caller_label as st

    st.verify(root)
    cs = st.load_rows(root / st.S19A_NAME)
    stats = Counter()
    st.measure(cs, root / "S07", stats)
    lookup = {c["line"]: c for c in cs}
    matches = [r for r in rows if r[0] == "061" and max(r[1].line, r[2].line) < 220]

    def label(r):
        return st.pair_class(lookup[r[1].line], lookup[r[2].line])

    print("stereo", stats, Counter(map(label, matches)))
    for group in [matches, [r for r in matches if label(r) == "two"]]:
        print(
            "stereo subset",
            len(group),
            "centred",
            round(float(np.mean([r[3] - r[4] for r in group])), 6),
        )


def returning(primary, inputs, bad):
    new = []
    for d, a, b, obs, control, n, h, y in primary:
        if y is None:
            continue
        target = next(
            c for c in inputs[b.view][0] if c.b and c.t > b.t and c not in bad
        )
        assert abs((target.t - b.t) / S - y) < 1e-7
        order = [
            i
            for _, i in sorted([(t, 0) for t in a.clicks] + [(t, 1) for t in b.clicks])
        ]
        from itertools import groupby

        switches = sum(u != v for u, v in zip(order, order[1:])) / (len(order) - 1)
        run = max(len(list(g)) for _, g in groupby(order)) / len(order)
        old = h.copy()
        for c in [a, b]:
            old.extend(np.log(c.gaps[min(j, len(c.gaps) - 1)] / S) for j in range(4))
        new.append(
            (
                d,
                old,
                [obs - control, switches, run],
                np.log(target.gaps[0] / S),
                np.log(b.gaps[0] / S),
            )
        )
    d, x, joint, y, repeat = map(np.asarray, zip(*new))
    train = np.isin(d, PANELS[0])

    def err(z):
        std = z[train].std(axis=0)
        z = (z - z[train].mean(axis=0)) / np.where(std > 1e-8, std, 1)
        mean = y[train].mean()
        beta = np.linalg.lstsq(
            np.vstack([z[train], np.sqrt(10) * np.eye(z.shape[1])]),
            np.r_[y[train] - mean, np.zeros(z.shape[1])],
            rcond=None,
        )[0]
        return abs(y - mean - z @ beta)

    loss = np.c_[abs(y - repeat), err(x), err(np.c_[x, joint])]
    for p in PANELS:
        vals = np.array([loss[d == day].mean(0) for day in p if (d == day).any()])
        r = vals.mean(0)
        print(
            "first gap",
            p[0],
            r.round(6).tolist(),
            "gain %",
            round(float(100 * (1 - r[2] / r[1])), 4),
            "date wins",
            sum(vals[:, 1] > vals[:, 2]),
            "of",
            len(vals),
        )


def third(inputs, bad):
    events = []
    from itertools import combinations

    for view, (calls, stop, sensor) in inputs.items():
        valid = [x for x in calls if x not in bad]
        others = [c for c in valid if not c.b]
        for t, y, feat, mov, extra in clocks(valid, stop, sensor):
            cut = t - 200000
            active = [
                Call(c.tag, view, c.line, False, tuple(z for z in c.clicks if z <= cut))
                for c in others
                if c.t <= cut and c.end > t - 2 * S
            ]
            # An earlier series ending before t-2s cannot overlap the later one.
            opts = []
            for a, b in combinations(active, 2):
                if min(len(a.clicks), len(b.clicks)) < 3 or b.t < t - 2 * S:
                    continue
                f = fit(a.clicks, b.clicks, False)
                if f is not None:
                    opts.append((b.t, a.t, a, b, f))
            score = None
            if opts:
                _, _, a, b, f = max(opts, key=lambda x: x[:2])
                shifts = compare(a, b, stop, 100000, False)
                if len(shifts) >= 25:
                    score = f - np.mean(shifts)
            counts = [
                sum(left <= c.t <= cut for c in others)
                for left in [t - 2 * S, t - 800000]
            ]
            events.append(
                (
                    calls[0].tag[:3],
                    y,
                    [1, *feat, extra[0], *counts, score is not None],
                    score is not None,
                    score or 0.0,
                )
            )
    d, y, x, flag, val = map(np.asarray, zip(*events))
    sufficient = True
    for p, floor in zip(PANELS, [4, 4, 2]):
        ix = flag & np.isin(d, p)
        nd = len(set(d[ix]))
        print(
            "third party",
            p[0],
            "flagged,targets,dates",
            ix.sum(),
            sum(y[ix]),
            nd,
            [(day, int(sum(d[ix] == day)), int(y[ix & (d == day)].sum())) for day in p],
        )
        sufficient &= ix.sum() >= 20 and sum(y[ix]) >= 5 and nd >= floor
    if not sufficient:
        print("third party insufficient coverage. No fit.")
        return
    train = np.isin(d, PANELS[0])

    def loss(a):
        logits = a @ logistic(a[train], y[train])
        return np.logaddexp(0, logits) - y * logits

    delta = 1000 * (loss(x) - loss(np.c_[x, val]))
    for p in PANELS:
        gains = [
            delta[flag & (d == day)].mean() for day in p if np.any(flag & (d == day))
        ]
        print("third party effect", p[0], np.round(gains, 5), np.mean(gains))


if __name__ == "__main__":
    root = Path(sys.argv[1])
    series, bad, inputs = read(root)
    primary = pairs(inputs, bad)
    for p in PANELS:
        diff = [r[3] - r[4] for r in primary if r[0] in p]
        print("pair weighted", p[0], len(diff), np.mean(diff))
    returning(primary, inputs, bad)
    third(inputs, bad)
    guard = pairs(inputs, bad, guard=10000)
    describe(guard, True)
    timing(guard)
    stereo(primary, root)
