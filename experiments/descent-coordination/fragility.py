"""Minimum adversarial deletions for the fixed-date conditional ratio."""

from pathlib import Path
import itertools
import sys
import numpy as np
from records import Stages, calls, check, roster, SEVEN, screened, stretches
from onset import exposures, fit, row_data, by_date

CONTROLS = ["published", "block1"]
# nonwearer lines for two stereo descents passing the local, within-call rule
PROTECTED = {71, 142}


def subset(keys):
    return (
        sel for n in range(len(keys) + 1) for sel in itertools.combinations(keys, n)
    )


def slice_table(s, st):
    phase = np.array([st.stage(s.tag, c.start) for c in s.wear])
    mask = np.array(
        [phase == "descent", (phase != "descent") & (phase != "unknown")], float
    )
    m = exposures(s)
    return np.stack(
        [np.vstack((mask @ m["observed"], mask @ m[k])).T for k in CONTROLS], axis=1
    )


class Selection:
    """A fixed date, evaluated under all available deletion sets."""

    def __init__(self, by, tag, st):
        self.st = st
        self.tag = tag
        self.cs = screened(by[tag])[0]
        self.ss = stretches(self.cs, False)
        self.memo = {}
        self.base = sum(self.table(s) for s in self.ss)
        self.idx = {}
        self.blocks = {}
        for s in self.ss:
            cols = slice_table(s, st)
            for c, col in zip(s.other, cols):
                if col[0, 0]:
                    assert np.array_equal(col[:, :2], [[1, 0], [1, 0]])
                    self.idx[c.line] = col
                    self.blocks.setdefault(s.k, []).append(c.line)

    def table(self, s):
        key = tuple(c.line for c in s.wear) + (-1,) + tuple(c.line for c in s.other)
        if key not in self.memo:
            self.memo[key] = slice_table(s, self.st).sum(axis=0)
        return self.memo[key]

    def replay(self, removed):
        new = stretches([c for c in self.cs if c.line not in removed], False)
        return sum((self.table(s) for s in new), np.zeros_like(self.base))

    def options(self, mode, keep=frozenset()):
        choices = []
        for sel in subset(
            [
                k
                for k in (self.blocks if mode == "stretch" else self.idx)
                if k not in keep
            ]
        ):
            z = self.base.copy()
            if mode == "stretch":
                for s in self.ss:
                    if s.k in sel:
                        z -= self.table(s)
                costkeys = tuple(v for k in sel for v in self.blocks[k])
            else:
                costkeys = sel
                if mode == "rebuild":
                    z = self.replay(sel)
                else:
                    for k in sel:
                        z -= self.idx[k]
                    if mode == "count-only":
                        z[:, 2:] = self.base[:, 2:]
            z[abs(z) < 1e-10] = 0
            choices.append((costkeys, z))
        return choices


def score(x, r):
    a, b, u, v = x
    return (a * v - b * r * u) / (r * u + v)


def adversary(tables, ci, r, drop=False):
    """Minimum conditional score at each exact cost.

    For fixed r, the ratio is <= r iff the total score at r is <= 0.
    Keep whether any observations in either stage are left explicitly.
    """
    dp = {(0, False, False): (0.0, [], [])}
    for options in tables:
        new = {}
        for ids, z in options:
            v = z[ci]
            if min(v[2:]) <= 0:
                if not drop:
                    continue
                v = np.zeros(4)
                val = 0.0
            else:
                val = score(v, r)
            for (k, a, b), (s, path, cells) in dp.items():
                key = k + len(ids), a or v[0] > 0, b or v[1] > 0
                candidate = val + s
                if key not in new or new[key][0] > candidate:
                    new[key] = candidate, path + list(ids), cells + [v]
        dp = new
    positive = {k: info for (k, a, b), info in dp.items() if a and b}
    passes = [k for k, (s, ids, z) in positive.items() if s <= 1e-10]
    if not passes:
        return None
    k = min(passes)
    _, ids, z = positive[k]
    ratio = fit([cell for cell in z if cell.sum() > 0])
    assert ratio <= r + 1e-7
    return k, ratio, tuple(ids), sum(cell.sum() > 0 for cell in z)


def random_deletions(selections):
    # Uniformly pick exactly k of 32 other calls. No assumption about real error rates.
    rng = np.random.default_rng(260327)
    trials = 20000
    table = np.array([s.base for s in selections])
    cols = []
    for i, s in enumerate(selections):
        for v in s.idx.values():
            c = np.zeros_like(table)
            c[i] = v
            cols.append(c)
    ranks = np.argsort(rng.random((trials, len(cols))), axis=1)
    print("uniformly chosen deletions, draws", trials, "n", len(cols))
    for k in [3, 6, 8, 10, 12, 16, 20, 24]:
        z = table[None, :, :, :] - np.einsum(
            "sm,mtij->stij", (ranks < k).astype(float), np.array(cols)
        )
        for ci, ctrl in enumerate(CONTROLS):
            a, b, u, v = z[:, :, ci, :].T  # date x trial
            valid = (np.minimum(u, v) > 1e-10).all(axis=0)

            def hits(r):
                return np.sum(
                    (
                        (
                            (a * v - b * r * u)
                            / np.where(r * u + v > 1e-10, r * u + v, 1)
                        ).sum(axis=0)
                        <= 1e-10
                    )
                    & valid
                )

            print(
                k,
                ctrl,
                "all dates",
                sum(valid),
                "ratio <= 2.2, <= 1",
                hits(2.2),
                hits(1.0),
            )


def screens(by, st):
    for gap in (None, 0.001, 0.002, 0.005, 0.01, 0.02):
        ss = []
        for tag in SEVEN:
            if gap is None:
                ss.extend(stretches(by[tag], False))
                continue
            seq = screened(by[tag])[0]
            marks = np.array(sorted(t for w in seq if w.wearer for t in w.t))

            def passes(c):
                if c.wearer:
                    return True
                x = np.array(c.t)
                return not np.any(
                    np.searchsorted(marks, x - gap)
                    < np.searchsorted(marks, x + gap, side="right")
                )

            ss.extend(stretches([c for c in seq if passes(c)], False))
        rows = row_data(ss, st)
        for ctrl in CONTROLS:
            z = by_date(rows, ctrl)
            print(
                "screen",
                gap,
                ctrl,
                len(z),
                sum(z.values()).round(4),
                round(fit(list(z.values())), 5),
            )


def main(root):
    check(root)
    st = Stages()
    by = calls(root)
    selections = [Selection(by, tag, st) for tag in SEVEN]
    assert sum(len(s.idx) for s in selections) == 32
    print("cohort by tag", [(s.tag, len(s.idx), len(s.blocks)) for s in selections])
    for ci, ctrl in enumerate(CONTROLS):
        base = by_date(row_data(roster(by), st), ctrl)
        assert all(np.allclose(s.base[ci], base[s.tag]) for s in selections)
    print(
        "minimum deletions, one optimizing allocation by nonwearer line, ratio and reselected ratio"
    )
    for mode, keep, drop in [
        ("count-only", (), False),
        ("column", (), False),
        ("column", PROTECTED, False),
        ("rebuild", (), False),
        ("rebuild", (), True),
        ("stretch", (), False),
        ("stretch", (), True),
    ]:
        tables = [s.options(mode, keep) for s in selections]
        print(mode, "protected", sorted(keep), "allow dropped dates", drop)
        for ci, ctrl in enumerate(CONTROLS):
            for r in [2.2, 1.0]:
                result = adversary(tables, ci, r, drop)
                if result is None:
                    print(ctrl, r, "not reached")
                    continue
                k, ratio, ids, dates = result
                print(
                    ctrl,
                    r,
                    k,
                    "dates",
                    dates,
                    "ratio",
                    round(ratio, 5),
                    "lines",
                    sorted(ids),
                    end=" ",
                )
                if mode != "stretch":
                    replay = [s.replay(ids)[ci] for s in selections]
                    z = [x for x in replay if min(x[2:]) > 0]
                    print("rebuilt", len(z), round(fit(z), 5))
                else:
                    print("whole stretches")
    random_deletions(selections)
    screens(by, st)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
