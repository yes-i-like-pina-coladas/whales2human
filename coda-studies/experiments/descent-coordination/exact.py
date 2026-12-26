"""Integrate local onset rotations over intervals, then convolve discrete counts."""

from collections import defaultdict
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import brentq
from scipy.special import logsumexp
from records import Stages, check, SEVEN
from audit import T, MS, rebuild, group

RADIUS = 150 * MS


def rotation(cuts, width):
    """cuts is a sequence of (left, length, stage) on a clock circle in ticks."""
    change = defaultdict(lambda: [0, 0])
    change[0]
    change[width]
    for x, n, kind in cuts:
        for i, j in [(x, min(width, x + n)), (0, x + n - width)]:
            if j > i:
                change[i][kind] += 1
                change[j][kind] -= 1
    lengths = defaultdict(int)
    down = other = last = 0
    for t, (a, b) in sorted(change.items()):
        if t > last:
            lengths[down, other] += t - last
        last = t
        down += a
        other += b
    assert down == other == 0 and sum(lengths.values()) == width
    return {k: v / width for k, v in lengths.items()}


def distribution(gs, origin, width):
    blocks = defaultdict(list)
    for g in gs:
        for c in g:
            if c.role:
                continue
            begin = ((c.a - origin) // width) * width + origin
            for w in g:
                if not w.role:
                    continue
                left = max(w.a - RADIUS, begin)
                right = min(w.a + RADIUS, begin + width)
                if right > left:
                    blocks[begin].append(
                        ((left - c.a) % width, right - left, int(w.phase != "descent"))
                    )
    law = np.ones((1, 1))
    for cuts in blocks.values():
        sub = rotation(cuts, width)
        m, n = law.shape
        z = np.zeros((m + max(k for k, col in sub), n + max(col for k, col in sub)))
        for (i, j), v in sub.items():
            z[i : i + m, j : j + n] += v * law
        law = z
    assert np.isclose(law.sum(), 1)
    return law


def mixed(laws):
    out = np.zeros(np.max(np.array([z.shape for z in laws]), axis=0))
    for z in laws:
        out[: z.shape[0], : z.shape[1]] += z / len(laws)
    return out


def marginals(law):
    z = np.indices(law.shape)
    all_counts = np.bincount(z.sum(axis=0).ravel(), weights=law.ravel())
    return all_counts, law.sum(axis=1), law.sum(axis=0)


def conditional(law, total):
    counts = np.arange(law.shape[0])
    j = total - counts
    ok = (0 <= j) & (j < law.shape[1])
    out = np.zeros(len(counts))
    out[ok] = law[counts[ok], j[ok]]
    if out.sum() == 0:
        raise ValueError(f"Zero probability for {total} near pairs")
    return out / out.sum()


def combine(seq):
    p = np.array([1.0])
    for q in seq:
        p = np.convolve(p, q)
    assert abs(p.sum() - 1) < 1e-10
    return p / p.sum()


def describe(p, n):
    mean = np.arange(len(p)) @ p
    low, high = np.searchsorted(np.cumsum(p), [0.025, 0.975])
    return f"observed={n} mean={mean:.6f} span={low}..{high} lower={sum(p[: n + 1]):.7g} upper={sum(p[n:]):.7g}"


def tilt(p, logk):
    idx = p > 0
    q = np.zeros_like(p)
    v = np.log(p[idx]) + np.flatnonzero(idx) * logk
    q[idx] = np.exp(v - logsumexp(v))
    return q


def inference(p, n):
    count = np.arange(len(p))

    def solve(fn):
        return np.exp(brentq(lambda r: fn(tilt(p, r)), -30, 30))

    k = solve(lambda q: q @ count - n)
    lo = solve(lambda q: sum(q[n:]) - 0.025)
    hi = solve(lambda q: sum(q[: n + 1]) - 0.025)
    critical = np.flatnonzero(np.cumsum(p[::-1])[::-1] <= 0.05)
    cutoff = critical[0] if len(critical) else len(p)
    print("tilt MLE and central 95%", np.round([k, lo, hi], 5), "reject from", cutoff)
    print(
        "conditional rejection chances for 1, 1.5, 2.2, 3, 5",
        np.round(
            [sum(tilt(p, np.log(x))[cutoff:]) for x in [1.0, 1.5, 2.2, 3.0, 5.0]], 5
        ),
    )
    return k, lo, hi


def main(root):
    check(root)
    st = Stages()
    dates = defaultdict(list)
    for g in group(rebuild(root)):
        dates[g[0].tag].append(g)
    observed = {
        tag: sum(
            (
                np.array([w.phase == "descent", w.phase != "descent"], int)
                for g in seq
                for w in g
                if w.role
                for o in g
                if not o.role and abs(w.a - o.a) < RADIUS
            ),
            np.zeros(2, int),
        )
        for tag, seq in dates.items()
    }
    for width in [T, T // 2, 2 * T]:
        print("width", width / T)
        laws = {
            tag: [distribution(seq, q, width) for q in range(0, width, T // 10)]
            for tag, seq in dates.items()
        }
        tables = {tag: mixed(seq) for tag, seq in laws.items()}
        margins = {tag: marginals(z) for tag, z in tables.items()}
        fixed = {tag: conditional(tables[tag], observed[tag].sum()) for tag in SEVEN}
        alltotal = combine(margins[tag][0] for tag in dates)
        print("all dates", describe(alltotal, sum(v.sum() for v in observed.values())))
        expected = {T: 86.17952, T // 2: 98.62168, T * 2: 64.43695}
        assert abs(np.arange(len(alltotal)) @ alltotal - expected[width]) < 1e-6
        for j in (0, 1):
            print(
                "seven",
                ["descent", "other"][j],
                describe(
                    combine(margins[tag][j + 1] for tag in SEVEN),
                    sum(observed[tag][j] for tag in SEVEN),
                ),
            )
        y = combine(fixed.values())
        print("given totals", describe(y, 32))
        inference(y, 32)
        if width == T:
            for tag in SEVEN:
                print(
                    tag,
                    "given",
                    observed[tag].sum(),
                    describe(fixed[tag], observed[tag][0]),
                )
            for i in range(10):
                mix = combine(
                    conditional(laws[tag][i], observed[tag].sum()) for tag in SEVEN
                )
                print("origin", i / 10, describe(mix, 32))
        if width == T:
            for name in sorted(set(st.group[tag] for tag in dates)):
                remain = [tag for tag in dates if st.group[tag] != name]
                sel = [tag for tag in SEVEN if tag in remain]
                print(
                    "drop",
                    name,
                    "all",
                    describe(
                        combine(margins[tag][0] for tag in remain),
                        sum(observed[tag].sum() for tag in remain),
                    ),
                )
                if len(sel) < 7:
                    print(
                        "  given",
                        describe(
                            combine(fixed[tag] for tag in sel),
                            sum(observed[tag][0] for tag in sel),
                        ),
                    )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
