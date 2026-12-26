"""Post-selection alternatives. Coda counts are distinct from acoustic types."""

from collections import defaultdict
from pathlib import Path
import sys
import numpy as np
from records import Stages, roster, check, calls
from geometry import assemble, interval, weights
from onset import exposures

NAMES = ("wearer 5", "other 5", "any 5", "both 5", "3 and 5")


def which(a, b):
    a, b = np.broadcast_arrays(a, b)
    return np.stack(
        (
            a == 5,
            b == 5,
            (a == 5) | (b == 5),
            (a == 5) & (b == 5),
            ((a == 5) & (b == 3)) | ((a == 3) & (b == 5)),
        ),
        axis=-1,
    ).astype(float)


def side(events, stage, fix=False, local=False):
    """For each onset, count options under the specified rotations."""
    result = {}
    for down in (True, False):
        subset = [c for c in events if stage(c) == down]
        if not subset:
            continue
        n = len(subset)
        offsets = (
            [0] if fix else (np.unique(np.arange(-2, 3) % n) if local else np.arange(n))
        )
        vals = np.array([c.n for c in subset])
        for i, c in enumerate(subset):
            result[c.line] = down, vals[(i + np.array(offsets)) % n]
    return result


def rotate(ss, st, draws=19999, local=False, fixed=""):
    rng = np.random.default_rng(250325)
    observed = np.zeros((2, 5))
    expect = np.zeros_like(observed)
    simulations = np.zeros((2, draws, 5))
    cnt = np.zeros(2, dtype=int)
    diag = defaultdict(lambda: np.zeros((2, 5)))
    cross = 0
    for s in ss:

        def stage(c):
            x = st.stage(s.tag, c.start)
            if x != "unknown":
                return x == "descent"

        wearer_entries = side(s.wear, stage, fixed == "w", local)
        other_entries = side(s.other, stage, fixed == "o", local)
        keys = {}

        def sample(role, down, choices):
            key = role, down
            if key not in keys:
                keys[key] = rng.integers(len(choices), size=draws)
            return choices[keys[key]]

        for w, o in s.close():
            if w.line not in wearer_entries or o.line not in other_entries:
                continue
            dw, wa = wearer_entries[w.line]
            do, oa = other_entries[o.line]
            cross += dw != do
            i = int(not dw)
            cnt[i] += 1
            obs = which(w.n, o.n)
            pred = which(wa[:, None], oa[None, :]).mean(axis=(0, 1))
            observed[i] += obs
            expect[i] += pred
            if dw:
                diag[st.group[s.tag]] += np.stack([obs, pred])
            simulations[i] += which(sample("w", dw, wa), sample("o", do, oa))
    print(
        "local", local, "fixed", fixed or "neither", "n", cnt, "opposite stages", cross
    )
    if not local and not fixed:
        for group, (a, b) in sorted(diag.items()):
            print(group, "down", a.astype(int), "expected", b.round(3))
    for k in range(2):
        assert np.max(abs(simulations[k].mean(axis=0) - expect[k])) < 0.16
        lo, hi = np.percentile(simulations[k], [2.5, 97.5], axis=0)
        p = (1 + (simulations[k] >= observed[k]).sum(axis=0)) / (draws + 1)
        print(
            ["down", "other"][k],
            "actual",
            observed[k].astype(int),
            "expected",
            expect[k].round(3),
            "95% span",
            lo.astype(int),
            hi.astype(int),
            "upper tail",
            p.round(5),
        )
    return cnt, observed, expect, simulations


def count_control(ss, st):
    obs = np.zeros((2, 5))
    alt = np.zeros_like(obs)
    n = np.zeros(2)
    for s in ss:
        m = exposures(s)
        a = np.array([c.n for c in s.wear])
        b = np.array([c.n for c in s.other])
        y = which(a[:, None], b[None, :])
        for i in [0, 1]:

            def phase(c):
                x = st.stage(c.tag, c.start)
                return x != "unknown" and (x != "descent") == i

            ready = np.array([phase(c) for c in s.wear])[:, None]
            ready = (
                ready
                & np.array([st.stage(c.tag, c.start) != "unknown" for c in s.other])[
                    None, :
                ]
            )
            v = m["observed"] * ready
            w = m["block1"] * ready
            if v.sum():
                assert w.sum() > 0
                n[i] += v.sum()
                obs[i] += (v[..., None] * y).sum(axis=(0, 1))
                alt[i] += (w[..., None] * y).sum(axis=(0, 1)) * v.sum() / w.sum()
    print("same counts, one-second exposure weights in each stretch and stage")
    for k in range(2):
        print(
            ["down", "other"][k],
            int(n[k]),
            "actual",
            obs[k].astype(int),
            "expected",
            alt[k].round(3),
        )


def matches(a, b, z, r):
    """Maximum non-crossing cardinality by greedily matching earliest endpoints."""
    n, m = len(a), len(b)
    x = np.arange(len(z))
    i = np.zeros(len(z), int)
    j = i.copy()
    count = i.copy()
    for _ in range(n + m):
        live = x[(i < n) & (j < m)]
        if not len(live):
            break
        gap = a[i[live]] - b[j[live]] - z[live]
        i[live] += gap <= r + 1e-10
        j[live] += gap >= -r - 1e-10
        count[live] += abs(gap) <= r + 1e-10
    return count


def alignment(ps, r=0.010):
    actual = []
    expected = []
    for p in ps:
        a, b = p.w.rel[1:], p.o.rel[1:]
        n = matches(a, b, p.offsets, r)
        v = np.column_stack(
            [
                n / min(len(a), len(b)),
                abs(a[-1] - b[-1] - p.offsets) <= r + 1e-10,
                n >= 2,
            ]
        )
        actual.append(v[p.actual])
        expected.append(v.mean(axis=0))
    y = np.array(actual)
    f = np.array(expected)
    sub = np.array([p.down for p in ps])
    print(
        "tolerance", r, "down and other: non-initial fraction, last hit, two-plus hits"
    )
    for q in (sub, ~sub):
        print(
            "n",
            sum(q),
            "observed sums",
            y[q].sum(axis=0).round(3),
            "expected",
            f[q].sum(axis=0).round(3),
        )
    for name, args in [("down", (True, False)), ("contrast", (True, True))]:
        groups, m = weights(ps, *args)
        for sweep, vals in zip(["fraction", "last", "two-plus"], (m @ (y - f)).T):
            print(name, sweep, interval(vals))


def main(root):
    check(root)
    st = Stages()
    by = calls(root)
    ss = roster(by)
    print("columns", NAMES)
    for local, fixed in ((False, ""), (True, ""), (False, "w"), (False, "o")):
        rotate(ss, st, local=local, fixed=fixed)
    count_control(ss, st)
    ps = assemble(by, st)
    print("50 ms bins")
    alignment(ps)
    alignment(ps, 0.020)
    print("150 ms bins")
    alignment(assemble(by, st, 0.15))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
