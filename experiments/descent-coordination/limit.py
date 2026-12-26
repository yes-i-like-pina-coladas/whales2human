"""Bounds and explicit clocks for three unresolved fixed-membership cases."""

from dataclasses import replace
from fractions import Fraction as F
from pathlib import Path
import sys
import numpy as np
from audit import scalar, rebuild, T, MS, STEP, BIN
from records import Stages, calls, check
from ties import exact
from rank_check import cert
from joint_edits import direct
from geometry import assemble
from subset import witnesses
from bounds import better


def rank(w, o):
    q = scalar(w, o, [w])
    vals = {j: exact(w.clock, tuple(t + j for t in o.clock)) for j in q}
    assert max(abs(q[d] - float(v)) for d, v in vals.items()) < 1e-12
    a = sum(val > vals[0] + F(1, 10**10) for val in vals.values())
    b = sum(val > vals[0] for val in vals.values())
    return (
        a,
        len(vals),
        b,
        sum(abs(val - vals[0]) <= F(1, 10**10) for val in vals.values()),
    )


def collision(w, o, peers):
    k = cert(w, o, peers, 2 * MS)
    base = o.a - w.a
    assert 4 * MS < base < BIN - 4 * MS
    # In absolute arrival offset units one entire 4 ms collision window
    # survives throughout. The exclusion adjacent to zero is extra.
    centre = (w.clock[1] - w.a) - (o.clock[1] - o.a)
    assert 12 * MS < centre < BIN - 10 * MS
    hi = BIN // STEP - 4 * MS // STEP
    print(
        w.line,
        "collision center ms",
        round(centre / MS, 6),
        "max available",
        hi,
        "better by rational check",
        k,
        "excluded",
        10 * k >= hi,
    )
    assert 10 * k >= hi


def flat(w, o):
    def slope(e):
        return (
            2 * F(1, 5 * (w.gaps[2] + 2 * e))
            + F(1, o.gaps[1] + 2 * e)
            - F(1, o.gaps[2] - 2 * e)
        )

    print(
        w.line,
        "slope sign at 0/2 ms",
        *[round(float(slope(a) * MS / 2), 8) for a in [0, 2 * MS]],
    )
    assert slope(0) > 0 and slope(2 * MS) < 0
    a, b = 0, 2 * MS
    while b - a > 1:
        m = (a + b) // 2
        if slope(m) > 0:
            a = m
        else:
            b = m
    hit = None
    for e in [2 * MS, b]:
        nom = list(o.clock)
        nom[1] -= e
        nom[2] += e
        nom[3] -= e
        y = replace(o, clock=tuple(nom))
        exact_gap = F(2, 5) / (F(1, y.gaps[2]) - F(1, y.gaps[1]))
        g = round(exact_gap)
        a = (exact_gap - w.gaps[2]) / 2
        if abs(a) <= 2 * MS:
            t = list(w.clock)
            t[2] -= a
            t[3] += a
            fractional = replace(w, clock=tuple(t))
            h, n, s, m = rank(fractional, y)
            print(
                "  exact fractional clock. better, choices, strictly better, tied",
                h,
                n,
                s,
                m,
            )
            if s * 10 < n:
                assert direct(fractional, y, [])
                hit = fractional, y
        delta = g - w.gaps[2]
        print(
            "  bound ms",
            round(e / MS, 10),
            "needed change to interval ms",
            round(delta / MS, 10),
        )
        if abs(delta) > 2 * e:
            continue
        for jitter in [0, -T // 10**6, T // 10**6]:
            t = list(w.clock)
            t[2] -= delta // 2
            t[3] += delta - delta // 2 + jitter
            x = replace(w, clock=tuple(t))
            feasible = max(abs(i - j) for i, j in zip(w.clock, x.clock)) <= 2 * MS
            h, n, s, m = rank(x, y)
            print(
                "  microsecond offset",
                int(jitter // (T // 10**6)),
                "within 2 ms",
                feasible,
                "better, choices, strictly better ignoring tolerance, tied",
                h,
                n,
                s,
                m,
            )
            if feasible and h * 10 < n:
                assert direct(x, y, [])
                if hit is None:
                    hit = x, y
    return hit


def replay_witnesses(folder, data, extra):
    by = calls(folder)
    st = Stages()
    ps = [p for p in assemble(by, st) if p.down]
    ids = {c.line: c for group in data.values() for c in group}
    rng = np.random.default_rng(201325)
    all_opts = {0: {}}
    for e in [1, 2]:
        opts = {}
        for p in ps:
            wear = [c for c in by[p.tag] if c.wearer]
            if better(p, wear, e / 1000) >= 20:
                continue
            peers = [
                c
                for c in wear
                if c.line != p.line
                and c.start <= p.o.end + 3
                and c.end >= p.o.start - 3
            ]
            w, o = ids[p.w.line], ids[p.o.line]
            z = witnesses(rng, st, p, w, o, peers, [ids[c.line] for c in peers], e)
            if z is None:
                z = extra.get((e, p.line))
            if z:
                opts[p.line] = z[:2]
        good = []
        for x, y in opts.values():
            assert st.stage(x.tag, x.a / T) == "descent"
            for c in (x, y):
                assert min(c.gaps) > 0 and all(
                    abs(t - u) <= e * MS for t, u in zip(c.clock, ids[c.line].clock)
                )
            peers = [
                opts[c.line][0] if c.line in opts else c
                for c in data[x.tag]
                if c.role
                and c.line != x.line
                and c.a <= y.b + 3 * T
                and c.b >= y.a - 3 * T
            ]
            if direct(x, y, peers):
                good.append(x.line)
        print(e, "ms simultaneous numerical witnesses", len(good), sorted(good))
        assert len(good) == len(opts)
        all_opts[e] = opts
    return all_opts


def main(root):
    check(root)
    data = rebuild(root)
    ids = {c.line: c for group in data.values() for c in group}
    for line in (1855, 2276, 3189):
        x, y = ids[line], ids[line + 1]
        assert not any(
            c.role
            and c.line != line
            and c.a <= y.b + 2 * T + BIN
            and c.b >= y.a - 2 * T - BIN
            for c in data[x.tag]
        )
    collision(ids[3189], ids[3190], data[ids[3189].tag])
    hit = flat(ids[1855], ids[1856])
    replay_witnesses(root, data, {(2, 1855): hit})


if __name__ == "__main__":
    main(Path(sys.argv[1]))
