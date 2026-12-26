"""What if only a subset of the marked pairs had two sources?"""

from dataclasses import replace
from pathlib import Path
import sys
import numpy as np
from audit import rebuild, BIN, MS, T
from bounds import better
from edits import trial, change
from field import Audio
from geometry import assemble
from joint_edits import direct
from protection import keep, lags, contrasts
from records import roster, pairs


def witnesses(rng, st, p, w, o, peers, others, e):
    if p.best:
        assert direct(w, o, others)
        return w, o, "unchanged"
    counts = (len(w.clock), len(o.clock))

    def options():
        for k in range(-16 * e, 16 * e + 1):
            yield (
                "whole",
                tuple(
                    np.full(n, k * sgn * MS // 16, dtype=np.int64)
                    for n, sgn in zip(counts, (-1, 1))
                ),
            )
        for k in range(2000):
            if k % 2 == 0:
                yield (
                    "uniform",
                    tuple(
                        np.rint(rng.uniform(-e, e, n) * MS).astype(np.int64)
                        for n in counts
                    ),
                )
            else:
                yield "corner", tuple(rng.choice([-e * MS, e * MS], n) for n in counts)

    for mode, adjust in options():

        def moved(c, delta):
            return replace(
                c,
                clock=tuple(
                    t + max(-e * MS, min(e * MS, int(a)))
                    for t, a in zip(c.clock, delta)
                ),
            )

        x, y = moved(w, adjust[0]), moved(o, adjust[1])
        if min(*x.gaps, *y.gaps) <= 0 or st.stage(w.tag, x.a / T) != "descent":
            continue
        q = trial(
            p,
            change(p.w, [t / T for t in x.clock]),
            change(p.o, [t / T for t in y.clock]),
            peers,
        )
        if q is not None and q.best and direct(x, y, others):
            return x, y, mode
    return None


def check_attainable(data, rng, ps, exact, possible, e):
    ids = {c.line: c for group in exact.values() for c in group}
    successes = {}
    for p in ps:
        if p.o.line not in possible:
            continue
        peers = [
            c
            for c in data.by[p.tag]
            if c.wearer
            and c.line != p.w.line
            and c.start <= p.o.end + 3
            and c.end >= p.o.start - 3
        ]
        w, o = ids[p.w.line], ids[p.o.line]
        z = witnesses(rng, data.st, p, w, o, peers, [ids[c.line] for c in peers], e)
        if z:
            u, v, mode = z
            successes[u.line] = (u, v)

            def cell(a, b):
                return (1 if b.a > a.a else -1, abs(b.a - a.a) // BIN)

            print(
                "  ",
                u.line,
                mode,
                "signed bin",
                cell(w, o),
                "to",
                cell(u, v),
                "change",
                cell(w, o) != cell(u, v),
            )
        else:
            print("  ", w.line, "no witness found")
    survived = []
    for w, o in successes.values():
        peers = [
            successes[c.line][0] if c.line in successes else c
            for c in exact[w.tag]
            if c.role and c.line != w.line and c.a <= o.b + 3 * T and c.b >= o.a - 3 * T
        ]
        if direct(w, o, peers):
            survived.append(w.line)
    print(
        "individual then simultaneous",
        len(successes),
        len(survived),
        "of",
        len(possible),
    )


def anchors(data, ps, e):
    pp = pairs(roster(data.by))
    s07 = {o.line for w, o in data.candidates()}
    apr = {p.o.line for p in ps if p.line in {2675, 2684}}
    yield "stereo", s07
    yield "reciprocal", apr
    yield "either", s07 | apr
    ds = {c.line: lags(data, c) for w, o in data.candidates() for c in [w, o]}
    for rule in ["raw", "audio", "tight", "flag", "both"]:
        g, d, _, _ = contrasts(pp, ds, rule, True)
        yield rule + " gap", g
        yield rule + " union", g | d
        stable = set()
        for p in ps:
            w, o = p.w, p.o
            a, b = keep(o, w, rule), keep(w, o, rule)
            if min(a.sum(), b.sum()) < 3:
                continue
            delta = np.abs(np.subtract.outer(np.array(w.t)[a], np.array(o.t)[b]))
            if ((delta >= 0.001 + 0.002 * e) & (delta < 0.020 - 0.002 * e)).any():
                stable.add(o.line)
        assert stable <= g
        if e:
            yield rule + " stable gap", stable


def main(root):
    data = Audio(root)
    ps = [p for p in assemble(data.by, data.st) if p.down]
    ids = {p.o.line for p in ps}
    assert len(ids) == len(ps) == 42
    rng = np.random.default_rng(201325)
    exact = rebuild(root)
    for e in [0, 1, 2]:
        if e:
            possible = {
                p.o.line
                for p in ps
                if better(p, [c for c in data.by[p.tag] if c.wearer], e / 1000) < 20
            }
        else:
            possible = {p.o.line for p in ps if p.best}
        k = len(possible)
        print("ms", e, "at most", k, "minimum removals", len(ids) - 2 * k + 1)
        print(
            "required subset, N, possible, certified outside, most favorable larger fraction, majority open"
        )
        for key, z in anchors(data, ps, e):
            chosen = z & ids
            n = len(chosen - possible)
            print(
                " ", key, len(chosen), len(chosen & possible), n, f"{k}/{k + n}", k > n
            )
        if e:
            check_attainable(data, rng, ps, exact, possible, e)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
