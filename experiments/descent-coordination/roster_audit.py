"""Join constructive lower bounds and proven exclusions for all 42 episodes."""

from fractions import Fraction as F
import sys
from pathlib import Path
import numpy as np
from field import Audio
from records import pairs, roster
from paths import counterparts
from audit import scalar, rebuild, T, MS
from geometry import assemble
from gradient import proof
from rank_check import cert
from limit import flat, collision, replay_witnesses
from subset import anchors
from ties import exact


def ranks(w, o, peers):
    values = scalar(w, o, [w, *peers])
    observed = exact(w.clock, o.clock)
    better = 0
    for d, score in values.items():
        v = exact(w.clock, tuple(t + d for t in o.clock))
        assert abs(float(v) - score) < 1e-12
        better += int(v > observed + F(1, 10**10))
    return better, len(values)


def main(root):
    data = Audio(root)
    ps = [p for p in assemble(data.by, data.st) if p.down]
    full = {p.line: p for p in assemble(data.by, data.st, band=0.15) if p.down}
    stereo = {w.line for w, o in data.candidates()}
    views = list(counterparts(data.by, data.st, pairs(roster(data.by))))
    matched = {w.line for w, o, u, v, k in views}
    assert {w.line for w, o, u, v, k in views if k} == {2675, 2684}
    rebuilds = rebuild(root)
    ids = {c.line: c for group in rebuilds.values() for c in group}
    assert proof(ids[2276], ids[2277])
    collision(ids[3189], ids[3190], rebuilds[ids[3189].tag])
    flat_case = flat(ids[1855], ids[1856])
    assert flat_case is not None
    opts = replay_witnesses(root, rebuilds, {(2, 1855): flat_case})
    chosen = {}
    counts = {}
    for e in [0, 1, 2]:
        selected = set()
        for p in ps:
            term = opts[e]
            w0, o0 = ids[p.w.line], ids[p.o.line]
            w, o = term.get(p.line, (w0, o0))
            peers = [
                term[c.line][0] if c.line in term else c
                for c in rebuilds[w.tag]
                if c.role
                and c.line != w.line
                and c.a <= o.b + 3 * T
                and c.b >= o.a - 3 * T
            ]
            k, n = ranks(w, o, peers)
            counts[e, p.line] = (k, n)
            if not e:
                assert n == len(p.scores) and (k * 10 < n) == p.best
            if k * 10 < n:
                selected.add(o.line)
            elif (p.line, e) not in [(2276, 1), (3189, 2)]:
                assert cert(w0, o0, rebuilds[w.tag], e * MS) >= 20
        chosen[e] = selected
        print(
            "all simultaneously scorable",
            len(ps),
            "ms",
            e,
            "maximum",
            len(selected),
            "minimum removals",
            len(ps) - 2 * len(selected) + 1,
        )
        if e:
            assert selected == {o.line for w, o in opts[e].values()}
        for name, ids_req in anchors(data, ps, e):
            fixed = {p.o.line for p in ps} & ids_req
            must_miss = len(fixed - selected)
            print(
                "  required",
                name,
                len(fixed),
                "possible",
                len(fixed & selected),
                "largest fraction",
                f"{len(selected)}/{len(selected) + must_miss}",
            )
    print(
        "Scores of the original successes, full signed range, minimum separation and cross-view coverage"
    )
    for p in ps:
        if p.best:
            q = full[p.line]
            print(
                p.tag,
                p.group,
                p.stretch,
                p.line,
                p.o.line,
                p.w.n,
                p.o.n,
                round(q.chance, 5),
                q.best,
                round(1000 * np.min(abs(np.subtract.outer(p.w.t, p.o.t))), 3),
                "stereo",
                p.line in stereo,
                "both on another tag",
                p.line in matched,
            )
    print(
        "tag group w o choices better score gain possible0 possible1 possible2 better1 choices1 better2 choices2"
    )
    for p in ps:
        k, n = counts[0, p.line]
        print(
            p.tag,
            p.group,
            p.line,
            p.o.line,
            n,
            k,
            f"{p.scores[p.actual]:.6f}",
            f"{p.gain:.6f}",
            *(int(p.o.line in chosen[e]) for e in [0, 1, 2]),
            *counts[1, p.line],
            *counts[2, p.line],
        )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
