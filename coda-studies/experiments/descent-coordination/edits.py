"""Sensitivity to removing, inserting and reassigning clicks, fixed pair denominator."""

from dataclasses import replace
from itertools import combinations
from pathlib import Path
import sys
import numpy as np
from bounds import better
from geometry import assemble, positions, weights, TOL
from pulses import period
from records import Stages, calls, check


def change(c, t):
    t = tuple(sorted(t))
    return replace(
        c, t=t, n=len(t), start=t[0], duration=t[-1] - t[0], gaps=tuple(np.diff(t))
    )


def trial(p, w, o, peers):
    if min(w.n, o.n) < 3 or abs(o.start - w.start) >= 0.15:
        return None
    data, _ = positions(w, o, [w, *peers])
    if data is None:
        return None
    grid, values, i = data
    return replace(p, w=w, o=o, offsets=grid, scores=values, actual=i)


def deletions(w, o, k, first=True):
    ids = [
        (side, m)
        for side, c in enumerate([w, o])
        for m in range(0 if first else 1, c.n)
    ]
    for remove in combinations(ids, k):
        a, b = [
            change(c, [t for m, t in enumerate(c.t) if (s, m) not in remove])
            for s, c in enumerate([w, o])
        ]
        if min(a.n, b.n) >= 3:
            yield a, b


def insertions(w, o, mid=False):
    for side, c in enumerate([w, o]):
        for a, b in zip(c.t, c.t[1:]):
            if b - a < 0.040 - TOL:
                continue
            if mid:
                choices = [(b + a) / 2]
            else:
                choices = a + 0.001 * np.arange(
                    20, int(np.floor((b - a) * 1000 + 1e-6)) - 19
                )
            for x in choices:
                assert a + 0.020 - TOL <= x <= b - 0.020 + TOL
                edited = change(c, (*c.t, x))
                yield (w, edited) if side else (edited, o), min(x - a, b - x)


def swaps(w, o):
    for side, c in enumerate([w, o]):
        if c.n <= 3:
            continue
        for k, t in enumerate(c.t):
            a = change(c, c.t[:k] + c.t[k + 1 :])
            b = change(w if side else o, (*(w if side else o).t, t))
            yield (b, a) if side else (a, b)


def one(p, wear):
    peers = [
        c
        for c in wear
        if c.line != p.w.line and c.start <= p.o.end + 3 and c.end >= p.w.start - 3
    ]
    assert p.best == trial(p, p.w, p.o, peers).best
    results = {}

    def possible(w, o, score):
        if (
            abs(o.start - w.start) > 0.154 + TOL
            or min(w.end, o.end) - max(w.start, o.start) < 0.096 - TOL
        ):
            return False
        return score is None or better(score, [w, *peers], 0.002) < 20

    results["±2ms"] = possible(p.w, p.o, p)
    for name, pairs in [
        ("noninitial", deletions(p.w, p.o, 1, False)),
        ("drop", deletions(p.w, p.o, 1)),
        ("two", deletions(p.w, p.o, 2)),
        ("switch", swaps(p.w, p.o)),
    ]:
        hits = []
        robust = results["±2ms"]
        for w, o in pairs:
            s = trial(p, w, o, peers)
            hits.append(int(s is not None and s.best))
            if name == "drop":
                robust = robust or possible(w, o, s)
        if name == "drop":
            results["drop±2ms"] = robust
        results[name] = (sum(hits), len(hits))
    for mode in ["mid", "all"]:
        a = b = c = d = 0
        for (w, o), g in insertions(p.w, p.o, mode == "mid"):
            z = trial(p, w, o, peers)
            hit = int(z is not None and z.best)
            a += hit
            b += 1
            if g >= 0.080 - TOL:
                c += hit
                d += 1
        results[mode] = (a, b)
        if mode == "all":
            results["wide"] = (c, d)
    return results


def censor(ps, by, flags):
    keep = []
    lost = total = 0
    for p in ps:
        lag = np.array(p.o.t)[:, None] - np.array(p.w.t)
        if flags:
            hits = np.any(
                abs(lag[:, :, None] - period(p.w) * np.arange(1, 6)) <= 0.00035 + TOL,
                axis=(1, 2),
            )
        else:
            hits = np.array(
                [
                    (p.o.line, i + 1) in {(43, 1), (136, 3), (189, 3)}
                    for i in range(p.o.n)
                ]
            )
        total += int(hits.sum())
        if p.o.n - hits.sum() < 3:
            lost += 1
            continue
        q = trial(
            p,
            p.w,
            change(p.o, np.array(p.o.t)[~hits]),
            [c for c in by[p.tag] if c.wearer and c.line != p.w.line],
        )
        if q is None:
            lost += 1
        else:
            keep.append(q)
    groups, m = weights(keep)
    print(
        "timing flags" if flags else "three waveform sites",
        "marks removed, pairs lost, left, top, mean gain",
        total,
        lost,
        len(keep),
        sum(p.best for p in keep),
        round((m @ np.array([p.gain for p in keep])).mean(), 6),
    )


def main(folder):
    check(folder)
    by, st = calls(folder), Stages()
    ps = [p for p in assemble(by, st) if p.down]
    print(
        "pairs, distinct rows", len(ps), len({x.line for p in ps for x in [p.w, p.o]})
    )
    for f in [False, True]:
        censor(ps, by, f)
    out = [one(p, [c for c in by[p.tag] if c.wearer]) for p in ps]
    real = np.array([p.best for p in ps])
    for n in [sum(real), sum(q["±2ms"] for q in out)]:
        print(
            "successes, flips needed, failures to drop", n, 22 - n, len(ps) - 2 * n + 1
        )
    print(
        "drop one non-initial or any, up to two, one removal plus error, midpoint, 1ms min20, min80, switch"
    )
    print(
        "maxima allow no edits. Average shares include every eligible-count edit with invalid edits scored zero."
    )
    y = {}
    for name in [
        "noninitial",
        "drop",
        "two",
        "drop±2ms",
        "mid",
        "all",
        "wide",
        "switch",
    ]:
        z = np.array([q[name] for q in out])
        if z.ndim == 1:
            y[name] = z
            print(name, sum(z))
        else:
            ok = real | (z[:, 0] > 0)
            if name == "two":
                ok |= y["drop"]
            y[name] = ok
            share = z[:, 0] / np.maximum(1, z[:, 1])
            print(
                name,
                sum(ok),
                "hits, possible edits",
                *z.sum(axis=0),
                "mean share all and among failures",
                round(share.mean(), 6),
                round(share[~real].mean(), 6),
            )
    for tag in sorted(set(p.tag for p in ps)):
        ids = np.array([p.tag == tag for p in ps])
        print(tag, sum(ids), sum(real[ids]), *[sum(col[ids]) for col in y.values()])


if __name__ == "__main__":
    main(Path(sys.argv[1]))
