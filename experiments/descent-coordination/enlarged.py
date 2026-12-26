"""Wider cross-view match and the PR 789 maximum-gap alternative."""

from collections import Counter
import itertools
from pathlib import Path
import sys
import numpy as np
from records import Stages, calls, check, roster, pairs, PRIMARY
from geometry import assemble, weights, interval


def broad(by, st, pp):
    for tag in PRIMARY:
        primary = [(w, o) for s, w, o in pp if s.tag == tag]
        for tag2 in sorted(k for k in by if k != tag and st.date[k] == st.date[tag]):
            links = [
                (a, b)
                for a, b in itertools.product(by[tag], by[tag2])
                if a.n == b.n
                and a.n >= 3
                and a.complete
                and b.complete
                and all(abs(x - y) <= 0.002 + 1e-10 for x, y in zip(a.gaps, b.gaps))
            ]
            peaks = Counter(round(b.start - a.start) for a, b in links).most_common()
            if (
                not peaks
                or peaks[0][1] < 5
                or (len(peaks) > 1 and peaks[0][1] == peaks[1][1])
            ):
                print(tag, tag2, "unsupported", len(links))
                continue
            shift, votes = peaks[0]
            print(tag, tag2, "raw", len(links), "shift, votes", shift, votes)

            def match(d):
                close = [
                    (x, y)
                    for x, y in links
                    if abs(y.start - x.start - shift - d) <= 1.5
                ]
                used = Counter(x.line for link in close for x in link)
                joined = {
                    x.line: y for x, y in close if used[x.line] == used[y.line] == 1
                }
                both = [
                    (w, o, joined[w.line], joined[o.line])
                    for w, o in primary
                    if w.line in joined and o.line in joined
                ]
                print(
                    "  shift",
                    d,
                    "close",
                    len(close),
                    "unique",
                    len(joined),
                    "any primary role",
                    sum(v.line in joined for pair in primary for v in pair),
                    "both",
                    len(both),
                )
                return both

            matched = match(0)
            match(-30)
            match(30)
            bad = set(c.line for x, y in links if x.wearer and y.wearer for c in [x, y])
            for w, o, u, v in matched:
                ok = (
                    u.wearer is False
                    and v.wearer is True
                    and w.line not in bad
                    and v.line not in bad
                )
                print(
                    "  both",
                    w.line,
                    o.line,
                    u.line,
                    v.line,
                    "reciprocal",
                    ok,
                    st.stage(tag, w.start),
                )
                yield w, o, u, v, ok


def rotated(x):
    return [np.r_[0, np.cumsum(np.roll(x, i))] for i in range(len(x))]


def longest(p):
    z = np.column_stack(
        [np.tile(p.w.rel, (len(p.offsets), 1)), p.offsets[:, None] + p.o.rel]
    )
    distances = np.diff(np.sort(z, axis=1), axis=1).max(axis=1)
    actual = distances[p.actual]
    cyclic = [
        np.diff(np.sort(np.r_[a, b + p.offsets[p.actual]])).max()
        for a, b in itertools.product(rotated(p.w.gaps), rotated(p.o.gaps))
    ]
    return np.array([actual, distances.mean(), np.mean(cyclic)])


def report(ps):
    z = np.stack([longest(p) for p in ps])
    print("Maximum pooled gap, actual and two displacements (intact and gap cycling)")
    for name, args in [
        ("down", (True, False)),
        ("other", (False, False)),
        ("contrast", (True, True)),
    ]:
        grp, m = weights(ps, *args)
        if name != "contrast":
            print(name, len(grp), "ms", np.round((m @ z).mean(axis=0) * 1000, 3))
        for j, label in enumerate(["intact", "cycles"], 1):
            print(
                name, label, "relative reduction", interval(m @ (1 - z[:, 0] / z[:, j]))
            )
    for p, x in zip(ps, z):
        if p.line in [2675, 2684, 137, 143, 72]:
            print("  case", p.line, "ms", np.round(x * 1000, 4))


def main(root):
    check(root)
    st = Stages()
    raw = calls(root, include_unknown=True)
    by = calls(root)
    print(
        "all S19A rows",
        sum(map(len, raw.values())),
        "unknown roles",
        sum(c.wearer is None for seq in raw.values() for c in seq),
    )
    hits = list(broad(raw, st, pairs(roster(by))))
    print("both links, reciprocal", len(hits), sum(k for a, b, c, d, k in hits))
    report(assemble(by, st))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
