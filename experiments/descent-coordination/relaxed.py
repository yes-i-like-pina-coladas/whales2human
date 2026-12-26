"""How do weaker alerts compare with the manually selected 136 example?"""

from pathlib import Path
import sys
import numpy as np
from field import Audio
from tails import ANCHOR, alignment, leave_one, peak, snippets
from replacement import estimates, MS
from chain import segments, transfer, long_score, CANDIDATE, PRE, POST
from chain_rivals import match, summary
from residual import fraction
from geometry import assemble
from edits import change
from records import pairs, roster

ALERTS = [
    (93, 92, 4, 4, [-3.2969]),
    (140, 141, 4, 1, [2.43333]),
    (190, 189, 3, 3, [13.78397, 15.1923]),
    (137, 136, 4, 3, [None]),
]


def report(x, at, refs, u):
    for ch in [0, 1]:
        query = x[at - PRE : at + POST, ch]
        for kind, sigs in [("parent", [u]), ("other", refs)]:
            v = np.stack([summary(match(query, y[:, ch])) for y in sigs])
            print(
                "  ",
                ch,
                kind,
                "signed,abs,1.25%,4%,factor at best 4%",
                v[:, :4].max(axis=0).round(4),
                round(v[v[:, 3].argmax(), 4], 4),
            )


def inspect(data, a, b, i, j, shifts):
    w, o = data.cs[a], data.cs[b]
    assert w.wearer and not o.wearer
    u, centers = segments(data, w)
    i -= 1
    j -= 1
    idx = ANCHOR + data.index(w, o.t[j]) - centers[i]
    refs = np.delete(snippets(data, o)[0], j, axis=0)
    x = u[i]
    pred = leave_one(u, alignment(u), i)
    y = x - pred
    h = transfer(u, i, 8)
    pos, cc = long_score(x, refs, h)
    print(
        "S07",
        a,
        b,
        i + 1,
        j + 1,
        "parent ms before mark",
        round((idx - ANCHOR) / MS, 5),
    )
    print(
        "    parent us",
        estimates(x, ANCHOR).round(4),
        "probe us",
        np.stack([estimates(r, ANCHOR) for r in refs]).round(4),
    )
    print(
        "    spatial scan offsets ms",
        np.round((pos - idx) / MS, 4),
        "scores",
        cc.round(4),
    )
    for shift in [0, *shifts]:
        if shift is None:
            shift = CANDIDATE / MS - (o.t[j] - o.start) * 1000
        at = idx + round(shift * MS)
        assert at > PRE and at + POST <= len(x)
        here = peak(y, at, 42)
        loc, score = long_score(x, refs, h, at - 42, at + 43)
        print(
            "  shift ms",
            round(shift, 5),
            "fit",
            round(fraction(x, pred, at)[-1], 5),
            "local peak rel ms",
            round((here - at) / MS, 5),
        )
        print(
            "    filtered",
            estimates(x, at).round(4),
            "residual",
            estimates(y, at).round(4),
            "peak",
            estimates(y, here).round(4),
        )
        print(
            "    nearby maxima offset ms",
            ((loc - idx) / MS).round(4),
            "scores",
            score.round(4),
        )
        report(y, at, refs, x)
        t = list(o.t)
        t[j] += shift / 1000
        c = change(o, t)
        by = {**data.by, w.tag: [c if r.line == b else r for r in data.by[w.tag]]}
        ps = assemble(by, data.st)
        z = [p for p in ps if p.w.line == a and p.o.line == b]
        print(
            "    starts ms apart",
            round(abs(c.start - w.start) * 1000, 4),
            "all near",
            len(pairs(roster(by))),
            "pair rank (#better, choices, top)",
            [
                (
                    int(sum(p.scores > p.scores[p.actual] + 1e-10)),
                    len(p.scores),
                    bool(p.best),
                )
                for p in z
            ],
            "all top down,other",
            sum(p.best for p in ps if p.down),
            sum(p.best for p in ps if not p.down),
        )


if __name__ == "__main__":
    data = Audio(Path(sys.argv[1]))
    for args in ALERTS:
        inspect(data, *args)
