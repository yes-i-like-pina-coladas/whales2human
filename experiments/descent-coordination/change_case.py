"""What if mark 3 on 136 moves? The source file and the primary result stay fixed."""

from pathlib import Path
import sys
import numpy as np
from field import Audio, keystr
from acoustics import assess, extract, measure, group_key
from profiles import profiles, Reference, rolekey
from local import local
from geometry import assemble, brief
from edits import trial, change
from chain import MS, CANDIDATE


def main(root):
    data = Audio(root)
    ps = assemble(data.by, data.st)
    (p,) = [v for v in ps if v.line == 137]
    w, o = p.w, p.o
    peers = [c for c in data.by[p.tag] if c.wearer and c.line != w.line]
    x, y = data.read(w)
    refs = data.references(w.rec, o.start)
    ref = Reference(data)
    for shift in [
        o.t[-1] - o.start,
        CANDIDATE / (1000 * MS),
        0.301775,
        0.304933333333333,
    ]:
        b = change(o, [*o.t[:2], o.start + shift])
        q = trial(p, w, b, peers)
        assert q is not None
        print(
            "last ms, gaps ms, better, choices, gain, top",
            round(shift * 1000, 5),
            np.round(np.array(b.gaps) * 1000, 5),
            sum(q.scores > q.scores[q.actual] + 1e-10),
            len(q.scores),
            round(q.gain, 6),
            q.best,
        )
        times = np.sort(np.array(w.t + b.t))
        truth = group_key([t in w.t for t in times])
        marks = [data.index(w, t) for t in times]
        pulses = measure([extract(x, y, k) for k in marks])
        out = assess(pulses, times, refs)
        r = local(pulses, times, out, truth)
        print(
            "  closest cross-ms",
            round(np.min(abs(np.subtract.outer(w.t, b.t))) * 1000, 5),
        )
        print(
            "  relative label, joint, continuation, lag, shape L/R, local agreement, echo, strict",
            *[
                keystr(v)
                for v in (truth, out["A"], out["B"], r["lag"], r["first"], r["second"])
            ],
            r["success"],
            out["copy"],
            keystr(out["strict"]),
        )
        ok = min(np.diff(times)) >= 0.016
        print(
            "  16ms eligibility",
            ok,
            "wearer=1",
            rolekey([t in w.t for t in times]),
            "long all, past (out-of-rule diagnostic if false)",
        )
        for radius in (240, 42):
            z, active, d = profiles(y, np.array(marks), radius)
            print(
                "  radius",
                radius,
                *[
                    rolekey(ref.compare(z, w.rec, times[0], r=radius, past=past)[0])
                    for past in [False, True]
                ],
            )
        if np.isclose(shift, CANDIDATE / 120000, atol=1e-8):
            print("  single alternate in whole sample")
            brief([q if pp.line == p.line else pp for pp in ps])


if __name__ == "__main__":
    main(Path(sys.argv[1]))
