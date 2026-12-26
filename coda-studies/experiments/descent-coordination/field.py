"""Apply the precommitted partition and continuation methods to stereo audio."""

from pathlib import Path
import sys
from collections import Counter
import soundfile as sf
import numpy as np
from records import Stages, calls, pairs, roster, check, stereo_files
from acoustics import (
    FS,
    EDGE,
    filtered,
    extract,
    measure,
    group_key,
    assess,
    continuation,
)


class Audio:
    def __init__(self, root):
        self.root = Path(root)
        check(self.root, True)
        self.by = calls(self.root)
        self.st = Stages()
        self.clips = stereo_files(self.by)
        self.cs = {c.line: c for c in self.by["061b"] if c.line in self.clips}
        self.solo = {}
        self.raw = {}
        self.refs = {}
        self.floor = {}
        for line, c in self.cs.items():
            if c.n < 3 or not c.complete:
                continue
            if any(
                d.line != line and d.start < c.end + 0.050 and c.start < d.end + 0.050
                for d in self.by[c.tag]
            ):
                continue
            self.solo[line] = c
            x, y = self.read(c)
            patches = [extract(x, y, self.index(c, t)) for t in c.t]
            self.raw[line] = np.stack([p[0] for p in patches])
            m = measure(patches)
            if sum(m.valid) >= 3:
                self.refs[line] = m.select(m.valid)
            # Quietest 8 ms patch from the flanks, using no click labels.
            flanks = np.vstack(
                (
                    x[int(0.03 * FS) : int(0.38 * FS)],
                    x[-int(0.38 * FS) : -int(0.03 * FS)],
                )
            )
            blocks = flanks[: len(flanks) // (2 * EDGE) * 2 * EDGE].reshape(
                -1, 2 * EDGE, 2
            )
            self.floor[line] = blocks[np.argmin(np.sum(blocks**2, axis=(1, 2)))]

    def read(self, c):
        f = self.root / "S07" / self.clips[c.line]
        x, fs = sf.read(f, always_2d=True)
        if fs != FS or x.shape[1] != 2 or abs(len(x) - FS * (c.duration + 1)) > 2.5:
            raise ValueError(f"{c.line} crop length or channel mismatch")
        return x, filtered(x)

    @staticmethod
    def index(c, t):
        return round((t - c.start + 0.5) * FS)

    def candidates(self):
        for s, w, o in pairs(roster(self.by)):
            if w.line in self.cs and o.line in self.cs:
                yield w, o

    def references(self, rec, t, exclude=(), past=False):
        return [
            (self.solo[j].wearer, q)
            for j, q in self.refs.items()
            if j not in exclude
            and self.solo[j].rec == rec
            and abs(self.solo[j].start - t) < 30
            and (not past or self.solo[j].end < t)
        ]

    def readpair(self, w, o):
        order = sorted([(t, True) for t in w.t] + [(t, False) for t in o.t])
        t = np.array([v[0] for v in order])
        truth = group_key([v[1] for v in order])
        views = {c.line: self.read(c) for c in (w, o)}
        # Compare actual matching samples in the overlap of the two exports.
        x, z = views[w.line][0], views[o.line][0]
        shift = round((o.start - w.start) * FS)

        def corr(k):
            a, b = x[max(0, k) :], z[max(0, -k) :]
            n = min(len(a), len(b))
            a, b = a[:n].ravel(), b[:n].ravel()
            return float(a @ b / np.sqrt((a @ a) * (b @ b) + 1e-20))

        cc = [corr(shift + k) for k in range(-4, 5)]
        offset = int(np.argmax(cc)) - 4
        # Prefer a single continuously recorded view with generous margins.
        crops = []
        for c in (w, o):
            pos = [self.index(c, v) for v in t]
            data = views[c.line]
            margin = min(min(pos), len(data[0]) - 1 - max(pos))
            if margin >= EDGE:
                crops.append((margin, c.line, [extract(*data, k) for k in pos]))
        flags = []
        if max(cc) < 0.95 or abs(offset) > 2:
            flags.append("alignment")
        if not (w.complete and o.complete):
            flags.append("partial")
        if not crops:
            return dict(
                reason="no-common-crop", truth=truth, t=t, strict=None, flags=flags
            )
        crops.sort(key=lambda c: (-c[0], c[1]))
        p = measure(crops[0][2])
        if min(np.diff(t)) < 0.003:
            flags.append("collision")
        if np.any(np.diff(np.rint(t * FS) + p.peak) < 1):
            flags.append("same-peak")
        if any(
            min(abs(t - v)) < 0.003
            for c in self.by[w.tag]
            if c.line not in [w.line, o.line]
            for v in c.t
            if t[0] - 0.003 < v < t[-1] + 0.003
        ):
            flags.append("third-mark")
        refs = self.references(w.rec, float(t[0]))
        ret = assess(p, t, refs)
        alt = None
        if len(crops) > 1:
            alt = assess(measure(crops[1][2]), t, refs)
            if (ret["A"], ret["B"], ret["reason"]) != (
                alt["A"],
                alt["B"],
                alt["reason"],
            ):
                flags.append("view-change")
        past, _ = continuation(p, self.references(w.rec, float(t[0]), past=True))
        cross, _ = continuation(p, refs, nch=2)
        if flags:
            ret["strict"] = None
        return dict(
            **ret,
            p=p,
            t=t,
            truth=truth,
            past=group_key(past),
            both=group_key(cross),
            refs=len(refs),
            raw_corr=max(cc),
            offset=offset,
            views=len(crops),
            flags=flags,
        )


def keystr(key):
    return "-" if key is None else "".join(map(str, key))


def run(root):
    data = Audio(root)
    print("S07 reference rows by phase, isolated / at least three measured")
    for phase in ["descent", "ascent", "surface", "shallow"]:
        ids = [
            j for j, c in data.solo.items() if data.st.stage(c.tag, c.start) == phase
        ]
        print(phase, len(ids), sum(j in data.refs for j in ids))
    print(
        "wearer other phase #refs views correlation offset supplied A B level pastB stereoB result copy QC strict"
    )
    res = []
    for w, o in data.candidates():
        s = data.readpair(w, o)
        phase = data.st.stage(w.tag, w.start)
        res.append((phase, s))
        if "p" not in s:
            print(w.line, o.line, phase, s["reason"])
            continue
        print(
            w.line,
            o.line,
            phase,
            s["refs"],
            s["views"],
            f"{s['raw_corr']:.5f}",
            s["offset"],
            *(keystr(s[k]) for k in ["truth", "A", "B", "L", "past", "both"]),
            s["reason"],
            s["copy"],
            "/".join(s["flags"]) or "-",
            keystr(s["strict"]),
        )
        if phase == "descent":
            p = s["p"]
            print("  signal QC", *p.reasons)
            print(
                "  delay range us (across marks)", np.round(np.ptp(p.delay, axis=0), 2)
            )
            if s["A"] is not None:
                m = np.array(s["A"], dtype=bool)
                print(
                    "  median contrast us A",
                    np.round(
                        abs(
                            np.median(p.delay[m], axis=0)
                            - np.median(p.delay[~m], axis=0)
                        ),
                        2,
                    ),
                )
            print("  marks with level above -6 dBFS", sum(p.amp > -6))
    for phase in ("all", "descent", "other"):
        subset = [
            s
            for ph, s in res
            if phase == "all" or (ph == "descent") == (phase == "descent")
        ]
        print(phase, len(subset), "A guard", Counter(s["reason"] for s in subset))
        for k in ["A", "B", "L", "past", "both", "strict"]:
            print(
                " ",
                k,
                "available",
                sum(s.get(k) is not None for s in subset),
                "same as annotation",
                sum(s.get(k) == s["truth"] for s in subset),
            )
        print(
            "  A and B same",
            sum(s.get("A") is not None and s.get("A") == s.get("B") for s in subset),
        )
        print(
            "  unrelated partition match under random mark assignment, fixed supplied counts"
        )
        from math import comb

        for k in ["A", "B", "L", "strict"]:
            chance = 0
            for s in subset:
                a, b = s.get(k), s["truth"]
                if a is not None and sum(a) in (sum(b), len(b) - sum(b)):
                    chance += (1 + (sum(b) * 2 == len(b))) / comb(len(b), sum(b))
            print(" ", k, round(chance, 4))


if __name__ == "__main__":
    run(Path(sys.argv[1]))
