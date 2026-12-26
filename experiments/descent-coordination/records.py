"""S19A marks, the published primary tag roster and S06 stage labels.

Physical CSV line numbers count the header. All times are seconds on
the referenced tag. A role is an annotation, never an identity.
"""

from pathlib import Path
import sys
import hashlib
import csv
from collections import Counter, defaultdict
from bisect import bisect_right
from dataclasses import dataclass
from datetime import datetime, timedelta
from itertools import product

import numpy as np

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
LABELS = PARENT / "behaviour-labels"
PRIMARY = (
    "106a 114b 119a 061b 078a 085a 090a 091a 097a 100b 103a 115b 133a 134a".split()
)
SEVEN = "061b 085a 090a 091a 100b 103a 134a".split()
PAIRED = {"061b": {"061a": 4986, "061c": -3832}, "090a": {"090c": -4789, "090b": -1449}}
S19A = "S19A/dswp-2014-2016-retagged-maor-2025.csv"
HASH = {
    "stereo-caller-label.sha256": "1511145cda657fe198c5b96239d6ff5cba6b3770441ed182686dc362dab8f383",
    "behaviour-labels/bouts.csv": "faf61709c988ef26cd5a9019e7b5c36bb6b00c11999d3c6b68fd3c67c4316ae7",
    "behaviour-labels/inputs.sha256": "81677e6153c6e27a910547470f4ef3c228019ffe962a2a65b9ff2c8b4681445f",
    "behaviour-labels/deployments.csv": "a0b497060102af95b64392ffe0b38e2e4267d6804df58b6800853fcb45f6a4ee",
}


def verify(path, h):
    if hashlib.sha256(path.read_bytes()).hexdigest() != h:
        raise ValueError(f"Unexpected version of {path.name}")


def check(folder, audio=False, sensors=()):
    for file, h in HASH.items():
        verify(PARENT / file, h)
    n = 0
    for line in (PARENT / "stereo-caller-label.sha256").read_text().splitlines():
        h, f = line.split()
        if f == S19A or audio:
            verify(folder / f, h)
            n += 1
    assert n == (220 if audio else 1)
    mat = {}
    for line in (LABELS / "inputs.sha256").read_text().splitlines():
        h, f = line.split()
        tag = f[5:9]
        if tag in sensors:
            verify(folder / "S06" / f, h)
            mat[tag] = folder / "S06" / f
    assert set(mat) == set(sensors)
    return mat


def read_csv(path):
    with open(path, newline="", encoding="utf-8-sig") as f:
        yield from csv.DictReader(f)


@dataclass(frozen=True)
class Call:
    tag: str
    line: int
    rec: str
    wearer: bool
    label: str
    n: int
    start: float
    t: tuple
    gaps: tuple
    duration: float
    ipi: tuple

    @property
    def end(self):
        return self.t[-1]

    @property
    def complete(self):
        return self.n == len(self.t)

    @property
    def rel(self):
        return np.array(self.t) - self.start


def calls(folder, include_unknown=False):
    by = defaultdict(list)
    for i, r in enumerate(read_csv(folder / S19A), 2):
        if not r["Focal"].strip() and not include_unknown:
            continue
        n = int(float(r["nClicks"]))
        t = [float(r["TsTo"])]
        gaps = []
        for j in range(1, min(41, n)):
            g = float(r[f"ICI{j}"] or 0)
            if g <= 0:
                break
            gaps.append(g)
            t.append(t[-1] + g)
        ipi = tuple(float(r.get(f"IPI{j}") or 0) for j in range(1, min(41, n + 1)))
        by[r["Tag"][2:]].append(
            Call(
                r["Tag"][2:],
                i,
                r["REC"],
                (float(r["Focal"]) == 1 if r["Focal"].strip() else None),
                r["Whale"],
                n,
                t[0],
                tuple(t),
                tuple(gaps),
                float(r["Duration"]),
                ipi,
            )
        )
    return dict(by)


class Stages:
    def __init__(self):
        self.bouts = defaultdict(list)
        self.wear = {}
        self.date = {}
        self.group = {}
        for r in read_csv(LABELS / "bouts.csv"):
            self.bouts[r["tag"][-4:]].append(
                (int(r["start_s"]), int(r["end_s"]), r["phase"], r["phase_b"])
            )
        for r in read_csv(LABELS / "deployments.csv"):
            tag = r["tag"][-4:]
            self.wear[tag] = int(r["on_whale_s"]), int(r["off_whale_s"])
            self.date[tag] = datetime.strptime(r["tag"][2:8], "%y_%j").date()
        assert len(self.wear) == 27
        prev = None
        for tag, d in sorted(self.date.items(), key=lambda x: x[1]):
            if prev is None or d - prev > timedelta(days=3):
                group = d.isoformat()
            self.group[tag] = group
            prev = d
        for tag, bs in self.bouts.items():
            assert all(a[1] == b[0] for a, b in zip(bs, bs[1:]))

    def stage(self, tag, t, method=0):
        bs = self.bouts[tag]
        i = bisect_right(bs, t, key=lambda v: v[0]) - 1
        return bs[i][2 + method] if i >= 0 and t < bs[i][1] else "unknown"


def screened(cs):
    """Same duplicate screen as 2357, applied before defining stretches."""
    wear = [c for c in cs if c.wearer]
    marks = np.array(sorted(t for w in wear for t in w.t))
    removed = Counter()
    kept = []
    for c in cs:
        if not c.wearer:
            x = np.array(c.t)
            if np.any(
                np.searchsorted(marks, x - 0.001)
                < np.searchsorted(marks, x + 0.001, side="right")
            ):
                removed["shared"] += 1
                continue
            if any(
                w.n == c.n
                and abs(w.start - c.start) <= 2
                and len(w.gaps) == len(c.gaps)
                and all(abs(x - y) <= 0.01 for x, y in zip(c.gaps, w.gaps))
                for w in wear
            ):
                removed["shape"] += 1
                continue
        kept.append(c)
    return sorted(kept, key=lambda c: (c.start, c.wearer, c.label, c.line)), removed


@dataclass
class Stretch:
    tag: str
    k: int
    wear: list
    other: list
    a: float
    b: float

    @property
    def key(self):
        return self.tag, self.k

    @property
    def span(self):
        return self.b - self.a

    def close(self, lim=0.150):
        return [
            (w, o)
            for w, o in product(self.wear, self.other)
            if abs(o.start - w.start) < lim
        ]


def stretches(cs, clean=True):
    seq = screened(cs)[0] if clean else sorted(cs, key=lambda c: c.start)
    groups = []
    end = -np.inf
    for c in seq:
        if not groups or c.start > end + 30:
            groups.append([])
            end = c.end
        end = max(end, c.end)
        groups[-1].append(c)
    keep = []
    for g in groups:
        a, b = g[0].start, max(x.end for x in g)
        w = [c for c in g if c.wearer]
        o = [c for c in g if not c.wearer]
        if min(len(w), len(o)) >= 2 and b - a >= 25:
            keep.append(Stretch(g[0].tag, len(keep), w, o, a, b))
    return keep


def roster(by, tags=PRIMARY):
    return [s for tag in tags for s in stretches(by[tag])]


def pairs(ss):
    return [(s, w, o) for s in ss for w, o in s.close()]


def stereo_files(by):
    """Sequence join from PRs 748 and 914, conditional on crop duration."""
    cs = sorted([c for c in by["061b"] if 2 <= c.line <= 219], key=lambda c: c.line)
    order = {rec: k for k, rec in enumerate(dict.fromkeys(c.rec for c in cs))}
    cs.sort(key=lambda c: (order[c.rec], int(c.label), c.line))
    clips = [n for n in range(1204, 1423) if n != 1390]
    return {c.line: f"{j}.wav" for c, j in zip(cs, clips, strict=True)}


def describe(folder):
    check(folder, True)
    by, st = calls(folder), Stages()
    ss = roster(by)
    ps = pairs(ss)
    s7 = stereo_files(by)
    print("S19A and 219 S07 files checked. Crop join", len(s7))
    print(
        "selected",
        len(ss),
        "stretches",
        sum(len(s.wear) + len(s.other) for s in ss),
        "rows",
        len(ps),
        "pairs",
    )
    print(
        "date tag group rows shared shape stretches W O near down other unknown stereo-window"
    )
    for tag in PRIMARY:
        cut = screened(by[tag])[1]
        sub = [s for s in ss if s.tag == tag]
        pp = pairs(sub)
        cnt = Counter(st.stage(tag, w.start) for s, w, o in pp)
        print(
            st.date[tag],
            tag,
            st.group[tag],
            len(by[tag]),
            cut["shared"],
            cut["shape"],
            len(sub),
            sum(len(s.wear) for s in sub),
            sum(len(s.other) for s in sub),
            len(pp),
            cnt["descent"],
            len(pp) - cnt["descent"] - cnt["unknown"],
            cnt["unknown"],
            sum(w.line in s7 and o.line in s7 for s, w, o in pp),
        )
    print(
        "overlap of nominal wear intervals at both starts, estimated clocks of PR 2858"
    )
    for tag, others in PAIRED.items():
        print(tag, "extra tag has own S19A?", list(others)[0] in by)
        for margin in (0, 5, 10):
            cnt = Counter()
            for s, w, o in ps:
                if s.tag != tag:
                    continue

                def inside(k, shift):
                    a, b = st.wear[k]
                    return (
                        a + margin <= min(w.start, o.start) + shift
                        and max(w.start, o.start) + shift < b - margin
                    )

                if all(inside(k, d) for k, d in {tag: 0, **others}.items()):
                    stage = "down" if st.stage(tag, w.start) == "descent" else "other"
                    cnt[stage] += 1
                    if w.line in s7 and o.line in s7:
                        cnt[stage + "-stereo"] += 1
            print(tag, margin, sorted(cnt.items()))
    assert len(ps) == 116 and len(ss) == 65


if __name__ == "__main__":
    describe(Path(sys.argv[1]))
