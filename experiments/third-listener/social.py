"""Role and motion tests with a causal feature cutoff on annotated starts."""

import csv
import sys
from itertools import accumulate, combinations
from dataclasses import dataclass
from decimal import Decimal
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
from scipy.io import loadmat
from common import E, verified, predict, fmt, gains, mean_score

S = 10**9
MS = S // 1000
TRAIN = "106a 114b 119a 061b 078a 085a 090b".split()
LATE = "091a 097a 100a 103a 115b 134a".split()
STOP = dict(zip(TRAIN, [30655, 23390, 33470, 26830, 35600, 34260, 32485]))
STOP.update({"106b": 32175, "119b": 31620})
F = "dswp-2014-2016-retagged-maor-2025.csv"
SOURCES = [
    ("s01.csv", "1856c8bf915cc5ae6f928aaa2036cbbc6ad8840bb6e4f6a96aaeb96953215da2"),
    ("s05.csv", "a5be2fc8c5f35efd3b5f815de7c9fcd4791e1e1e1e7eda8c116e399372f1e5b7"),
    ("S19A/" + F, "17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856"),
]


def ns(s):
    return round(Decimal(s) * S)


@dataclass(frozen=True)
class Mark:
    i: int
    tag: str
    role: int
    clicks: tuple
    focal: str
    good: bool

    @property
    def t(self):
        return self.clicks[0]

    @property
    def end(self):
        return self.clicks[-1]


def read(root, k):
    name, h = SOURCES[k]
    groups = defaultdict(list)
    with verified(root / name, h).open(encoding="utf-8-sig", newline="") as file:
        for i, r in enumerate(csv.DictReader(file), 2):
            key = r["Recording" if k == 1 else "REC"]
            tag = r["Tag"][2:] if k == 2 else key[2:6]
            t = ns(r["TfS" if k == 1 else "TsTo"])
            n = 40 if k == 1 else int(r["nClicks"])
            gaps = [ns(r[f"ICI{j}"] or "0") for j in range(1, min(n, 41))]
            if k == 1:
                gaps = [x for x in gaps if x]
            good = all(x > 0 for x in gaps) and (k == 1 or len(gaps) == n - 1)
            if k != 2:
                assert good
            who = int(r["SegmentWhale" if k == 1 else "Whale"])
            c = Mark(
                i,
                tag,
                who,
                tuple(accumulate(gaps, initial=t)),
                r.get("Focal", ""),
                good,
            )
            groups[key].append(c)
    assert i == [3841, 5732, 3934][k]
    for g in groups.values():
        g.sort(key=lambda c: (c.t, c.i))
        assert len({c.tag for c in g}) == 1
    return groups


def layers(groups):
    counts = Counter()
    for seq in groups.values():
        active = []
        for c in seq:
            active = [(end, x) for end, x in active if end >= c.t]
            r = 1 + max((v for _, v in active), default=0)
            active.append((c.end, r))
            counts["rows"] += 1
            counts["matches"] += int(c.role == r)
    return dict(counts)


def conflicts(groups):
    buckets = defaultdict(list)
    for seq in groups.values():
        for c in seq:
            if c.focal == "1.0" and c.good and len(c.clicks) >= 2:
                buckets[c.tag[:3], len(c.clicks)].append(c)
    bad = set()
    for cs in buckets.values():
        for a, b in combinations(cs, 2):
            if (
                a.tag != b.tag
                and np.max(abs(np.diff(a.clicks) - np.diff(b.clicks))) <= 2 * MS
            ):
                bad.update((a.i, b.i))
    return bad


def sensors(root, tags=TRAIN + LATE):
    out = {}
    for line in (E / "translator/sensors.sha256").read_text().splitlines():
        h, f = line.split()
        tag = f[5:9]
        if tag in tags:
            z = loadmat(
                verified(root / "S06" / f, h),
                squeeze_me=True,
                variable_names=["fs", "p", "pitch"],
            )
            fs = float(z["fs"])
            stop = min(len(z["p"]) / fs, STOP.get(tag, 1000000) - 30)
            out[tag] = (fs, z["p"], z["pitch"], stop)
    assert len(out) == len(tags)
    return out


def overlap(a, b):
    return min(a[-1], b[-1]) - max(a[0], b[0])


def phase(a, b):
    vals = [
        2 * min(x - left, r - x) / (r - left)
        for p, q in ((a, b), (b, a))
        for left, r in zip(p, p[1:])
        for x in q
        if left < x < r
    ]
    return np.mean(vals) if vals else 0.0


def apart(a, b, guard):
    return all(abs(i - j) > guard for i in a for j in b)


def placement(a, b, t, guard):
    if overlap(a, b) < 100 * MS:
        return [0, 0, 0.0]
    scores = []
    lag = (a[0] - b[0]) // (100 * MS)
    for j in range(-99, 100):
        x = tuple(v + j * MS for v in a)
        if (x[0] - b[0]) // (100 * MS) != lag or x[-1] > t or x[0] < 0:
            continue
        if overlap(x, b) >= 100 * MS and apart(x, b, guard):
            scores.append(phase(x, b))
    if len(scores) < 25:
        return [1, 0, 0.0]
    return [1, 1, float(phase(a, b) - np.mean(scores))]


def recent(h, a, b, c):
    hist = [[m.t for m in h if m.role == role] for role in (a.role, b.role, c.role)]
    other = [m.role for m in h if m.role not in (a.role, b.role, c.role)]
    per = min(30, (hist[2][-1] - hist[2][-2]) / S) if len(hist[2]) >= 2 else 30
    return [
        v
        for series in hist
        for v in [(a.t - series[-1]) / S if series else 30, len(series)]
    ] + [per, len(other), len(set(other)), abs((b.t + 800 * MS - c.t) / S - per) <= 0.5]


@dataclass
class Case:
    tag: str
    a: int
    b: int
    c: int
    x: list
    j: list
    y: float
    recent: bool


def build(groups, tracks=None, guard=2, offset=0, tags=TRAIN + LATE):
    movement = tracks is not None
    bad = conflicts(groups) if movement else set()
    rows = []
    tally = Counter()
    for seq in groups.values():
        tag = seq[0].tag
        if tag not in tags:
            continue
        if movement:
            fs, p, pitch, stop = tracks[tag]
            seq = [
                m
                for m in seq
                if m.i not in bad and m.end < stop * S and m.good and m.t >= 0
            ]
        freq = Counter(m.t for m in seq)
        for i, (a, b) in enumerate(zip(seq, seq[1:])):
            dt = (b.t - a.t) / S
            if dt > 1.5 or a.role == b.role:
                continue
            if movement and (a.focal != "0.0" or b.focal != "0.0"):
                continue
            tally["candidate"] += 1
            if freq[a.t] != 1 or freq[b.t] != 1:
                tally["tied"] += 1
                continue
            h = [m for m in seq[:i] if a.t - 30 * S <= m.t < a.t]
            out = [m for m in h if m.role not in (a.role, b.role)]
            if not movement and (not out or freq[out[-1].t] != 1):
                tally["no unique C"] += 1
                continue
            c = None if movement else out[-1]
            t = b.t + 800 * MS
            nxt = seq[i + 2] if i + 2 < len(seq) else None
            if nxt and nxt.t <= t:
                tally["fast"] += 1
                if nxt.focal == "1.0" if movement else nxt.role == c.role:
                    tally["fast C"] += 1
                continue
            x, y = [tuple(u for u in m.clicks if u <= t - 200 * MS) for m in (a, b)]
            if min(len(x), len(y)) < 3:
                tally["short"] += 1
                continue
            if not apart(x, y, guard * MS):
                tally["collision"] += 1
                continue
            base = [
                len(x),
                len(y),
                (x[-1] - x[0]) / S,
                (y[-1] - y[0]) / S,
                (x[1] - x[0]) / S,
                (y[1] - y[0]) / S,
                dt,
                dt**2,
            ]
            j = placement(x, y, t - 200 * MS, guard * MS)
            if movement:
                w = [m for m in h if m.focal == "1.0"]
                q = t / S + offset
                if q < 10 or q + 10 >= stop:
                    tally["edge"] += 1
                    continue
                left, k, r, u = [
                    int(np.floor((q + delta) * fs)) for delta in [-10, -3, 0, 10]
                ]
                if not np.isfinite([p[left], p[k], p[r], p[u], pitch[r]]).all():
                    tally["unusable"] += 1
                    continue
                base.extend(
                    [
                        len(w),
                        len(h) - len(w),
                        (a.t - w[-1].t) / S if w else 30,
                        p[r],
                        pitch[r],
                        p[r] - p[k],
                        p[r] - p[left],
                    ]
                )
                answer = p[u] - p[r]
            else:
                if not nxt or nxt.t > t + 4 * S:
                    tally["unknown"] += 1
                    continue
                if (
                    freq[nxt.t] > 1
                    or any(m.end >= nxt.t for m in seq[: i + 2])
                    or any(
                        m != nxt and any(abs(z - nxt.t) <= guard * MS for z in m.clicks)
                        for m in seq
                    )
                ):
                    tally["ambiguous"] += 1
                    continue
                base.extend(recent(h, a, b, c))
                answer = int(nxt.role == c.role)
            tally["kept"] += 1
            rows.append(
                Case(
                    tag,
                    a.i,
                    b.i,
                    c.i if c else 0,
                    base,
                    j,
                    float(answer),
                    bool(out and (a.t - out[-1].t <= 10 * S)),
                )
            )
    print("motion" if movement else "calls", "guard,offset", guard, offset, dict(tally))
    return rows


def assess(rows, binary, detail=True):
    d = np.array([r.tag for r in rows])
    h = np.array([r.x for r in rows])
    j = np.array([r.j for r in rows])
    y = np.array([r.y for r in rows])
    if len(rows) == 0:
        return
    ov = j[:, 0] == 1
    for ds in [TRAIN, LATE]:
        sel = np.isin(d, ds)
        print(
            "panel",
            ds[0],
            "n,overlap,fit",
            sum(sel),
            sum(sel & ov),
            sum(sel & (j[:, 1] > 0)),
        )
        for flag in [False, True]:
            q = sel & (ov == flag)
            if q.any():
                print(
                    "overlap",
                    flag,
                    "n",
                    sum(q),
                    "total,mean",
                    fmt([y[q].sum(), y[q].mean()]),
                    "before,mean_abs_before,mean_abs_after" if not binary else "",
                    fmt([h[q, -1].mean(), abs(h[q, -1]).mean(), abs(y[q]).mean()])
                    if not binary
                    else "",
                )
        scores = []
        phase_only = []
        for day in ds:
            te = d == day
            tr = np.isin(d, TRAIN) & ~te
            if not te.any():
                continue
            if len(np.unique(j[tr, 0])) < 2 or (binary and len(np.unique(y[tr])) < 2):
                print(day, "insufficient training", sum(te), sum(te & ov))
                continue
            preds = np.column_stack(
                [
                    predict(x[tr], y[tr], x[te], binary)
                    for x in [h, np.c_[h, j[:, :2]], np.c_[h, j]]
                ]
            )
            loss = mean_score(preds, y[te], binary)
            scores.append(loss)
            use = j[te, 1] > 0
            if use.any() and np.ptp(j[tr, 2]) > 0:
                phase_only.append(mean_score(preds[use], y[te][use], binary))
            if detail:
                print(
                    day,
                    "n,ov,fit",
                    sum(te),
                    sum(te & ov),
                    sum(use),
                    "outcome sum ov,other",
                    fmt([y[te & ov].sum(), y[te & ~ov].sum()]),
                    "errors",
                    fmt(loss),
                )
        if scores:
            arr = np.array(scores)
            print(
                "dates",
                len(arr),
                "loss",
                fmt(arr.mean(0)),
                "gain",
                fmt(gains(arr.mean(0), binary)),
            )
            if len(arr) > 1:
                om = np.array([gains(v, binary) for v in arr.sum(0) - arr])
                if binary:
                    om = om / (len(arr) - 1)
                print("omit range", fmt(om.min(0)), fmt(om.max(0)))
        if phase_only:
            s = np.mean(phase_only, 0)
            print(
                "fit only", len(phase_only), fmt(s), "gain", fmt(gains(s, binary)[-1])
            )


def stereo(root, rows):
    sys.path.insert(0, str(E))
    import stereo_caller_label as st

    st.verify(root)
    cs = st.load_rows(root / st.S19A_NAME)
    st.measure(cs, root / "S07", Counter())
    lookup = {c["line"]: c for c in cs if c["line"] in st.STEREO_LINES}
    pairs = [r for r in rows if r.tag == "061b" and r.a in lookup and r.b in lookup]
    print(
        "stereo movement",
        len(pairs),
        Counter((r.j[0], st.pair_class(lookup[r.a], lookup[r.b])) for r in pairs),
    )


if __name__ == "__main__":
    root = Path(sys.argv[1])
    role, birth, wear = [read(root, k) for k in range(3)]
    print("timing only", layers(role), layers(birth))
    tracks = sensors(root)
    for g in (2, 10):
        r = build(role, guard=g)
        assess(r, True)
        print("C recent 10s")
        assess([q for q in r if q.recent], True, False)
        m = build(wear, tracks, g)
        assess(m, False)
        if g == 2:
            stereo(root, m)
    for shift in (-2, 2):
        assess(build(wear, tracks, 2, shift), False, False)
