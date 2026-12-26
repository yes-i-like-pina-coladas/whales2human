"""Recount with separate indexing and examine faster opportunities, timing and pretrends."""

from collections import Counter, defaultdict
from pathlib import Path
from bisect import bisect_right
import sys
import numpy as np
from common import fmt, predict
from social import S, MS, TRAIN, LATE, read, build, sensors, conflicts


def voice(groups, saved):
    index = {(r.a, r.b): r for r in saved}
    fast = Counter()
    for seq in groups.values():
        tag = seq[0].tag
        if tag not in TRAIN + LATE:
            continue
        ts = [c.t for c in seq]
        bytime = Counter(ts)
        for i in range(1, len(seq)):
            a, b = seq[i - 1 : i + 1]
            if (
                a.role == b.role
                or b.t - a.t > 1500 * MS
                or bytime[a.t] > 1
                or bytime[b.t] > 1
            ):
                continue
            c = next(
                (m for m in reversed(seq[: i - 1]) if m.role not in (a.role, b.role)),
                None,
            )
            if not c or a.t - c.t > 30 * S or bytime[c.t] > 1:
                continue
            nxt = seq[i + 1] if i + 1 < len(seq) else None
            if not nxt or nxt.t > b.t + 4800 * MS:
                continue
            late = tag in LATE
            target = c.role == nxt.role
            if nxt.t <= b.t + 200 * MS:
                fast[late, "earlier"] += 1
                fast[late, "earlier C"] += int(target)
                continue
            ambiguous = (
                bytime[nxt.t] > 1
                or min(
                    (abs(k - nxt.t) for m in seq if m != nxt for k in m.clicks),
                    default=S,
                )
                <= 2 * MS
            )
            for n in (200, 600):
                x, y = [
                    m.clicks[: bisect_right(m.clicks, b.t + n * MS)] for m in [a, b]
                ]
                if min(len(x), len(y)) < (2 if n == 200 else 3):
                    continue
                if np.min(abs(np.subtract.outer(x, y))) <= 2 * MS:
                    continue
                ov = min(x[-1], y[-1]) >= b.t + 100 * MS
                if n == 200:
                    if ambiguous:
                        fast[late, "ambiguous"] += 1
                        fast[late, "ambiguous C"] += int(target)
                        continue
                    fast[late, ov, "total"] += 1
                    fast[late, ov, "C by .8"] += int(target and nxt.t <= b.t + 800 * MS)
                elif (
                    nxt.t > b.t + 800 * MS
                    and not ambiguous
                    and max(m.end for m in seq[: i + 1]) < nxt.t
                ):
                    r = index.pop((a.i, b.i))
                    assert r.c == c.i and r.y == target and r.j[0] == ov
    assert not index
    print("independent vocal selection passed", len(saved))
    print("fast", dict(fast))


def thin(groups, rows):
    lookup = {(r.a, r.b): r for r in rows}
    seqs = {}
    for rec, seq in groups.items():
        byid = {m.i: m for m in seq}
        q = [r for r in rows if r.b in byid]
        if q:
            seqs[rec] = sorted(q, key=lambda r: byid[r.b].t)
    assert sum(map(len, seqs.values())) == len(lookup)
    indices = Counter(i for r in rows for i in (r.a, r.b))
    print(
        "recordings",
        len(seqs),
        "largest",
        max(map(len, seqs.values())),
        "reused donor rows",
        sum(n > 1 for n in indices.values()),
    )
    kept = []
    for rec, rs in seqs.items():
        end = -100 * S
        times = {c.i: c.t for c in groups[rec]}
        for r in rs:
            if times[r.b] >= end + 10 * S:
                end = times[r.b]
                kept.append(r)
    return kept


def rotate(groups, rows):
    tr = [r for r in rows if r.tag != "061b"]
    te = [r for r in rows if r.tag == "061b" and r.j[1]]
    assert len(tr) and len(te)
    rec = {c.i: key for key, g in groups.items() for c in g}
    tm = {c.i: c.t for g in groups.values() for c in g}
    te.sort(key=lambda r: tm[r.b])
    rng = np.random.default_rng(1222)
    x = np.array([r.x + r.j for r in te])
    y = np.array([r.y for r in te])
    key = np.array([rec[r.b] for r in te])
    varied = np.broadcast_to(x, (10000,) + x.shape).copy()
    moving = 0
    for v in np.unique(key):
        ids = np.where(key == v)[0]
        if len(ids) > 1:
            moving += len(ids)
        varied[1:, ids, -1] = x[
            ids[
                (np.arange(len(ids)) + rng.integers(len(ids), size=(9999, 1)))
                % len(ids)
            ],
            -1,
        ]
    pred = predict(
        [r.x + r.j for r in tr], [r.y for r in tr], varied.reshape(-1, x.shape[1])
    ).reshape(len(varied), len(te))
    loss = ((pred - y) ** 2).mean(1)
    print(
        "061b phase rotations train,score,movable",
        len(tr),
        len(te),
        moving,
        "observed,median,lower-tail",
        fmt([loss[0], np.median(loss[1:]), np.mean(loss <= loss[0] + 1e-12)]),
    )


def speed(groups, rows, tracks):
    lookup = {c.i: c for seq in groups.values() for c in seq}
    bad = conflicts(groups)
    data = defaultdict(list)
    for r in rows:
        a, b = lookup[r.a], lookup[r.b]
        assert (
            a.focal == b.focal == "0.0"
            and a.role != b.role
            and a.i not in bad
            and b.i not in bad
        )
        fs, p, pitch, _ = tracks[r.tag]
        times = [
            int((b.t + q * MS) * int(2 * fs) // (2 * S))
            for q in (-19200, -9200, 800, 10800)
        ]
        dif = np.diff(p[times])
        assert abs(r.y - dif[-1]) < 1e-8 and abs(r.x[-1] - dif[1]) < 1e-8
        u, v = np.diff(dif) / 10
        data[r.tag, r.j[0]].append([u, v, abs(u), abs(v)])
    results = []
    for tag in TRAIN + LATE:
        control, ov = data[tag, 0], data[tag, 1]
        if control and ov:
            delta = np.mean(ov, 0) - np.mean(control, 0)
            print("change m/s", tag, len(ov), len(control), fmt(delta))
            results.append(delta)
    q = np.array(results)
    print("mean prior,post,abs prior,abs post", len(q), fmt(q.mean(0)))
    if len(q) > 1:
        omit = (q.sum(0) - q) / (len(q) - 1)
        print("omit", fmt(omit.min(0)), fmt(omit.max(0)))


if __name__ == "__main__":
    root = Path(sys.argv[1])
    role = read(root, 0)
    rows = build(role)
    voice(role, rows)
    kept = thin(role, rows)
    print("thin C", Counter((r.j[0], r.y) for r in kept))
    rotate(role, rows)
    wear = read(root, 2)
    tracks = sensors(root)
    m = build(wear, tracks)
    speed(wear, m, tracks)
    mt = thin(wear, m)
    print("thinned sensor N", len(mt))
    speed(wear, mt, tracks)
