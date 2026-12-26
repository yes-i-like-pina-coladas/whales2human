"""Continuous acquisition on offline scenes and known stereo episodes."""

import sys
from pathlib import Path
from collections import Counter
import numpy as np
from scipy.signal import find_peaks
from scipy.ndimage import gaussian_filter1d, shift
from acoustics import FS, EDGE, filtered, measure, extract, assess, group_key
from plant import anchors, timetable
from field import Audio
from local import local
from tails import peak

LEFT = 360
RIGHT = 2520
RADIUS = [20, 4]


def templates(data, c):
    x, y = data.read(c)
    marks = [data.index(c, t) for t in c.t]
    ii = [peak(y, k) for k in marks]
    table = np.stack([x[i - LEFT : i + RIGHT] for i in ii])
    window = 0.5 - 0.5 * np.cos(np.linspace(0, np.pi, 120))
    table[:, :120] *= window[None, :, None]
    table[:, -120:] *= window[None, ::-1, None]
    locations = np.array(
        [
            data.index(c, t)
            for d in data.by[c.tag]
            for t in d.t
            if c.start - 0.55 < t < c.end + 0.55
        ]
    )
    n = FS // 20
    # Search in the two 500 ms flanks in 1 ms steps.
    for a, b in [(0, FS // 2), (len(x) - FS // 2, len(x))]:
        for i in range(a, b - n + 1, 120):
            if np.all((locations < i - 3600) | (locations >= i + n + 3600)):
                return table, x[i : i + n] - x[i : i + n].mean(axis=0)
    return table, None


def library(data):
    choices = anchors(data)
    marks = {
        j: templates(data, data.cs[j])
        for j in sorted({i for a, b, q in choices for i in [a, b]})
    }
    eligible = [
        (j, k, q)
        for j, k, q in choices
        if marks[j][1] is not None
        and min(min(data.cs[j].gaps), min(data.cs[k].gaps)) > 0.025
    ]
    return marks, eligible


def detect(y, r):
    a = abs(y).sum(axis=1)
    h = max(float(np.median(a)) * 10, float(a.max()) * 0.008)
    loc = find_peaks(a, height=h, distance=r * FS // 1000)[0]
    return loc[(loc >= EDGE) & (loc < len(a) - EDGE)]


def classify(x, y, marks, target, gold):
    n = len(marks)
    exact = n == len(target) and max(abs(marks - target)) <= 240
    yes = ok = False
    if 6 <= n <= 16:
        p = measure([extract(x, y, int(i)) for i in marks])
        t = marks / FS
        out = assess(p, t, [])
        if min(np.diff(t)) < 0.003 or min(np.diff(marks + p.peak)) < 1:
            out["flags"] = ["collision"]
        z = local(p, t, out, gold)
        yes = z["pair"]
        ok = exact and z["success"]
    return np.array([n, int(exact), int(yes), int(ok)])


def scene(rng, pulses, t, flank):
    centers = np.rint((t - min(t) + 0.05) * FS).astype(int)
    n = centers.max() + round(0.05 * FS) + 1
    x = np.zeros((n, 2))
    for k, y in zip(centers, pulses):
        x[k - LEFT : k + RIGHT] += y
    # Unmarked flank tiled into a continuous window. Normalize globally.
    bg = np.roll(flank, rng.integers(len(flank)), axis=0)
    bg = bg / max(np.sqrt(np.mean(bg * bg)), 1e-14)
    noise = (
        np.tile(bg, (1 + n // len(bg), 1))[:n] + rng.normal(size=x.shape)
    ) / np.sqrt(2)
    x += noise * (abs(x).max() * 10 ** (-rng.uniform(32, 50) / 20))
    x *= min(1, 0.95 / abs(x).max())
    return x, centers


def direction(x, delta):
    y = x.copy()
    y[:, 1] = shift(x[:, 1], delta * FS * 1e-6, order=3)
    return y


def cases(rng, first, second):
    a, b = first[:5], second[:3]
    t, g = timetable(rng)
    pulses = np.empty((8, *a.shape[1:]))
    pulses[g == 1] = a
    pulses[g == 0] = b
    yield "native", pulses, t, group_key(g)
    level = abs(pulses).max(axis=(1, 2))
    yield "equal", pulses * np.median(level) / level[:, None, None], t, group_key(g)
    # First weak impulse 3 to 12 ms after first strong impulse.
    ta = t[g == 1] - t[g == 1][0]
    tb = t[g == 0] - t[g == 0][0] + rng.uniform(0.003, 0.012)
    tc = np.r_[ta, tb]
    ids = np.argsort(tc)
    yield "collision", np.concatenate([a, b])[ids], tc[ids], group_key(ids < 5)
    src = first if rng.random() < 0.5 else second
    m = src[np.arange(8) % len(src)]
    ts = np.r_[0, np.cumsum(rng.uniform(0.075, 0.140, 7))]
    yield "one", m, ts, None
    slope = rng.uniform(-18, 18)
    smooth = np.stack(
        [
            direction(gaussian_filter1d(x, 0.3 + 1.2 * i / 7, axis=0), slope * i / 7)
            for i, x in enumerate(m)
        ]
    )
    yield "smooth", smooth, ts, None
    turn = rng.choice([-1, 1]) * rng.uniform(9, 18)
    switch = m.copy()
    picks = rng.choice(8, 3, replace=False)
    for i in picks:
        # A filtered path and a delayed subpulse change on three marks.
        x = m[i]
        alt = -0.56 * gaussian_filter1d(x, 1, axis=0)
        alt[216:] += 0.32 * x[:-216]
        switch[i] = direction(alt, turn)
    yield "switch", switch, ts, None
    # Four direct and four delayed, inverted and filtered.
    et = np.r_[0, np.cumsum(rng.uniform(0.125, 0.18, 3))]
    lag = rng.uniform(0.026, 0.090) + rng.uniform(-0.011, 0.011) * et
    echo = np.stack(
        [direction(-0.47 * gaussian_filter1d(x, 0.8, axis=0), turn) for x in m]
    )
    yield (
        "echo",
        np.stack([m[:4], echo[:4]], axis=1).reshape(8, *a.shape[1:]),
        np.stack([et, et + lag], axis=1).ravel(),
        None,
    )
    # Six distinct base impulses. Only two have both paths present.
    direct = np.arange(5)
    replica = np.array([1, 3, 5])
    times = np.r_[ts[direct], ts[replica] + rng.uniform(0.026, 0.065)]
    ix = np.argsort(times)
    yield "missing", np.concatenate([m[direct], echo[replica]])[ix], times[ix], None


def simulate(data, n=400):
    rng = np.random.default_rng(20261225)
    marks, choices = library(data)
    print(
        "available donor pairs",
        len(choices),
        "of",
        len(anchors(data)),
        "clear",
        sum(q for a, b, q in choices),
    )
    print("donor recordings", Counter(data.cs[j].rec for j, k, q in choices))
    rows = []
    for _ in range(n):
        j, k, clear = choices[rng.integers(len(choices))]
        first, flank = marks[j]
        phase = data.st.stage("061b", data.cs[j].start)
        for family, z, t, gold in cases(rng, first, marks[k][0]):
            x, target = scene(rng, z, t, flank)
            y = filtered(x)
            metrics = [
                classify(x, y, m, target, gold)
                for m in [target, detect(y, 20), detect(y, 4)]
            ]
            rows.append((family, phase, clear, np.stack(metrics)))
    print(
        "counts per rule: supplied / 20 ms / 4 ms. Each [exact detection, accepted split, correct]."
    )
    for kind in dict.fromkeys(r[0] for r in rows):
        pos = kind in ["native", "equal", "collision"]
        for level in (
            ["all"] + (["clear"] if pos else []) + ["descent", "ascent", "surface"]
        ):
            group = [
                m
                for f, p, q, m in rows
                if f == kind
                and (level == "all" or (level == "clear" and q) or level == p)
            ]
            if not group:
                continue
            y = np.stack(group)
            print(
                kind,
                level,
                len(group),
                y[:, :, 1:].sum(axis=0).tolist(),
                "mean event counts",
                y[:, :, 0].mean(axis=0).round(2),
            )
    return rows


def real(data):
    print(
        "S07 label-centred episodes. Rule ms, marked, detected, covered ±2 ms, accepted, exact split"
    )
    for w, o in data.candidates():
        s = data.readpair(w, o)
        t = s["t"]
        ok = False
        for c in [w, o]:
            a, b = data.read(c)
            loc = np.array([data.index(c, x) for x in t])
            start, u = min(loc) - 6000, max(loc) + 6001
            if start >= 0 and u <= len(b):
                ok = True
                break
        if not ok:
            print(w.line, o.line, "no crop")
            continue
        x, y = a[start:u], b[start:u]
        target = loc - start
        for r in RADIUS:
            peaks = detect(y, r)
            covered = (abs(target[:, None] - peaks[None, :]) <= 240).any(axis=1).sum()
            n, exact, yes, correct = classify(x, y, peaks, target, s["truth"])
            print(w.line, o.line, r, len(target), n, covered, yes, correct)


def main(root):
    data = Audio(root)
    real(data)
    simulate(data)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
