"""Controlled test of two apparent directions from one source, on artificial noise."""

import importlib.util
from collections import Counter
from itertools import permutations
from statistics import median

import numpy as np

from records import HERE, verify
from reuse import collisions, index, train_check

RATE = 60600
CASES = ("single", "faint_copy", "strong_copy", "fading", "two", "parallel", "coincident")


def separator():
    path = verify(
        HERE.parent / "watkins-masters/separate.py",
        "ec58d41e1b9bf9a328899267af7490e900a733cf240cfea287735833fb031b88",
    )
    spec = importlib.util.spec_from_file_location("watkins_separation", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def scene(seed):
    rng = np.random.default_rng(seed)
    noise = rng.normal(0, 0.01, (2, 6 * RATE))

    def path():
        t = 1 + np.r_[0, np.cumsum(rng.uniform(0.19, 0.31, 11))]
        pulses = rng.normal(size=(12, 61)) * np.hanning(61)
        pulses /= abs(pulses).max(axis=1, keepdims=True)
        return t, pulses * rng.uniform(0.8, 1.2, (12, 1))

    first, x = path()
    second, y = path()
    for name in CASES:
        raw = noise.copy()

        def add(c, tt, wave, scale=1):
            for i, (stamp, w) in enumerate(zip(tt, wave)):
                j = round(stamp * RATE)
                raw[c, j - 30 : j + 31] += w * (scale[i] if isinstance(scale, list) else scale)

        add(0, first, x, [0.001] * 6 + [1] * 6 if name == "fading" else 1)
        add(1, first + 0.018, x)
        v = None
        other = None
        if name in ("faint_copy", "strong_copy", "fading"):
            v = first + 0.01117
            add(0, v, x, 1.15 if name == "strong_copy" else 0.6)
        if name in ("two", "parallel", "coincident"):
            v = (second if name == "two" else first) + (0.030 if name == "coincident" else 0.055)
            add(0, v, y)
            other = v - 0.012
            add(1, other, y)
        yield name, raw, ((first, v), (first + 0.018, other))


def result(mod, signal, truth, ref):
    identified = mod.separate(*signal, RATE, r=ref)
    r = identified["ref"]
    sign = 1 if r == 0 else -1
    times, delays = {}, {}
    pts = []
    for i, (indices, d) in enumerate(identified["tracks"]):
        if len(indices) < 5:
            continue
        t = np.asarray(identified["t"])[indices]
        times[i] = np.rint(t * 1e6).astype(int).tolist()
        delays[i] = np.rint(d * 1e6 * sign).astype(int).tolist()
        pts.extend((a, b, i) for a, b in zip(times[i], delays[i]))

    def agrees(i, tt):
        if tt is None:
            return False
        return sum(any(abs(t * 1e6 - j) <= 1000 for j in times[i]) for t in tt) >= 5

    def separate(a, b):
        x, y = delays[a], delays[b]
        return abs(median(x) - median(y)) > 1000 and (min(x) > max(y) or min(y) > max(x))

    both = [
        (i, j)
        for i, j in permutations(times, 2)
        if separate(i, j) and agrees(i, truth[r][0]) and agrees(j, truth[r][1])
    ]

    def survives(tol):
        by = index(collisions(pts, sign, tol))
        return any(not train_check([(i, times[i]), (j, times[j])], by) for i, j in both)

    return (
        r == 0,
        any(agrees(i, truth[r][0]) for i in times),
        len(times) >= 2,
        bool(both),
        survives(100),
        survives(500),
    )


def trial(seed):
    mod = separator()
    counts = Counter()
    for name, signal, truth in scene(seed):
        for label, r in [("fixed", 0), ("auto", None)]:
            v = result(mod, signal, truth, r)
            for i, x in enumerate(v):
                counts[name, label, i] = int(x)
    return counts


def analyze(out, n=100, workers=1):
    if workers == 1:
        counts = sum(map(trial, range(n)), Counter())
    else:
        from concurrent.futures import ProcessPoolExecutor

        with ProcessPoolExecutor(workers) as pool:
            counts = sum(pool.map(trial, range(n)), Counter())
    for name in CASES:
        for label in ("fixed", "auto"):
            out.put(
                "multipath",
                "condition reference draws first_reference primary_found any_two_tracks matched_two pass100 pass500",
                name,
                label,
                n,
                *(counts[name, label, i] for i in range(6)),
            )
