"""Frozen full-decision simulation, with leave-group-out effect estimation."""

from concurrent.futures import ProcessPoolExecutor
from itertools import repeat

import numpy as np
from scipy.stats import t

from precision import cp

SIZES = (8, 16, 32, 64, 128, 256, 512)
SCENARIOS = (
    ("null", 0),
    ("up", 0.20),
    ("down", -0.20),
    ("small_up", 0.10),
    ("small_down", -0.10),
    ("prior", 0.20),
    ("recruitment", 0),
    ("sparse", 0.20),
    ("loss", 0.20),
    ("dominance", 0.20),
    ("high_null", 0),
    ("high_up", 0.20),
    ("high_down", -0.20),
)
CRIT = t.ppf(0.975, np.maximum(1, np.arange(max(SIZES) + 1) - 1))
BATCH = 50
N = 5000


def scene(rng, name, d, n, groups):
    g = (n, groups, 1, 1)
    shape = (n, groups, 10, 3)

    def sign(size):
        return 2 * rng.integers(2, size=size, dtype=np.int8) - 1

    baseline = 0.5 + 0.1 * sign(g)
    intercept = 0.04 * sign(g)
    effect = (d + 0.04 * sign(g)) * np.array([0.5, -0.5, -0.5])
    if name.startswith("high"):
        q = 0.9 + 0.05 * sign(g)
    else:
        q = (0.25 if name == "sparse" else 0.60) + 0.10 * sign(g)
    if name == "recruitment":
        q = q + np.array([0.15, -0.15, -0.15])
    missed, flips, misclass = (0.2, 0.1, 0.15) if name == "loss" else (0.1, 0.05, 0.05)
    pre = rng.random(shape) < (baseline + intercept + (effect if name == "prior" else 0))
    post = rng.random(shape) < (baseline + intercept + effect)
    call = rng.random(shape) < q
    include = (rng.random(shape) >= missed).all(axis=3)
    if name == "dominance":
        include[:, 1:, 2:] = False
    pre ^= rng.random(shape) < flips
    post ^= rng.random(shape) < flips
    change = rng.random(shape[:3]) < misclass
    which = rng.integers(1, 3, size=shape[:3], dtype=np.int8)
    for z in [pre, post, call]:
        for other in (1, 2):
            mask = change & (which == other)
            x, y = z[..., 0], z[..., other]
            x[mask], y[mask] = y[mask], x[mask]
    return baseline[:, :, 0, 0], include, pre, post, call, sign(shape)


def divide(a, b):
    return a / np.maximum(b, 1)


def paired(data, k):
    p, valid, pre, post, call, fake = data
    both = valid & call[..., 0] & call[..., k]
    size = both.sum(axis=2)

    def delta(y):
        return divide(((y[..., 0].astype(int) - y[..., k]) * both).sum(axis=2), size)

    called = call & valid[..., None]

    def counts(sign):
        # Positive/negative sign by five/other. Four sufficient counts.
        plus = called & (sign > 0)
        minus = called & (sign < 0)

        def number(z):
            return z[..., 0].sum(axis=2) + z[..., k].sum(axis=2)

        return tuple(number(s & v) for s in (plus, minus) for v in (post, ~post))

    return size, delta(post), delta(pre), p, counts(np.array([1, -1, -1])), counts(fake)


def gains(p, valid, counts, denom):
    yes, no, opposite, rest = counts
    n = yes + no + opposite + rest
    contributing = valid & (n > 0)
    est = contributing * 2 * divide(yes - opposite - p * (yes + no - opposite - rest), n)
    total = est.sum(axis=1, keepdims=True)
    number = contributing.sum(axis=1, keepdims=True)
    b = 0.5 * np.clip(divide(total - est, number - contributing), -0.30, 0.30)
    # Differences per retained window, including zero for each known no-call.
    return divide(
        yes * np.log1p(b / p)
        + no * np.log1p(-b / (1 - p))
        + opposite * np.log1p(-b / p)
        + rest * np.log1p(b / (1 - p)),
        denom,
    )


def stats(v, mask):
    n = mask.sum(axis=1)
    mean = divide((v * mask).sum(axis=1), n)
    square = (v * v * mask).sum(axis=1) - n * mean * mean
    margin = CRIT[n] * np.sqrt(divide(np.maximum(square, 0), n * (n - 1)))
    return mean, margin


def arm_rule(values, sets, retain, omit):
    size, d, pre, p, real, earlier = values
    width = sets.shape[1]
    pool = retain & (sets > 0)
    compare = retain & (size[:, :width] > 0)

    def score(arr):
        return gains(p[:, :width], pool, [x[:, :width] for x in arr], 2 * sets)

    actual = score(real)
    previous = score(earlier)
    delta = d[:, :width]
    diff = delta - pre[:, :width]
    s, m = stats(actual, pool)
    u, v = stats(actual - previous, pool)
    a, c = stats(delta, compare)
    b, e = stats(diff, compare)
    h = a - b
    enough = compare.sum(axis=1) >= 6
    direction = np.sign(a)
    passes = (s > 0) & (u > 0) & (a != 0)
    if not omit:
        passes &= (s > m) & (u > v) & (abs(a) > c) & (b * direction > e) & (abs(h) < abs(a) * 0.5)
    limit = np.maximum(abs(a) + c, abs(b) + e)
    finite = np.isfinite(s + u + m + v + a + c + b + e)
    return enough, passes, direction, limit, finite, compare.sum(axis=1)


def attenuation(name):
    f, s = (0.1, 0.15) if name == "loss" else (0.05, 0.05)
    return (1 - 2 * f) * (1 - 1.5 * s)


def evaluate(arms, sets, ratio=1):
    n = sets.shape[0]
    keep = np.ones_like(sets, dtype=bool)
    supported = np.ones(n, dtype=bool)
    positive = supported.copy()
    finite = supported.copy()
    direction = None
    radius = np.zeros(n)
    pairs = []
    for omit in (False, True):
        if omit:
            keep[np.arange(n), sets.argmax(axis=1)] = False
        for arm in arms:
            ok, gate, sign, outer, num, count = arm_rule(arm, sets, keep, omit)
            if direction is None:
                direction = sign
            supported &= ok
            finite &= num
            positive &= gate & (sign == direction)
            radius = np.maximum(radius, outer)
            if not omit:
                pairs.append(count)
    analyzed = supported & finite
    return np.array(
        [
            (~supported).sum(),
            (~finite).sum(),
            (positive & analyzed).sum(),
            ((radius < 0.2) & analyzed).sum(),
            ((radius < 0.1) & analyzed).sum(),
            sets.sum(),
            np.minimum(*pairs).sum(),
            ((radius < 0.20 * ratio) & analyzed).sum(),
            ((radius < 0.10 * ratio) & analyzed).sum(),
            ((radius < 0.20) & positive & analyzed).sum(),
        ],
        dtype=np.int64,
    )


def simulate(index, n=N):
    name, d = SCENARIOS[index]
    rng = np.random.default_rng(20261225 + index)
    result = np.zeros((len(SIZES), 10), dtype=np.int64)
    for i in range(0, n, BATCH):
        data = scene(rng, name, d, min(n - i, BATCH), max(SIZES))
        arms = [paired(data, k) for k in (1, 2)]
        counts = data[1].sum(axis=2)
        for j, g in enumerate(SIZES):
            result[j] += evaluate(arms, counts[:, :g], attenuation(name))
    return result


def analyze(out, n=N, workers=1):
    if workers == 1:
        results = [simulate(i, n) for i in range(len(SCENARIOS))]
    else:
        with ProcessPoolExecutor(workers) as pool:
            results = list(pool.map(simulate, range(len(SCENARIOS)), repeat(n)))
    for (name, d), sim in zip(SCENARIOS, results):
        for size, v in zip(SIZES, sim):
            unsupported, fail, detect, eq20, eq10, complete, groups, adj20, adj10, both = map(
                int, v
            )
            out.put(
                "future",
                "scenario d groups draws mean_sets mean_paired_groups unsupported nonfinite pass frequency lower upper inside20 inside20_lo inside20_hi inside10 inside10_lo inside10_hi",
                name,
                d,
                size,
                n,
                complete / n,
                groups / n,
                unsupported,
                fail,
                detect,
                detect / n,
                *cp(detect, n),
                eq20,
                *cp(eq20, n),
                eq10,
                *cp(eq10, n),
            )
            out.put(
                "error_bounds",
                "scenario d groups draws r raw_both adjusted20 low20 high20 adjusted10 low10 high10",
                name,
                d,
                size,
                n,
                attenuation(name),
                both,
                adj20,
                *cp(adj20, n),
                adj10,
                *cp(adj10, n),
            )
