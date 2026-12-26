"""How close to the observed times can the alternative assignments stay?"""

from itertools import combinations, product
from math import sqrt

from records import S


def trains(tags, j):
    return [tags[tag].calls[tags[tag].pos[i + j]] for tag, i in [("090a", 2180), ("090b", 2467)]]


def per_train(out, tags, mode):
    times, delays = {}, {}
    peak = 0
    for j in range(6):
        a, b = trains(tags, j)
        differences = [w - u for u, w in zip(a.clicks, b.clicks)]
        if mode == "onset":
            twice = 2 * differences[0]
        elif mode == "balanced":
            twice = min(differences) + max(differences)
        else:
            raise ValueError(mode)
        # Work in integer units until the final division, including the half-tick midrange.
        delta = [abs(2 * x - twice) for x in differences]
        delays[j] = twice / (2 * S)
        times[j] = [(2 * (x + y) - twice) / (4 * S) for x, y in zip(a.clicks, b.clicks)]
        out.put(
            "voice_corrections",
            "subset a_line first_ms peak_ms",
            mode,
            2180 + j,
            1000 * delta[0] / (4 * S),
            1000 * max(delta) / (4 * S),
        )
        peak = max(peak, max(delta))
    return times, delays, 1000 * peak / (4 * S)


def bound(gap1, gap2, v, speed, ppm):
    """Minimum per-mark tolerance (seconds) from two gaps, ignoring other pulses."""
    h, g = sorted((gap1, gap2))
    if not 0 < h <= g or not 0 <= speed < v or not 0 <= ppm < 1e6:
        raise ValueError("invalid motion model")
    ratio = ((v + speed) / (v - speed)) ** 2 * (1e6 + ppm) / (1e6 - ppm)
    minimum = max(0.0, (g - ratio * h) / (2 * (1 + ratio)))
    return minimum, v * (sqrt(g) - sqrt(h)) / (sqrt(g) + sqrt(h))


def precision(out, tags):
    for j in range(6):
        a, b = trains(tags, j)
        assert a.full and b.full and a.n == b.n == 5
        for v, speed, ppm in product([1450, 1550], [1, 2, 5, 10, 20], [0, 100, 1000]):
            rows = []
            for lo, hi in combinations(range(5), 2):
                slow = (a.clicks[hi] - a.clicks[lo]) / S
                fast = (b.clicks[hi] - b.clicks[lo]) / S
                minimum, needed = bound(slow, fast, v, speed, ppm)
                rows.append((minimum, lo + 1, hi + 1, abs(slow - fast), needed))
            error, start, end, delta, _ = max(rows, key=lambda x: x[0])
            out.put(
                "voice_motion_limit",
                "a_line v speed ppm click1 click2 gap_difference_ms "
                "necessary_ms exact_speed_no_drift",
                2180 + j,
                v,
                speed,
                ppm,
                start,
                end,
                delta * 1000,
                1000 * error,
                max(r[-1] for r in rows),
            )
