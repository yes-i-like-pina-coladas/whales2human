"""The bottom-recording checks with literal point and assignment references."""

import unittest
from collections import Counter, defaultdict

import numpy as np

from floor import Call, Points, copied, detect, seeds, separate, slow, vectors, windows
from floor_study import add_plants, hits


def points(t, bearing, level=None):
    n = len(t)
    return Points(
        np.asarray(t),
        vectors(bearing, np.repeat(10.0, n)),
        np.repeat(20.0, n) if level is None else np.asarray(level),
        np.repeat(-1, n),
        np.arange(n),
    )


def run(t, delta, bearing, k):
    return Call(t + np.asarray(delta), vectors([bearing], [10])[0], k, ())


class Floor(unittest.TestCase):
    def test_seed(self):
        rng = np.random.default_rng(42)
        for _ in range(50):
            t = np.round(np.sort(rng.uniform(0, 5, 50)), 2)
            v = points(t, rng.normal(0, 20, len(t)))
            for pre in (0.3, 0.55):
                expected = []
                for i, x in enumerate(t):
                    if x < 0.5 + pre or list(t).count(x) > 1:
                        continue
                    others = [
                        t[j] - x
                        for j in range(len(t))
                        if i != j and np.degrees(np.arccos(np.clip(v.u[i] @ v.u[j], -1, 1))) <= 8
                    ]
                    if any(-pre <= y < 0.025 for y in others):
                        continue
                    if any(0.025 <= y <= 0.55 for y in others):
                        expected.append(i)
                self.assertEqual(list(seeds(v, pre)), expected)

    def test_copy(self):
        rng = np.random.default_rng(745)
        for _ in range(100):
            xs = np.sort(rng.uniform(2, 3, rng.integers(3, 10)))
            ys = xs - rng.uniform(0.012, 1.8) + rng.normal(0, 0.005, len(xs))
            t = np.sort(np.r_[xs, ys])
            ds = [x - y for x in xs for y in ys if 0.012 <= x - y <= 2.5]
            k = max([sum(d <= e <= d + 0.007 for e in ds) for d in ds] + [0])
            self.assertEqual(bool(copied(t, np.searchsorted(t, xs))), k >= max(3, len(xs) * 0.75))

    def test_echo(self):
        x = np.array([5, 5.1, 5.2, 5.3, 5.44, 5.65])
        ts = np.r_[x, x + 0.034]
        order = np.argsort(ts)
        p = points(ts[order], np.repeat([0, 105], 6)[order])
        (c,) = detect(p, 60)
        self.assertTrue(slow(c))
        self.assertEqual(tuple(c.ts), tuple(x))
        self.assertFalse(slow(detect(p.turn(60), 60)[0]))
        self.assertEqual(hits(x, x + 0.02), (0, 0))
        self.assertEqual(hits(x, x + 0.004), (1, 6))
        self.assertEqual(hits(x, x[[1, 1, 2]]), (1, 2))

    def test_shoulder(self):
        ts = [5, 5.40, 5.51, 5.70, 5.90, 6.12]
        p = points(ts, [0] * 6, [10, 20, 20, 20, 20, 20])
        self.assertEqual([x.n for x in detect(p, 60)], [5])
        self.assertEqual(detect(p, 60, 0.55), [])

    def test_windows(self):
        z = run(32, [0, 0.1, 0.2, 0.3], 149, 2)
        a = run(40, [0, 0.2, 0.45, 0.65], -172, 0)
        b = run(40.086, [0, 0.11, 0.25, 0.52, 0.76], 56, 1)
        q = run(44, [0, 0.15, 0.25, 0.31, 0.4], 151, 2)
        early = run(41, [0, 0.1, 0.2], 148, 2)
        other = run(42, [0, 0.1, 0.2], 160, 3)
        table = defaultdict(Counter)
        self.assertFalse(separate(run(0, [0], 179, 4), run(0, [0], -178, 5)))
        clean = list(windows([z, a, b, q], 68, True, table))
        self.assertEqual(clean, [("near", a, b, z, q, "answer")])
        self.assertEqual(table["near"]["tracks"], 1)
        self.assertEqual(list(windows([z, a, b, early, q], 68, True, table)), [])
        self.assertEqual(list(windows([z, a, b, other, q], 68, True, table))[0][-1], "uncertain")
        self.assertEqual(list(windows([z, a, b], 68, True, table))[0][-1], "unlisted")

    def test_priority(self):
        rng = np.random.default_rng(1902)
        for gap in (0.0, 0.008, 0.016):
            for _ in range(20):
                ds = np.round(rng.uniform(0, 1, 50), 3)
                levels = rng.integers(10, 25, 50)
                p = points(ds[:20], np.zeros(20), levels[:20])
                y = add_plants(p, [ds[20:]], np.zeros((30, 3)), levels[20:], gap)
                keep = []
                for i in sorted(range(50), key=lambda j: (-levels[j], ds[j], j)):
                    if all(abs(ds[j] - ds[i]) >= gap for j in keep):
                        keep.append(i)
                order = sorted(keep, key=lambda j: (ds[j], j))
                self.assertEqual(list(y.ids), [i if i < 20 else 19 - i for i in order])
