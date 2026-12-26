"""Independent geometric and signal checks with artificial observations only."""

import unittest
from math import cos, hypot, radians, sin

import numpy as np

from hydrophones import HZ, lag
from paths import angle, excess, joint_bound, radius
from remote import envelope_lag
from reuse import collisions


class Paths(unittest.TestCase):
    def test_radius(self):
        for theta in map(radians, [1, 10, 35, 55.85, 90, 120, 178]):
            for x in [0.1, 1, 7, 30, 40, 120]:
                for z in [0.3, 5, 40, 100]:
                    actual = hypot(x - z * cos(theta), z * sin(theta)) + z - x
                    self.assertAlmostEqual(actual, excess(x, z, theta))
                    self.assertGreaterEqual(actual + 1e-12, z * (1 - cos(theta)))
                    self.assertAlmostEqual(radius(theta, actual / 1.538, 1.538, x), z, places=7)
                    self.assertGreaterEqual(radius(theta, actual / 1.538, 1.538) + 1e-7, z)
        self.assertAlmostEqual(angle(-16.405, 5.029, 0, 1.538), radians(55.8535685), places=7)
        self.assertEqual(angle(0, 0.35, 0.25, 1.538), 0)

    def test_coincidences(self):
        rng = np.random.default_rng(864)
        count = 0
        for _ in range(12000):
            x, y, z = rng.uniform(0.01, 2, 3)
            beta, alpha = sorted(rng.uniform(0, np.pi, 2))
            e = rng.uniform(-0.15, 0.15)
            c = 1.538
            recorded = e + (y - x) / c
            true = (
                e
                + (
                    hypot(y * cos(beta) - z, y * sin(beta))
                    - hypot(x * cos(alpha) - z, x * sin(alpha))
                )
                / c
            )
            if abs(true) < 0.15:
                count += 1
                self.assertLessEqual(
                    min(x, z), joint_bound(alpha, alpha, beta, recorded, c) + 1e-10
                )
        self.assertGreater(count, 500)

    def test_click_polarity_and_delay(self):
        rng = np.random.default_rng(25)
        center = 6000
        ref = rng.normal(size=160)
        for offset in (-2280, -130, 0, 53, 1387):
            x = rng.normal(0, 0.02, 12000)
            x[center + offset - 80 : center + offset + 80] += ref
            dt, r = lag(ref, x, center)
            self.assertAlmostEqual(dt, 1000 * offset / HZ)
            self.assertGreater(r, 0.99)

    def test_envelope_overlap(self):
        rng = np.random.default_rng(114)
        for step in (260, 310, 386):
            y = rng.uniform(size=720)
            y[step:] += y[:-step]
            lags = np.arange(int(96000 * 0.0018), int(0.005 * 96000))
            raw = [np.corrcoef(y[:-i], y[i:])[0, 1] for i in lags]
            self.assertAlmostEqual(lags[np.argmax(raw)] / 96, envelope_lag(y, 96000))

    def test_shared_nonreference(self):
        pairs = [(1000, 15000, 3), (12170, 3830, 6)]
        self.assertEqual(len(list(collisions(pairs, 1))), 1)
        self.assertFalse(list(collisions(pairs, -1)))
        self.assertFalse(list(collisions([pairs[0], (12170, 3830, 3)], 1)))
        with self.assertRaises(ValueError):
            list(collisions(pairs, 0))
