"""Physical and selection checks for the position-free timing calculation."""

import unittest
from decimal import Decimal as D
from fractions import Fraction as F
from itertools import product
from types import SimpleNamespace

import numpy as np

import causal_path as c
import pair_path as pair
from verify_causal_path import optimize


class CausalTiming(unittest.TestCase):
    def test_strict_transition(self):
        # With a 0 m point emitter the most favorable 15 ms allowance is exhausted.
        self.assertEqual(c.cap(0, 15, 0), 0)
        self.assertLess(c.cap(0, 16, 0), 0)
        self.assertGreater(c.cap(0, 14, 0), 0)
        # 10 ms real direct arrival lag in the reverse direction, covered by 14.35 m.
        self.assertEqual(c.cap(0, D("25.001"), D("14.35")), 0)
        self.assertEqual(c.cap(0, D("25.001"), 0, D("10")), 0)

    def test_optimization(self):
        for delay, d, echo in product([-480, -50, -15, -1, 0, 45, 970], [0, 20, 30], [0, 80]):
            x = F(delay + 15, 1000)
            u = max(x / F(".9999"), x / F("1.0001")) + F(echo, 1000)
            self.assertAlmostEqual(float(c.cap(delay, 0, d, D(echo))), optimize(u, d), places=7)

    def test_cone_contains_constructed_physical_cases(self):
        rng = np.random.default_rng(21654)
        for _ in range(500):
            v = rng.uniform(1450, 1550)
            s, h, q = rng.normal(size=(3, 3)) * 500
            true_lag = rng.uniform(0, 2)
            emitter = h + (20 + 15 * true_lag) * rng.uniform(-1, 1, 3) / np.sqrt(3)
            start = np.linalg.norm(s - q) / v
            answer = (np.linalg.norm(s - h) + np.linalg.norm(emitter - q)) / v + true_lag
            obs = (answer - start) * rng.uniform(0.9999, 1.0001) * 1000 + rng.uniform(-15, 15)
            self.assertGreaterEqual(float(c.cap(D(obs), 0, 20)), true_lag * 1000 - 1e-8)

    def test_joint_requirement(self):
        q = c.limits([0, 200, 400], [100, 360, 600], [285, 500, 629], 20)
        self.assertLess(q["A2_B1"], 0)
        self.assertLess(q["B2_A1"], 0)
        self.assertGreater(q["starts_C1"], 0)
        self.assertEqual(q["gaps_C1"], q["B2_C1"])
        self.assertLess(q["gaps_C1"], 0)
        self.assertGreater(q["gaps_C2"], 0)
        self.assertLess(q["ends_C2"], 0)

    def test_mark_supersets(self):
        a = SimpleNamespace(times=[0, 5, 50, 150, 300], line=1)
        self.assertEqual(pair.intervals(a, set(), True), (0, 0, 5, 300))
        self.assertEqual(pair.intervals(a, {(1, 1), (1, 5)}, True), (5, 0, 5, 150))
        self.assertEqual(pair.intervals(a, {(1, j) for j in range(1, 6)}, True), (50, 0, 5, 50))
        self.assertEqual(pair.intervals(a, {(1, 3), (2, 1)}, False), (0, 0, 5, 300))

    def test_pressure_abstention(self):
        a = SimpleNamespace(tag="091a", start=5100, end=5820)
        w = (None, a, a, None)
        self.assertIsNone(pair.echo_limit(w, {}, {}, 10))
        self.assertEqual(pair.echo_limit(w, {}, {}, 0), 0)
        a.tag = "other"
        y = np.zeros(200)
        mask = {"other": (0, 15000)}
        sensors = {"other": (12.5, y)}
        self.assertIsNone(pair.echo_limit(w, sensors, mask, 10))
        y[25] = 5
        self.assertEqual(pair.echo_limit(w, sensors, mask, 1), D("21.52") / D("1.435"))
        y[25] = np.nan
        self.assertIsNone(pair.echo_limit(w, sensors, mask, 1))


if __name__ == "__main__":
    unittest.main()
