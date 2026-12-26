"""Synthetic tests of availability, floor, weighting and optional click loss."""

import unittest
from decimal import Decimal as D
from fractions import Fraction as F
from random import Random
from types import SimpleNamespace

import first_interval as f
import first_weight
import weight_limits


class FirstInterval(unittest.TestCase):
    def test_strict_availability(self):
        # 30 m plus 15 ms. Right at a 200 ms deadline, the second arrival
        # can fail if it trails C by 165 ms but clears with a 164 ms delay.
        self.assertTrue(f.available(D(164), D(10), D(0), 200, 0))
        self.assertFalse(f.available(D(10), D(165), D(0), 200, 0))
        self.assertFalse(f.available(D(64), D(65), D(0), 200, 100))
        self.assertTrue(f.assured(D(222), 200))
        self.assertFalse(f.assured(D(221), 200))
        low, high = f.bounds(D(80), D(10))
        self.assertAlmostEqual(float(low), -85 - 30 / 1.45)
        self.assertAlmostEqual(float(high), -55 + 20 / 1.45)

    def test_dont_take_midpoint_of_clipped_forecasts(self):
        def x(d):
            return SimpleNamespace(gaps=[D(d)])

        q = f.Case("near", x(50), x(310), x(240), x(140), True, False)
        self.assertEqual(q.errors(200), (40, 70, 40, 40))
        self.assertEqual(q.errors(200, True), (90, 170, 40, None))
        self.assertEqual(f.errors([q], 200)[-1], 0)

    def test_equal_and_clipped_intervals(self):
        fit = first_weight.optimize
        self.assertEqual(fit([(120, 120, 350)], 200)[:5], (0, 150, 0, 0, 150))
        self.assertEqual(fit([(100, 180, 210)], 200)[:5], (0, 10, 0, 0, 10))
        self.assertEqual(fit([(260, 360, 330)], 200)[:5], (F(3, 10), 0, 70, 30, 0))
        self.assertEqual(fit([], 200), (None,) * 6)
        with self.assertRaises(ValueError):
            fit([(210, 300, 200)], 200)

    def test_weight_changes_by_case(self):
        same = [(200, 400, 220), (200, 400, 380)]
        w, best, _, _, oracle, _ = first_weight.optimize(same, 200)
        self.assertEqual((w, best, oracle), (F(1, 10), 80, 0))

    def test_rational_envelope(self):
        rng = Random(513)
        for t in (0, 200):
            for _ in range(75):
                cases = [
                    (rng.randrange(500), rng.randrange(500), t + rng.randrange(1, 350))
                    for _ in range(rng.randrange(1, 8))
                ]

                def at(w):
                    floor = type(w)(t)
                    return sum(abs(y - max(floor, w * a + (1 - w) * b)) for a, b, y in cases) / len(
                        cases
                    )

                w, best, ga, gb, oracle, size = first_weight.optimize(cases, t)
                self.assertEqual(at(w), best)
                self.assertEqual(at(F(0)) - best, gb)
                self.assertEqual(at(F(1)) - best, ga)
                self.assertGreaterEqual(best, oracle)
                self.assertGreaterEqual(size, 3)
                grid = min(at(i / 500) for i in range(501))
                self.assertGreaterEqual(grid + 1e-8, float(best))
                self.assertLessEqual(grid - float(best), 0.5 + 1e-8)

    def test_earlier_forms(self):
        a = SimpleNamespace(start=12000, tag="061b", scene=("rec", "bout"))

        def item(t):
            return SimpleNamespace(
                start=t, end=t + 100, tag=a.tag, scene=a.scene, wearer=True, complete=True
            )

        self.assertIsNone(f.earlier([item(1999)], a))
        self.assertEqual(f.earlier([item(2000)], a).start, 2000)
        self.assertIsNone(f.earlier([item(5000), item(5000)], a))
        self.assertIsNone(f.earlier([item(5000), item(11900)], a))

    def test_multiplicity_of_later_deletions(self):
        x = SimpleNamespace(line=3, n=6, complete=True)
        self.assertEqual(
            weight_limits.choices(x, {(3, 2), (3, 3), (3, 5)}), {(1, 2): 4, (1, 3): 2, (1, 4): 2}
        )
        with self.assertRaises(ValueError):
            weight_limits.choices(x, {(3, 1), (3, 2), (3, 3), (3, 4)})
