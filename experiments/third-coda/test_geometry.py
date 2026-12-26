"""Arrival order, camera, coverage and counterexamples."""

import unittest
from itertools import combinations

import numpy as np

from depth_gap import measure
from joint_clock import check, midpoint, overlap, sketch
from photo_clock import residuals, scan, starts
from wearer_geometry import Envelope, bounds


class Assignment(unittest.TestCase):
    def test_mobile(self):
        # C at the shallow tag a, X at b, Y at c. Random movement between
        # emissions and receipts. Positions for different arrivals need not be equal.
        rng = np.random.default_rng(815)
        cfg = Envelope()
        rejected = 0
        for i in range(600):
            p = rng.uniform(100, 820)
            start_y = 0
            start_x = rng.uniform(-0.149, 0.149)
            start_c = rng.uniform(1, 8)
            loc = {k: rng.uniform(-4000, 4000) for k in ("a", "b")}
            a0 = np.array([0.0, 0.0, rng.uniform(0, 10)])
            b0 = np.array([rng.normal(0, 100), 0.0, rng.uniform(0, 10)])
            ca = a0 + np.array([2.0, 3.0, 1.0])
            bx = b0 + np.array([0.7, 1.0, 2.0])
            cy = np.array([rng.normal(0, 200), 10.0, p - 7])
            va, vb = rng.uniform(-2, 2, (2, 3))

            def stamp(pos, origin, vel, time, name):
                # Solve the travel to the moving receiver by contraction.
                direct = 0
                for it in range(12):
                    direct = np.linalg.norm(pos - origin - vel * direct) / 1500
                return time + direct + loc[name] + rng.uniform(-0.005, 0.005)

            ta_y = stamp(cy, a0, va, start_y, "a")
            ta_c = stamp(ca, a0, va, start_c, "a")
            tb_y = stamp(cy, b0, vb, start_y, "b")
            tb_x = stamp(bx, b0, vb, start_x, "b")
            tb_c = stamp(ca, b0 + vb * start_c, vb, start_c, "b")
            from_b = measure(tb_x - tb_y, p, 12, cfg)
            D = (tb_x - tb_c) + (ta_c - ta_y)
            # Place the origin at the measured Y on a. An extreme synthetic
            # range can invalidate the ±1 s pressure window. Check abstention.
            self.assertLessEqual(from_b["bound_ms"] / 1000, start_x + 1e-8)
            if D - 20 / 1450 - 0.015 - 0.010 - 0.15 < -1:
                with self.assertRaises(AssertionError):
                    bounds(D, 0, p, 12, cfg)
                rejected += 1
            else:
                cross = bounds(D, 0, p, 12, cfg)
                self.assertLessEqual(cross["lower_ms"] / 1000, start_x + 1e-8)
            self.assertAlmostEqual(
                measure((tb_x + 891) - (tb_y + 891), p, 12, cfg)["bound_ms"],
                from_b["bound_ms"],
                places=7,
            )

        self.assertTrue(0 < rejected < 600)

    def test_boundary(self):
        cfg = Envelope(local=0, depth_error=0, mark=0, drift=0, low=1500, high=1500)
        self.assertTrue(measure(0, 225, 0, cfg)["excluded"])
        self.assertFalse(measure(0, 224.999, 0, cfg)["excluded"])
        self.assertTrue(measure(0.094, 220, 10, cfg)["excluded"])
        self.assertFalse(measure(-0.094, 220, 10, cfg)["excluded"])
        self.assertLess(bounds(0.0, 0.0, 0.0, 10, Envelope())["lower_ms"], 0.0)
        self.assertGreater(bounds(0.0, 0.0, 520.0, 10, Envelope())["lower_ms"], 150)

    def test_opposite(self):
        for gap in (0.0, 0.25, -0.25, 1.3):
            first = (0.0, 0.075, 4.0)
            delays = (-158.4, -158.401, -158.4)
            radii, allowed = sketch(50, 5, 0.075, 1500, delays, 5, gap)
            emit, coords, minimum, error = check(
                50, 5, 1500, delays, radii, midpoint(allowed), first, gap
            )
            self.assertGreater(minimum, 0.0)
            self.assertLess(error, 1e-9)
            self.assertAlmostEqual(emit[1] - emit[0], gap)
        self.assertIsNone(midpoint((2, 1)))
        self.assertAlmostEqual(overlap(0.2, 0.3, -0.25), 0.05)
        self.assertEqual(overlap(0.2, 0.3, 0.3), 0)

    def test_photographs(self):
        def brute(tails, dive, u, tol):
            return max(
                k
                for k in range(min(len(tails), len(dive)) + 1)
                if any(
                    all(abs(a - b - u) <= tol for a, b in zip(left, right))
                    for left in combinations(tails, k)
                    for right in combinations(dive, k)
                )
            )

        rng = np.random.default_rng(158)
        for _ in range(50):
            times = sorted(rng.choice(40, 4, replace=False) + 30000)
            profile = sorted(rng.choice(40, 6, replace=False))
            matches = scan(times, profile, 5)
            for u in range(29950, 30051, 3):
                self.assertEqual(len(matches.get(u, [])), brute(times, profile, u, 5))
        self.assertEqual(residuals([11, 12], [10], 0, 5), [1])
        self.assertEqual(
            starts(np.array([1.0, 2.0, 11.0, 6.0, 2.0, 7.0, 100.0, 1.0]), 0, 8, 5, 10), [2, 5]
        )
        self.assertEqual(
            starts(np.array([1.0, 2.0, 11.0, 6.0, 2.0, 7.0, 100.0, 1.0]), 2, 8, 5, 100), [5]
        )
