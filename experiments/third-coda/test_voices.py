"""Adversarial and algebraic checks for the two-recorder timing construction."""

import math
import unittest

import numpy as np

from caller_count import Depth, clearance, closest, meet, schedule, timing
from listener_gap import MAIN, compare, limits, measure
from timing_precision import bound
from verify_voices import error_lp, flight


class Paths(unittest.TestCase):
    def test_partial_match(self):
        with self.assertRaises(ValueError):
            measure(dict(x=5, A=7, y=10))
        with self.assertRaises(ValueError):
            limits(0.005, *MAIN)
        with self.assertRaises(ValueError):
            measure(dict(x=2, A=3, B=float("nan"), y=6))

    def test_gap_challenge(self):
        touched = dict(x=0, A=4, B=4.10, y=9)
        windows = {k: limits(g, *MAIN) for k, g in measure(touched).items()}
        remote = {k: v + 998 for k, v in touched.items()}
        self.assertEqual(compare(windows, remote), "unresolved")
        remote["A"] += 0.15
        self.assertEqual(compare(windows, remote), "exclude_A")
        remote["B"] += 0.15
        self.assertEqual(compare(windows, remote), "exclude_AB")
        remote["y"] += 0.2
        self.assertEqual(compare(windows, remote), "abstain")

    def test_intersection(self):
        for side in (-1, 1):
            p = meet(50, 45, 30, 5, 3, 7, side)
            self.assertAlmostEqual(math.dist(p, (0, 0, 3)), 30)
            self.assertAlmostEqual(math.dist(p, (50, 0, 7)), 75)
            self.assertGreater(p[1] * side, 0)
        self.assertIsNone(meet(50, 55, 30, 5, 3, 7, 1))
        self.assertIsNone(meet(50, -32, 30, 5, 3, 7, 1))

    def test_intermediate_collision(self):
        self.assertEqual(closest((-2, 4), (2, 4)), 4)
        self.assertEqual(closest((0, 5), (0, 5)), 5)
        self.assertEqual(
            clearance({"V": [(1, (2, 1)), (2, (-2, 1))], "a": [(0, (0, 1)), (3, (0, 1))]}), 0
        )

    def test_moving_receiver(self):
        trace = np.arange(100, dtype=float) * 0.1
        # Depth grows 1 m/s, emitter overhead at t=5.
        self.assertAlmostEqual(flight((0, 0, 0), 5, 0, trace, 0, 1500), 5 + 5 / 1499)

    def test_interpolation(self):
        trace = Depth([-0.4, 1, 1.1, 1.4], 10)
        self.assertAlmostEqual(trace.at(0.05), 0.5)
        self.assertAlmostEqual(trace.speed(0.09, 0.11), 10)
        with self.assertRaises(ValueError):
            trace.at(-0.001)

    def test_emitters(self):
        first = [(2, j, "C", j * 0.2, None) for j in range(5)]
        second = [(3, j, "V", 0.1 + j * 0.2, None) for j in range(5)]
        self.assertTrue(schedule(first + second))
        self.assertFalse(schedule(first + [(i, j, "C", t, p) for i, j, _, t, p in second]))

    def test_reverse(self):
        self.assertEqual(timing({2: [0.20, 1.5], 3: [0, 1]})[2], "offset")
        self.assertEqual(timing({2: [0, 1.5], 3: [0.1, 1]})[2], "near")
        self.assertEqual(timing({2: [0, 1.5], 3: [1.75, 2]})[2], "stagger")

    def test_clock_bound(self):
        self.assertEqual(bound(0.3, 0.3, 1450, 5, 0), (0, 0))
        v = 1500
        s = 5
        a, b = (v + s) / (v - s), (v - s) / (v + s)
        lower, required = bound(a, b, v, s, 0)
        self.assertAlmostEqual(lower, 0.0)
        self.assertAlmostEqual(required, s)
        self.assertAlmostEqual(bound(a, b, v, 0, 0)[0], (a - b) / 4)
        self.assertGreater(bound(a, b, v, 1, 0)[0], bound(a, b, v, 1, 1000)[0])

    def test_independent_lp(self):
        x = np.array([0, 0.200, 0.400, 0.6, 0.8])
        y = x + np.array([0.001, -0.001, 0.001, -0.001, 0.001])
        self.assertAlmostEqual(error_lp([x, y], 1450, 0, 0), 0.5)
        self.assertAlmostEqual(error_lp([x, y], 1450, 5, 0), 0.0)
