"""Tests for physical assumptions and matching. No field data required."""

import random
import unittest
from decimal import Decimal as D
from itertools import permutations
from types import SimpleNamespace

import numpy as np

import paths061 as m
from verify_paths061 import direct


class PathTests(unittest.TestCase):
    def test_both_clock_directions(self):
        self.assertEqual(m.span_limit(10, -5), 0)
        self.assertEqual(m.span_limit(10016, 0), 10000)
        self.assertEqual(m.span_limit(15, 9999), -10000)
        self.assertLess(m.span_limit(0, 0), -15)

    def test_nearest_sample_guard(self):
        q = np.arange(99, dtype=float)
        self.assertEqual(m.depths(q, (1, 4)), (D("4.24"), D("45.76")))
        q[10] = np.nan
        for span in [(1, 4), (-1, 4), (5, 10), (5, 4)]:
            with self.assertRaises(ValueError):
                m.depths(q, span)

    def test_two_clock_union(self):
        x = [
            SimpleNamespace(
                complete=True, tag="061b", start=D("7000.1") * 1000, times=(D("7005.4") * 1000,)
            )
        ]
        target, bb, cc, aa = m.windows(x, 30)
        self.assertEqual(target, (6998, 7008))
        self.assertEqual(bb, (6968, 7038))
        self.assertEqual(cc, (3134, 3206))
        self.assertEqual(aa, (11954, 12024))
        self.assertTrue(m.covered("x", bb, {"x": (6968000, 7038001)}))
        self.assertFalse(m.covered("x", bb, {"x": (6968000, 7038000)}))

    def test_assignment_without_order(self):
        g = random.Random(968)
        for _ in range(60):
            a = sorted(g.sample(range(800), 4))
            b = sorted(g.sample(range(800), 6))
            echo = D(g.randrange(180))
            n = max(
                sum(m.span_limit(abs(k - j), 0) <= echo for k, j in zip(a, p))
                for p in permutations(b, len(a))
            )
            self.assertEqual(m.pairs(a, b, echo), n)
            self.assertEqual(m.pairs(b, a, echo), n)
        self.assertEqual(m.pairs([0, 5], [1], 0), 1)
        self.assertEqual(m.pairs([0], [15], 0), 1)
        self.assertEqual(m.pairs([0], [16], 0), 0)

    def test_faster_or_more_reflected(self):
        t = [[0, 70, 200], [25, 135, 300], [100, 231, 350]]
        orig = m.margins(t, D(0))
        changed = m.margins(t, D(66))
        self.assertEqual(len(orig), 9)
        for a, b in zip(orig, changed):
            self.assertAlmostEqual(float(a - b), 66)
        self.assertGreater(orig[6], 0)
        self.assertLess(changed[6], 0)
        self.assertLess(orig[4], 0)
        self.assertGreater(orig[5], 0)

    def test_direct_and_remote(self):
        for x, y in [
            ((0, 10), (80, 140)),
            ((110, 150), (0, 10)),
            ((10, 20), (11, 140)),
            ((0, 1), (11, 20)),
        ]:
            d = m.distance(tuple(map(D, x)), tuple(map(D, y)))
            self.assertAlmostEqual(float(m.increase(d)), direct(x, y))
            self.assertAlmostEqual(float(m.increase(d)), direct(y, x))
        self.assertLess(m.increase(D(0)), 0)
        self.assertGreater(m.increase(D(400)), 450)

    def test_independent_removals(self):
        c = {i: SimpleNamespace(times=[i, i + 1, i + 2, i + 3]) for i in [3, 4, 5]}
        rows = list(m.scenarios(c, 3, {(3, 2), (4, 1), (999, 1)}))
        self.assertEqual(len(rows), 4)
        self.assertEqual(rows[-1], [[3, 5, 6], [5, 6, 7], [5, 6, 7, 8]])
        with self.assertRaises(ValueError):
            list(m.scenarios(c, 3, {(3, 2), (3, 3)}))


if __name__ == "__main__":
    unittest.main()
