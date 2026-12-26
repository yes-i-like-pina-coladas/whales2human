"""Boundary checks for travel, unknown order and timing of C's first emission."""

import unittest
from types import SimpleNamespace

from delivery import lead, state, timing
from records import MS
from test_windows import train


def span(start, end):
    return SimpleNamespace(t=start * MS, end=end * MS)


class Delivery(unittest.TestCase):
    def test_both_orders_can_be_near(self):
        stable, first, limit = timing(span(0, 800), span(16, 820), "near", 20)
        self.assertTrue(stable)
        self.assertFalse(first)
        self.assertAlmostEqual(limit, 86.275)

    def test_exact_boundary_and_extra_tolerance(self):
        a = span(0, 850)
        self.assertTrue(timing(a, span(135, 910), "near", None)[0])
        self.assertFalse(timing(a, span(135, 910), "near", 0)[0])
        self.assertTrue(timing(a, span(165, 910), "offset", 0)[0])
        self.assertTrue(timing(a, span(485, 910), "offset", 0)[0])
        self.assertFalse(timing(a, span(486, 910), "offset", 0)[0])
        self.assertTrue(timing(a, span(1015, 1300), "stagger", 0)[0])
        self.assertFalse(timing(a, span(1014, 1300), "stagger", 0)[0])
        self.assertTrue(timing(a, span(1335, 1600), "stagger", 0)[0])
        self.assertFalse(timing(a, span(1336, 1600), "stagger", 0)[0])
        self.assertFalse(timing(a, span(50, 164), "near", 0)[0])
        self.assertTrue(timing(a, span(50, 165), "near", 0)[0])

    def test_signal_availability_and_lag(self):
        a, b = train(1, 2, 0), train(2, 3, 90 * MS)
        c = train(3, 1, 190 * MS)
        self.assertEqual(state(lead(a, b, c, "starts", None), 100), "no")
        self.assertEqual(state(lead(a, b, c, "starts", 20), 100), "uncertain")
        self.assertEqual(state(lead(a, b, c, "starts", 20), 50), "yes")
        self.assertEqual(state(lead(a, b, c, "thirds", 20), 0), "no")
        self.assertEqual(state(lead(a, b, c, "ends", 20), 0), "no")
        self.assertEqual(state(lead(a, b, None, "ends", 20), 0), "missing")
        with self.assertRaises(ValueError):
            timing(a, b, "unknown", 10)


if __name__ == "__main__":
    unittest.main()
