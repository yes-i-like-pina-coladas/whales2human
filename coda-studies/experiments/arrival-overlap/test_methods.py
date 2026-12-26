"""Small checks that require no external whale records."""

import unittest

from forecast import clocks
from interlock import compare, fit
from records import Call, S
from templates import stretch


def call(i, focal, seq):
    return Call("example", "example", i, focal, tuple(int(t * 1000) for t in seq))


class Methods(unittest.TestCase):
    def test_midpoint(self):
        a, b = (0, 100000, 200000, 300000), (50000, 150000, 250000)
        self.assertAlmostEqual(fit(a, b, False), 1)
        self.assertAlmostEqual(fit(b, a, False), 1)
        self.assertIsNone(fit(a, (2000, 102000, 202000), False))
        self.assertIsNone(fit(b, (180000, 280000), False))
        self.assertAlmostEqual(fit(a, (10000, 110000, 210000), False), 0.2)

    def test_shift(self):
        a = call(0, False, [1000, 1120, 1240])
        b = call(1, True, [1060, 1180, 1300])
        vals = compare(a, b, 4 * S, 100000, False)
        self.assertEqual(len(vals), 98)
        self.assertEqual(max(vals), 1)

    def test_prefix(self):
        b = call(0, True, [0, 100, 200])
        a = call(1, False, [1100, 1300, 1500])
        outcome = call(2, True, [1500, 1700, 1800])
        later = call(3, False, [1850, 2000, 2200])
        t = 1400000

        def at(seq):
            return next(row for row in clocks(seq, 5 * S, None) if row[0] == t)

        x = at([b, a, outcome, later])
        y = at([b, call(1, False, [1100, 1300])])
        self.assertEqual(x[1], 1)
        self.assertEqual(y[1], 0)
        self.assertEqual(x[2:4], y[2:4])
        self.assertNotEqual(x[4][2], y[4][2])
        for k in (0, 1, 3, 4):
            self.assertEqual(x[4][k], y[4][k])
        self.assertTrue(x[4][0])
        self.assertFalse(x[4][3])

    def test_endpoints(self):
        b = call(0, True, [0, 100, 200])
        for lag, target in [(200, True), (800, False)]:
            x = call(1, False, [1000 - lag, 1300 - lag])
            z = next(clocks([b, x], 1200000, None))
            self.assertEqual(z[4][0], target)
        self.assertEqual(len(list(clocks([b], 1199999, None))), 0)

    def test_scale_invariance(self):
        self.assertLess(max(abs(stretch([0, 5, 20]) - stretch([2, 12, 42]))), 1e-10)


if __name__ == "__main__":
    unittest.main()
