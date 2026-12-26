"""Boundary checks for overlap, pulse masking and the three-train adversary."""

import unittest
from decimal import Decimal
from itertools import product
from random import Random

import bracket
import three_way
from records import MS, S, Timeline
from test_windows import train
from verify_three import brute_trim, swaps, two_stream


class Overlap(unittest.TestCase):
    def test_denominator(self):
        for lag, error, status in [
            (149, 0, "near"),
            (149, 1, "uncertain"),
            (150, 0, "offset"),
            (151, 1, "uncertain"),
            (152, 1, "offset"),
            (500, 0, "offset"),
            (501, 0, "uncertain"),
        ]:
            self.assertEqual(
                three_way.classify([0, 900 * MS], [lag * MS, 850 * MS], error * MS), status
            )
        self.assertEqual(three_way.classify([0, 180 * MS], [80 * MS, 180 * MS], 0), "near")
        self.assertEqual(three_way.classify([0, 180 * MS], [80 * MS, 180 * MS], 1), "uncertain")

    def test_time_of_arrival(self):
        # C's click appears after +35.69 and before -28.79 ms margins.
        times = [-36 * MS, -35 * MS, 28 * MS, 29 * MS]
        self.assertEqual(three_way.incoming(times, 0, 0), (1, 3))
        self.assertEqual(three_way.incoming(times, 100 * MS, 100), (1, 3))
        self.assertEqual(three_way.incoming(times, 0, 100), (0, 0))

    def test_mask_is_simultaneous(self):
        a = train(1, 2, 0, (90, 100, 180))
        b = train(2, 3, 2 * MS, (80, 100, 190))
        c = train(3, 1, 190 * MS, (150, 100, 220))
        tl = Timeline([a, b, c])
        self.assertEqual(three_way.clean(tl, a, 2), (90 * MS,))
        self.assertEqual(three_way.clean(tl, b, 2), (82 * MS, 182 * MS))
        self.assertEqual(three_way.clean(tl, c, 2), c.clicks[1:])
        self.assertEqual(three_way.clean(tl, b, 0), b.clicks)

    def test_assignment_by_enumeration(self):
        rng = Random(87)
        for _ in range(10):
            trio = [(z, *sorted(rng.sample(range(z + 1, 231), 2))) for z in (0, 50, 100)]
            for spacing, limit, ans in swaps(trio):
                for pair, letters in zip([(0, 1), (0, 2), (1, 2)], ["AB", "AC", "BC"]):
                    self.assertEqual(
                        three_way.reassign(trio, spacing, None if limit == "any" else limit, pair),
                        ans[letters],
                    )
            for keep, delta in product((False, True), (0, 2, 10)):
                self.assertEqual(three_way.trim(trio, delta, keep), brute_trim(trio, delta, keep))

    def test_tied_end_is_not_separation(self):
        trio = [[0, 5, 10], [3, 15, 20], [10, 25, 30]]
        self.assertEqual(three_way.trim(trio, 0, False), (None, None))
        self.assertEqual(three_way.trim(trio, 1, True), (0, "AC"))
        self.assertEqual(two_stream(trio), 5)
        self.assertEqual(three_way.trim([[0, 1]] + trio[1:], 5, True), (None, None))


class Pulse(unittest.TestCase):
    def test_hide_both_then_find_anchors(self):
        x, y = train(1, 1, 0), train(4, 1, 8 * S)
        for u, v in product((1, 2), repeat=2):
            a, b = train(2, u, 5 * S), train(3, v, 5 * S + 100 * MS)
            t = Timeline([x, a, b, y])
            self.assertEqual(bracket.flank(t, a, b), (x, y))
            self.assertEqual(bracket.flank(Timeline([a, b, y]), a, b), (None, y))

    def test_compatibility(self):
        self.assertEqual(bracket.distance(30, 40, 29), 10)
        self.assertEqual(bracket.compatible(100, 100, 100), "ambiguous")
        self.assertEqual(bracket.compatible(100, 101, 100), "A")
        self.assertEqual(bracket.compatible(102, 100, 100), "B")
        self.assertEqual(bracket.compatible(101, 101, 100), "none")

    def test_pulse_cleaning(self):
        a = train(1, 2, 0, (40, 50, 80))
        b = train(2, 3, 10 * MS, (75, 80))
        med = bracket.indicator(
            Timeline([a, b]), {1: list(map(Decimal, [5000, 3500, 4000, 10001]))}
        )
        self.assertEqual(med(a, False), 4000)
        self.assertIsNone(med(a, True))


if __name__ == "__main__":
    unittest.main()
