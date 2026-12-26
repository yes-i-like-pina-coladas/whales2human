"""Repetition, location controls and guarded duration bounds on artificial labels."""

import unittest
from dataclasses import replace
from fractions import Fraction

import numpy as np

from before_choice import Case, history
from rebound import fit
from received_pace import MAIN, check_bounds
from records import MS, S, Timeline
from spectrum import lone, unique
from stretch import transitions
from test_windows import train
from timing_control import bounds, stable


class Pace(unittest.TestCase):
    def setUp(self):
        self.x = train(10, 1, 16 * S)
        self.a = train(11, 2, 18 * S)
        self.b = train(12, 3, 18 * S + 140 * MS, (160, 131, 117, 185))
        self.y = train(13, 1, 20 * S, (121, 129, 160, 169))
        self.sequence = [self.x, self.a, self.b, self.y]

    @staticmethod
    def code(_):
        return "1+1+3"

    def triples(self, seq):
        return list(transitions(Timeline(seq), (0, 39 * S), 1, self.code, lambda _: True))

    def test_change(self):
        (r,) = self.triples(self.sequence)
        self.assertEqual(r.classification("first"), "near")
        self.assertTrue(r.change > 0 and r.classic)
        self.assertFalse(r.cues[0].strong)
        self.assertTrue(stable(self.a, self.b, MS * 4))
        self.assertFalse(stable(self.a, self.b, MS * 5))
        self.assertTrue(lone(Timeline(self.sequence), self.y))
        self.assertFalse(lone(Timeline(self.sequence), self.b))

    def test_scene_boundaries(self):
        self.assertFalse(self.triples([self.x, replace(self.a, scene=("other",)), self.b, self.y]))
        self.assertFalse(
            self.triples([self.x, self.a, self.b, train(14, 1, 18 * S, (130, 165)), self.y])
        )
        seq1 = [self.x, train(21, 2, 16 * S + 400 * MS), self.b, self.y]
        (r,) = self.triples(seq1)
        self.assertFalse(r.cues)
        self.assertEqual(r.n, 2)

    def test_history(self):
        a, b, x, y = self.a, self.b, self.x, self.y
        tape = Timeline(self.sequence)
        self.assertEqual(history(tape, a, self.code), x)
        alt = train(13, 1, 19 * S, (198, 125))
        self.assertEqual(history(Timeline([x, a, b, alt]), a, self.code), x)
        self.assertIsNone(
            history(Timeline([x, a, b, train(13, 1, 17 * S, (128, 145))]), a, self.code)
        )
        w = type("W", (), {"b": b})()
        self.assertTrue(Case(w, y, x, y, "later", True).opening)
        self.assertFalse(Case(w, y, x, alt, "later", False).longer)
        self.assertFalse(Case(w, y, x, None, "unlisted", False).large)

    def test_placements(self):
        a, b, c, d, e = bounds([("t", 2, 3), ("t", 3, 4), ("u", 1, 2)])
        self.assertEqual((a, b, c), (6, 24, 0.25))
        self.assertAlmostEqual(d, float(Fraction(5, 24)))
        self.assertAlmostEqual(e, float(Fraction(1, 3)))

    def test_local(self):
        low, spacing, causal = check_bounds(*MAIN)
        self.assertAlmostEqual(low, 43.79310345)
        self.assertAlmostEqual(spacing, 42.5862069)
        self.assertAlmostEqual(causal, 35.68965517)
        self.assertEqual(check_bounds(0, 0, 0, 0), (0, 0, 0))

    def test_solver(self):
        data = np.arange(80).reshape(40, 2)
        y = np.ones((40, 3))
        self.assertIsNone(fit(data, y, ["a"] * 40, data))
        pred = fit(data, y, list("abcd") * 10, data)
        np.testing.assert_allclose(pred, 1.0, atol=1e-12)

    def test_duplicate_spectral_labels(self):
        sample = [dict(key="1"), dict(key="2 "), dict(key="2"), dict(key=" ")]
        self.assertEqual(unique(sample, "key"), {"1": sample[0], "2": None})
