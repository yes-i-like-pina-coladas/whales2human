"""Tag-motion calibration, scene exclusion and sample timing."""

import unittest
from dataclasses import replace

import numpy as np

import motion
from records import MS, S, Timeline
from test_windows import ACT, TAG, train


class Motion(unittest.TestCase):
    def setUp(self):
        self.x = train(1, 1, 40 * S + 15 * MS)
        self.y = train(2, 2, 40 * S + 107 * MS, (110, 175, 135))
        self.raw = np.random.default_rng(907).normal(size=(2600, 3))

    def test_matrix(self):
        for fs in (10, 12.5):
            for shift in (-4, 0, 2):
                v = motion.feature(motion.differences(self.raw), fs, self.x, shift)
                u = motion.check_template(self.raw, fs, self.x, shift)
                np.testing.assert_allclose(v, u, atol=1e-12)
                self.assertAlmostEqual(np.linalg.norm(v), 1)

    def test_pools(self):
        def pool(*more):
            d = {TAG: Timeline([self.x, self.y, *more])}
            return motion.pools(d, ACT, TAG, self.raw, 10, False)

        self.assertEqual(len(pool()[1]), 1)
        self.assertFalse(pool(train(3, 3, 40 * S + 290 * MS, (107, 115)))[1])
        old = replace(train(4, 1, 65 * S), scene=(TAG, "sw061b00", "x"))
        self.assertEqual(pool(old)[2][4], "old")
        self.assertEqual(pool(train(5, 1, 199 * S))[2][5], "wear")
        self.assertFalse(pool(train(6, 4, 40 * S + 10 * MS))[1])

    def test_exclusion(self):
        far = replace(train(4, 2, 120 * S), scene=(TAG, "unrelated", 3))
        same = train(5, 1, 140 * S)
        close = replace(train(6, 1, self.x.t - 30 * S - self.x.duration), scene=far.scene)
        nearly = replace(train(7, 1, self.x.t - 30 * S - self.x.duration - MS), scene=far.scene)
        self.assertEqual(
            motion.references([far, same, close, nearly], self.x, self.y), [far, nearly]
        )

    def test_plants_and_ties(self):
        x, y = self.x, self.y
        v = motion.plant(np.zeros_like(self.raw), 10, [x, y], 2)
        np.testing.assert_allclose(v.sum(axis=0), 2 * x.n * motion.DIRECTION)
        self.assertEqual(motion.metrics(x, y, (0, 0))[:3], (0.5, 0.5, None))
        self.assertEqual(motion.metrics(x, y, (-1, -2))[:3], (1.0, 0.0, None))
        self.assertEqual(
            motion.metrics(y, replace(x, focal=False), (-1, -2))[:3], (None, None, 1.0)
        )
