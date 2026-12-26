"""Independent literal checks on directional shifts and time matching."""

import unittest

import numpy as np

from floor import Call, Points, vectors
from floor_activity import confirmed, rotate, timing
from floor_audio import Peaks
from floor_shifts import Directional, literal


def make(t, n, angle, step):
    return Call(t + step * np.arange(n), vectors([angle], [3])[0], -1, ())


class ShiftTests(unittest.TestCase):
    def test_components(self):
        seq = [make(t, 5, a, 0.21) for t, a in enumerate((0, 21, 7, 30, 14, 100))]
        frame = Directional(seq, 90)
        self.assertEqual(frame.groups.tolist(), [0, 0, 0, 1, 0, 2])

    def test_random(self):
        rng = np.random.default_rng(21638)
        total = np.zeros(3)
        for rep in range(8):
            seq = []
            for t in (40, 63, 82):
                seq.extend(
                    [
                        make(t - 3, 4, 125, 0.34),
                        make(t, 5, 0, 0.16),
                        make(t + [0.09, 0.29, 0.86][rep % 3], 6, 58, 0.21),
                        make(t + 5, 5, 129, 0.21),
                    ]
                )
            for _ in range(rep * 2):
                seq.append(
                    make(
                        rng.uniform(0, 120),
                        rng.integers(4, 8),
                        rng.integers(0, 350),
                        rng.uniform(0.1, 0.35),
                    )
                )
            seq.sort(key=lambda x: x.t)
            f = Directional(seq, 120)
            f.prepare()
            starts = (f.t + rng.uniform(-2, 2, (70, f.k))[:, f.groups]) % 120
            starts[0] = f.t
            starts[1, 2] = starts[1, 1]
            starts[2, 0] = starts[2, 1]
            expected = []
            for line in starts:
                calls = [Call((a.ts - a.t) + b, a.unit, a.track, ()) for a, b in zip(seq, line)]
                ids = np.argsort(line, kind="stable")
                _, q = literal([calls[i] for i in ids], 120, f.groups[ids])
                expected.append(q)
            got = f.tally(starts)
            np.testing.assert_array_equal(got, expected)
            total += got[:, :, 1].sum(axis=0)
        self.assertTrue((total > 5).all())

    def test_interposed(self):
        times = np.array([0.01, 1.0, 2.0, 3.0, 5.0, 8.0, 8.005, 11.0])
        ref = np.array([1.0, 0.0, 0.0])
        u = np.tile(ref, (len(times), 1))
        v = u.copy()
        v[0] = rotate(ref, 60)
        tr = np.zeros(len(u))
        p = Points(times, u, np.ones(len(u)), tr, np.arange(len(u)))
        t = times + 0.0005
        signal = Peaks(t, v, np.arange(len(u)) + 12)
        result = confirmed(signal, p, u, ref, 10, 9.5)
        self.assertEqual(result, [(i, i) for i in (1, 2, 3, 4, 6, 7)])
        calls = [
            make(1.0, 4, 0, 0.2),
            make(2.0, 5, 60, 0.2),
            make(2.07, 5, 110, 0.21),
            make(11.0, 5, 0, 0.2),
        ]
        scores = timing(t, tr, calls)
        self.assertEqual(scores["until_B"], 0)
        self.assertEqual(scores["through_cut"], 1)
        self.assertEqual(scores["later"], 3)
