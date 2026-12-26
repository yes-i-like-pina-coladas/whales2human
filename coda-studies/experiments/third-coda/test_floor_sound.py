"""Known direct paths, online pace and false split checks."""

import unittest

import numpy as np

from floor import Call, Points
from floor_audio import extract, geometry, match, neighbors, unit
from floor_context import pace


class Direct(unittest.TestCase):
    def test_arrival(self):
        # Positions in order of the four physical channels. Channel 3 is the corner.
        xyz = np.array([[0, 0, 0.512], [0.476, 0, 0], [0, 0, 0], [0, 0.49, 0]])
        row = {"corner": 3, "x_cm": 47.6, "y_cm": 49.0, "up_cm": 51.2}
        matrix = geometry(row)
        t = np.array([0.15, 0.16, 0.421, 0.497, 0.708, 0.724])
        u = unit(np.array([[0.25, 0.78, 0.4], [-0.9, 0.05, 0.6], [0.51, -0.25, 0.33]] * 2))
        expected = t[None, :] - xyz @ u.T / 1500
        for fs in (8000, 16000):
            x = np.random.default_rng(625).normal(0, 0.002, (4, fs))
            for arrival in expected.T:
                z = (np.arange(fs)[None, :] / fs - arrival[:, None]) * 1000
                x += np.exp(-0.5 * (z / 0.17) ** 2) * np.cos(
                    2 * np.pi * (2.45 if fs == 8000 else 4.1) * z
                )
            p = extract(x, fs, matrix)
            self.assertEqual(match(p, t, u), 6)
            self.assertEqual(match(p, t, -u), 0)
            self.assertEqual(match(p, t + 0.2, u), 0)
            # Zero inter-channel delays cannot represent a physical plane wave.
            flat = extract(np.tile(x[0], (4, 1)), fs, matrix)
            self.assertEqual(len(flat.times), 0)

    def test_quiet(self):
        from floor_audio import Peaks

        t = np.array([1.0, 1.4, 1.8, 2.2])
        u = np.array([1.0, 0, 0])
        c = Call(t, u, 1, (0, 1, 2, 3))
        original = np.tile(u, (5, 1))
        marked = Points(np.r_[t, 2.62], original, np.ones(5), np.zeros(5), np.arange(5))
        times = np.r_[t, 0.18, 0.181, 1.004, 1.64, 2.6201, 2.8]
        vectors = np.tile(u, (len(times), 1))
        vectors[-1] = -u
        p = Peaks(times, vectors, np.ones(len(times)) * 13)
        self.assertEqual(neighbors(p, c, u, marked, original), (1, 1, 1, 1, 0))

    def test_steady(self):
        t = np.arange(12) * 0.5
        v = np.tile([1.0, 0, 0], (12, 1))
        z = Call(t[3:7], v[0], 0, (3, 4, 5, 6))
        tracks = np.zeros(12)
        p = Points(t, v, np.ones(12), tracks, np.arange(12))
        rec = pace(z, p, {"whale": tracks, "second": t})
        self.assertTrue(rec["steady"] and rec["continues"] and not rec["quiet1"])
        quiet = p.take((t >= 1.5) & (t <= 3))
        rec = pace(z, quiet, {"whale": np.repeat(-1, 12), "second": t})
        self.assertTrue(rec["quiet1"] and not rec["steady"] and not rec["continues"])
