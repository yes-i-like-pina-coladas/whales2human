"""Small checks that do not require external files."""

import unittest
import numpy as np
from social import MS, S, Mark, phase, apart, layers, build
from common import predict
from norway import cases
from peaks import supported


def make(i, role, t):
    return Mark(
        i, "061b", role, tuple((t + x) * MS for x in [0, 100, 200, 300, 400]), "", True
    )


class Checks(unittest.TestCase):
    def test_stack(self):
        seq = [make(1, 1, 0), make(2, 2, 400), make(3, 3, 420), make(4, 1, 821)]
        self.assertEqual(layers({"a": seq})["matches"], 4)

    def test_overlap(self):
        a, b = make(1, 2, 0), make(2, 3, 50)
        self.assertAlmostEqual(phase(a.clicks, b.clicks), 1)
        self.assertFalse(apart(a.clicks, make(3, 1, 2).clicks, 2 * MS))

    def test_selected_c(self):
        earlier = make(1, 3, 0)
        pair = [make(2, 1, 1000), make(3, 2, 1050)]

        def score(t, role):
            return build({"a": [earlier, *pair, make(4, role, t)]})

        self.assertFalse(score(1850, 3))
        yes = score(1851, 3)[0]
        no = score(1851, 4)[0]
        self.assertEqual(yes.x, no.x)
        self.assertEqual(yes.j, no.j)
        self.assertEqual((yes.c, yes.y, no.y), (1, 1, 0))

    def test_last_donor_minute(self):
        ts = np.arange(8) * 600
        c = (ts, np.zeros(8), np.arange(8))
        x = (ts[:5] + 300, np.ones(5), None)
        rows = cases({"a": x, "b": x, "c": c}, 30)
        self.assertEqual([r[1] for r in rows], [3000, 3600])
        self.assertTrue(all(r[3] == 1 for r in rows))

    def test_count(self):
        peaks = np.arange(6) * 125000
        self.assertTrue(supported(peaks, 0, 6))
        self.assertFalse(supported(peaks, 0, 5))

    def test_constant_column(self):
        x = np.array([[0, 1], [1, 1], [1, 1], [2, 1]])
        y = np.array([0, 1, 0, 1])
        np.testing.assert_allclose(predict(x, y, [[1, 99]]), [0.5])
        self.assertEqual(S, 1000 * MS)


if __name__ == "__main__":
    unittest.main()
