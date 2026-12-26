"""Independent linear programming, binomial and edge checks of the causal examples."""

import math
import unittest
from itertools import product

import numpy as np
from scipy.optimize import linprog

import choice
import joint


def direct(margins, maximize=False):
    """Couple observed categories to potential responses, allowing any hidden outcome."""
    k = len(margins[0]) - 2
    latent = [(j, j) for j in range(k + 1)] + [(k + 1, j) for j in range(k + 1)]
    cells = list(product(latent, repeat=len(margins)))
    cost = []
    constraint = np.zeros((len(margins) * (k + 2), len(cells)))
    for ref, cell in enumerate(cells):
        a, *rest = [y for _, y in cell]
        switch = k not in [a, *rest] and a not in rest
        cost.append(int(switch) * (-1 if maximize else 1))
        for j, (x, _) in enumerate(cell):
            constraint[j * (k + 2) + x, ref] = 1.0
    lp = linprog(cost, A_eq=constraint, b_eq=np.ravel(margins), bounds=(0, None))
    assert lp.success
    return -lp.fun if maximize else lp.fun


class Choice(unittest.TestCase):
    def test_linear_program(self):
        rng = np.random.default_rng(26)
        for k in (2, 4, 7):
            for i in range(12):
                p = rng.dirichlet([0.3] * (k + 2), size=3)
                # Reduce losses in some problems to force nontrivial changes.
                if i < 6:
                    p[:, -2:] = 0
                    p /= p.sum(axis=1, keepdims=True)
                m = rng.multinomial(100, p).tolist()
                low, high = choice.limits(100, *m[:2])
                self.assertAlmostEqual(low, direct(m[:2]))
                self.assertAlmostEqual(high, direct(m[:2], True))
                self.assertAlmostEqual(joint.forced(100, *(r[:-2] for r in m)), direct(m))

    def test_unavoidable(self):
        self.assertEqual(choice.limits(10, [2, 8, 0, 0], [8, 2, 0, 0]), (6, 10))
        self.assertEqual(joint.forced(10, [8, 2], [2, 8], [2, 8]), 4)
        self.assertEqual(joint.forced(10, [6, 4], [4, 6], [4, 6]), 0)
        self.assertEqual(choice.limits(10, [0, 0, 0, 10], [0, 0, 0, 10]), (0, 10))
        self.assertEqual(choice.limits(10, [0, 0, 10, 0], [0, 0, 0, 10]), (0, 0))
        self.assertEqual(choice.limits(10, [4, 1, 5, 0], [3, 2, 5, 0]), (0, 3))
        with self.assertRaises(ValueError):
            choice.limits(12, [4, 1, 5, 0], [3, 2, 5, 0])
        with self.assertRaises(ValueError):
            joint.forced(10, [5, 6], [3, 2], [2, 3])

    def test_exact(self):
        for n in (1, 5, 6, 8, 24, 53, 128, 260):
            targets = []
            for size in range(n + 1):
                tail = 0
                for t in range(size, -1, -1):
                    tail += math.comb(size, t)
                    if 40 * tail > 2**size:
                        targets.append(t + 1)
                        break
            self.assertEqual(targets[-1], choice.critical(n, 0.025))
            for w in set((0, n // 2, (n * 2) // 3, n - 1, n)):
                for budget in (0, 1, n // 10):
                    lower = next(k for k in range(n + 1) if w - budget < k + targets[n - k])
                    self.assertEqual(lower, choice.forced(n, w, budget))
