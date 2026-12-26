"""Independent arithmetic checks of models and decision rules on artificial observations."""

import math
import unittest
from itertools import product
from statistics import mean, stdev

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import t

import forecast
import identification
import power
import precision
from reports import Tables


def interval(xs):
    if not xs:
        return 0.0, 0.0
    return mean(xs), 0 if len(xs) == 1 else stdev(xs) * t.ppf(0.975, len(xs) - 1) / math.sqrt(
        len(xs)
    )


def one_arm(sample, k, omit):
    """Literal set-wise reference, retraining by deleting each test group."""
    p, kept, pre, post, call, earlier = sample
    groups = [i for i in range(len(p)) if i != omit and kept[i].any()]
    signed = {}
    changes = []
    prior = []
    for i in groups:
        indices = [j for j in np.flatnonzero(kept[i]) if call[i, j, 0] and call[i, j, k]]
        if indices:
            for a, x in [(post, changes), (pre, prior)]:
                x.append(mean([int(a[i, j, 0]) - int(a[i, j, k]) for j in indices]))
        for m in [0, 1]:
            signed[m, i] = [
                (float(p[i]), int(post[i, j, h]), int(earlier[i, j, h]) if m else (-1 if h else 1))
                for j in np.flatnonzero(kept[i])
                for h in (0, k)
                if call[i, j, h]
            ]
    scores = []
    for m in [0, 1]:
        estimates = {
            i: mean(2 * sign * (y - center) for center, y, sign in signed[m, i])
            for i in groups
            if signed[m, i]
        }
        values = []
        for i in groups:
            train = [v for j, v in estimates.items() if j != i]
            d = min(0.30, max(-0.30, mean(train))) if train else 0
            gain = 0.0
            for center, y, sign in signed[m, i]:
                f = center + 0.5 * d * sign
                gain += math.log(f / center if y else (1 - f) / (1 - center))
            values.append(gain / (2 * int(sum(kept[i]))))
        scores.append(values)
    s, r = interval(scores[0])
    u, b = interval([a - c for a, c in zip(*scores)])
    d, w = interval(changes)
    j, h = interval([a - c for a, c in zip(changes, prior)])
    ok = s > 0 and u > 0 and d != 0
    if omit is None:
        ok = (
            ok
            and s > r
            and u > b
            and abs(d) > w
            and j * np.sign(d) > h
            and abs(d - j) < 0.5 * abs(d)
        )
    return len(changes), ok, int(np.sign(d)), max(abs(d) + w, abs(j) + h)


def scalar(data, ratio):
    sets = data[1].sum(axis=2)
    result = []
    for i in range(len(sets)):
        cases = [
            one_arm([x[i] for x in data], k, leave)
            for leave in [None, int(sets[i].argmax())]
            for k in (1, 2)
        ]
        n, ok, sign, radius = zip(*cases)
        valid = min(n) >= 6
        yes = valid and all(ok) and len(set(sign)) == 1
        high = max(radius)
        result.append(
            [
                not valid,
                0,
                yes,
                valid and high < 0.20,
                valid and high < 0.10,
                sets[i].sum(),
                min(n[:2]),
                valid and high < 0.20 * ratio,
                valid and high < 0.10 * ratio,
                yes and high < 0.20,
            ]
        )
    return np.sum(result, axis=0)


class Models(unittest.TestCase):
    def test_decision_against_scalar(self):
        for i, (name, d) in enumerate(power.SCENARIOS):
            rng = np.random.default_rng(2027 + i)
            data = power.scene(rng, name, d, 4, 12)
            factor = power.attenuation(name)
            actual = power.evaluate(
                [power.paired(data, k) for k in (1, 2)], data[1].sum(axis=2), factor
            )
            np.testing.assert_array_equal(actual, scalar(data, factor))
        # Additional fixtures where the gate must pass, in each direction and at equivalence.
        for value in (0, 1, 2):
            p, keep, pre, post, call, sign = power.scene(rng, "null", 0, 2, 12)
            keep[:] = True
            call[:] = True
            pre[:] = False
            post[:] = value == 0
            post[..., 0] = value == 1
            sign[:] = 1
            data = p, keep, pre, post, call, sign
            actual = power.evaluate([power.paired(data, k) for k in (1, 2)], keep.sum(axis=2))
            np.testing.assert_array_equal(actual, scalar(data, 1))
            self.assertEqual(actual[2 if value != 2 else 4], 2)

    def test_error_tree(self):
        for f, s, d, m in product(
            [0, 0.05, 0.1], [0, 0.05, 0.15], [0.0, -0.2, 0.2], [0.4, 0.5, 0.6]
        ):
            observed = np.zeros(3)
            for original, flipped in product(product([0, 1], repeat=3), repeat=2):
                prob = 1.0
                y = []
                for h, (p0, flip) in enumerate(zip(original, flipped)):
                    p = m + (-d if h else d) / 2
                    prob *= (p if p0 else 1 - p) * (f if flip else 1 - f)
                    y.append(p0 ^ flip)
                for order, wt in [([0, 1, 2], 1 - s), ([1, 0, 2], s / 2), ([2, 1, 0], s / 2)]:
                    observed += prob * wt * np.array(y)[order]
            np.testing.assert_allclose(
                observed[0] - observed[1:], d * (1 - 2 * f) * (1 - 1.5 * s), atol=2e-14
            )

    def test_small_optimal(self):
        # Exhaust the exact binary sample space, first taking the most likely ratios.
        for d in (0.1, 0.2):
            powers = []
            for x in product((0, 1), repeat=10):
                h = sum(x[:5]) + 5 - sum(x[5:])
                powers.append(
                    mean([p**h * (1 - p) ** (10 - h) for p in [0.5 - 0.5 * d, 0.5 + 0.5 * d]])
                )
            powers.sort(reverse=True)
            self.assertAlmostEqual(sum(powers[:51]) + 0.2 * powers[51], precision.oracle(5, d))

    def test_solver_and_no_test_labels(self):
        rng = np.random.default_rng(335)
        x = np.column_stack([np.ones(25), rng.normal(size=(25, 37))])
        wt = rng.uniform(0.25, 1.9, 25)
        for y in (rng.integers(2, size=25), np.ones(25)):
            b = forecast.fit(x, y, wt)
            self.assertLess(
                np.linalg.norm(
                    x.T @ (wt * (expit(x @ b) - y)) + np.r_[expit(b[0]) - 0.5, 4 * b[1:]],
                    ord=np.inf,
                ),
                1e-8,
            )

            def value(coef):
                z = coef[0]
                z1 = (1 - 2 * y) * (x @ coef)
                return (
                    wt @ np.logaddexp(0, z1)
                    + 2 * np.sum(coef[1:] ** 2)
                    + 0.5 * sum(np.logaddexp(0, a) for a in [z, -z])
                )

            check = minimize(value, np.zeros(len(b)), method="BFGS", tol=1e-6)
            self.assertAlmostEqual(check.fun, value(b), places=8)
        y = rng.integers(2, size=25)
        g = np.repeat(np.arange(5), 5)
        extra = rng.choice([-1, 1], size=(25, 3))
        v = forecast.predict(x[:, 1:-3], x[:, -3:], extra, y, g, g > 0, g == 0)
        y[g == 0] = 1 - y[g == 0]
        u = forecast.predict(x[:, 1:-3], x[:, -3:], extra, y, g, g > 0, g == 0)
        for key in forecast.MODELS:
            np.testing.assert_array_equal(v[key], u[key])

    def test_exact_bounds(self):
        o = Tables()
        identification.verify_finite(o)
        self.assertEqual(sum(int(v[1]) for v in o.by["proof"][1:]), 92377)
        self.assertEqual(identification.bounds(10, 0, 0, 0, 0), (0, 0, None, None, 0))
        self.assertEqual(identification.bounds(10, 0, 10, 10, 0), (10, 10, 1, 1, 10))
        self.assertEqual(identification.bounds(10, 2, 3, 3, 2), (0, 5, -1, 1, 0))
