"""Independent small problems and regression properties. No field data required."""

from collections import Counter
import itertools as it
import unittest
import numpy as np
from scipy.optimize import linprog
from numpy.testing import assert_allclose
import acoustics
import array_check
import ascertainment
import bounds
import cadence
import chain
import continuous
import exact
import double
import fragility
import geometry
import imputation
import hawaii_blind
import onset
import other_audio
import paths
import phase
import power
import position
import prediction
import rank_check
import sequence
import tails
import tolerance
from edits import change
from records import Call, Stretch, screened, stretches


def example(t, role=True, line=1):
    return change(Call("test", line, "rec", role, str(role), 0, 0, (), (), 0, ()), t)


def pair(a, b):
    w, o = example(a), example(b, False, 2)
    s, _ = geometry.positions(w, o, [w])
    if not s:
        return None
    return geometry.Placement("tag", "group", 0, 1, "descent", w, o, *s)


def scalar(a, b):
    terms = []
    for x, y in [(a, b), (b, a)]:
        vals = [
            2 * min(t - lower, upper - t) / (upper - lower)
            for lower, upper in zip(x, x[1:])
            for t in y
            if lower < t < upper
        ]
        if vals:
            terms.append(sum(vals) / len(vals))
    return sum(terms) / len(terms) if terms else np.nan


def copy_lp(t):
    t = sorted(np.array(t) - min(t))
    n = len(t)
    k = max(3, (n - 1) // 2)
    for ids in it.combinations(range(n), k * 2):
        for first in it.combinations(ids, k):
            second = [i for i in ids if i not in first]
            if any(j <= i for i, j in zip(first, second)):
                continue
            x = np.array([t[i] for i in first])
            lag = np.array([t[i] for i in second]) - x
            A = np.column_stack([np.ones(k), x])
            opt = linprog(
                [0.0, 0.0],
                np.vstack([A, -A]),
                np.r_[lag, -lag] + 0.002,
                bounds=[(0.002, 0.15), (-0.0125, 0.0125)],
            )
            if opt.success:
                return True
    return False


def copy_free(a, b):
    for k in range(min(len(a), len(b)), 0, -1):
        for x, y in it.product(it.combinations(a, k), it.combinations(b, k)):
            h = np.array(y) - x
            low = np.maximum(h - 2000, 2000)
            high = np.minimum(h + 2000, 2000000)
            if np.all(
                low[:, None] <= high[None, :] + 0.0125 * abs(np.subtract.outer(x, x))
            ):
                return k
    return 0


class AcousticChecks(unittest.TestCase):
    def test_forecast_warp_and_unseen_suffix(self):
        # Known opposite signs and unequal time warps across the two channels.
        rng = np.random.default_rng(1282)
        ref = rng.normal(size=(3100, 2))
        b = prediction.Bank(ref)
        shift = np.array([43, -22])
        rate = np.array([1.019, 0.986])
        p = np.arange(len(ref)) - tails.ANCHOR
        y = np.array(
            [
                b.f((p + d) / r)[:, i] * g
                for i, (d, r, g) in enumerate(zip(shift, rate, [-0.5, 2.1]))
            ]
        ).T
        windows = y[tails.ANCHOR - 48 : tails.ANCHOR + 576]
        _, actual_d, actual_r = b.estimate(windows)
        assert_allclose(shift, actual_d)
        assert_allclose(rate, actual_r)
        assert_allclose(b.evaluate(y, tails.ANCHOR), [1, 1], atol=2e-6)
        y[tails.ANCHOR + 600 :] *= -1
        assert_allclose(b.evaluate(y, tails.ANCHOR), [-3, -3], atol=0.01)

    def test_linear_echo_against_linear_programs(self):
        rng = np.random.default_rng(59)
        cases = [[0, 0.10, 0.20, 0.205, 0.41, 0.42], [0, 0.03, 0.06, 0.09, 0.12, 0.15]]
        for k in range(10):
            x = np.cumsum(rng.uniform(0.035, 0.18, 3))
            cases.extend(
                [
                    np.r_[
                        x,
                        x + rng.uniform(0.005, 0.15) + x * rng.uniform(-0.015, 0.015),
                        rng.random(k % 3),
                    ],
                    rng.uniform(0, 0.61, 6 + k % 3),
                ]
            )
        for t in cases:
            self.assertEqual(acoustics.plausible_copy(t), copy_lp(t))

    def test_variable_echo_against_exhaustive(self):
        rng = np.random.default_rng(15344)
        for k in range(40):
            a = np.sort(rng.integers(100000, 1000000, 4))
            b = np.sort(
                a + 30000 + rng.integers(-5000, 5000, 4)
                if k % 2
                else rng.integers(0, 1200000, 5)
            )
            self.assertEqual(
                hawaii_blind.copy_number(a, b), (copy_free(a, b), copy_free(b, a))
            )

    def test_geometric_clustering(self):
        rng = np.random.default_rng(3451)
        for n in range(6, 13):
            for _ in range(5):
                z = rng.normal(size=(n, 2))
                a, b = array_check.sweep(z)
                c, d = array_check.brute(z)
                self.assertTrue(np.array_equal(a, c))
                self.assertAlmostEqual(b, d)
        self.assertIsNone(array_check.sweep(np.ones((8, 2)))[0])

    def test_held_out_tail_and_no_target_use(self):
        rng = np.random.default_rng(7272)
        signal = rng.normal(size=(3200, 2))
        u = np.array([scale * signal for scale in [1.0, 2.0, 0.5, 1.3, 1.2]])
        ant = tails.ANCHOR
        target = slice(ant + 925, ant + 1050)
        pred = tails.leave_one(u, tails.alignment(u), 3)
        assert_allclose(pred[target], u[3, target], atol=1e-10)
        u[3, target] += rng.normal(0, 100, (125, 2))
        assert_allclose(pred, tails.leave_one(u, tails.alignment(u), 3))

    def test_long_waveform_against_direct(self):
        rng = np.random.default_rng(753)
        u = rng.normal(size=(5200, 2))
        p = tails.ANCHOR
        refs = [u[800 - p : 800 + 1800].copy(), rng.normal(size=(2160, 2))]
        for h in [-1, -2, np.array([0.3, 0.7, 0.01])]:
            loc, cc = chain.long_score(u, refs, h, 700, 860)
            x = chain.transform(u, h)
            for i, ref in enumerate(refs):
                s = chain.transform(ref, h)[p - chain.PRE : p + chain.POST]
                vectors = [x[k - chain.PRE : k + chain.POST] for k in range(700, 860)]
                scores = [
                    v @ s / np.linalg.norm(s) / np.linalg.norm(v) for v in vectors
                ]
                self.assertAlmostEqual(cc[i], max(scores))
                self.assertEqual(loc[i], np.argmax(scores) + 700)
            self.assertAlmostEqual(cc[0], 1.0)
            self.assertEqual(loc[0], 800)

    def test_candidate_omission(self):
        w = example([0.1, 0.2, 0.3])
        o = example([0.109, 0.219, 0.31], False, 2)
        f = example([0.099, 0.28, 0.46], False, 3)
        h = list(other_audio.candidates([w, o, f]))
        self.assertEqual([(i, j) for _, _, i, j in h], [(0, 0), (2, 2)])
        self.assertFalse(list(other_audio.candidates([w, o], [(1, 10)], True)))
        self.assertFalse(list(other_audio.candidates([w, o], [(1, 2)])))


class PulsePairingChecks(unittest.TestCase):
    def test_linear_paths_and_swap(self):
        rng = np.random.default_rng(1905)
        z = rng.normal(size=(8, 2, 2, 86))
        x = np.apply_along_axis(np.convolve, -1, z, np.array([1.0, -0.3, 0.5]))
        y = np.apply_along_axis(np.convolve, -1, z, np.array([0.5, 0.4, -1.0]))
        chosen, rival = double.comparison(x, y, 8)
        assert_allclose(chosen, 1.0, atol=1e-12)
        self.assertTrue((rival < 0.65).all())
        for i, k in it.product(range(len(x)), range(2)):
            q = np.convolve(x[i, 0, k], y[i, 0, k])
            r = np.convolve(x[i, 1, k], y[i, 1, k])
            h = np.correlate(q, r, "full") / (np.linalg.norm(q) * np.linalg.norm(r))
            self.assertAlmostEqual(rival[i, k], max(abs(h[len(q) - 9 : len(q) + 8])))
        a, b = double.comparison(x, y[:, ::-1], 8)
        assert_allclose(a, rival)
        assert_allclose(b, chosen)

    def test_delay_chain_against_brute(self):
        rng = np.random.default_rng(3334)
        for _ in range(24):
            u = np.array([[i * 0.216, i * 0.216 + 1.19] for i in range(6)])
            v = u + np.cumsum(rng.uniform(-0.003, 0.003, 6))[:, None] + 0.102
            v[rng.integers(len(v))] += 0.020
            # One possible link per time, final event lies outside overlap.
            ok = []
            for n in range(6):
                for sub in it.combinations(range(5), n):
                    if all(
                        max(abs((v[j] - u[j]) - (v[i] - u[i])))
                        <= 0.001 + 0.01 * (u[j, 0] - u[i, 0])
                        for i, j in zip(sub, sub[1:])
                    ):
                        ok.append(sub)
            answer = min(ok, key=lambda z: (-len(z), tuple(reversed(z))))
            self.assertEqual(double.matching(u, v), [(j, j) for j in answer])


class GeometryChecks(unittest.TestCase):
    def test_fill_only_from_distinct_groups(self):
        from types import SimpleNamespace
        from dataclasses import replace

        q = replace(example([1, 1.1, 1.3]), tag="x")

        def donor(line, tag, role=True):
            return replace(example([2, 2.1, 2.15, 2.3], role, line), tag=tag)

        bank = [
            donor(2, "same"),
            donor(3, "other", False),
            donor(5, "next"),
            donor(4, "other"),
        ]
        st = SimpleNamespace(group={"x": 1, "same": 1, "other": 2, "next": 3})
        self.assertEqual(
            imputation.Library(st, bank, False).offer(q),
            [(1.1 + 0.05, i) for i in [3, 4, 5]],
        )
        self.assertEqual(
            imputation.Library(st, bank, True).offer(q),
            [(1.1 + 0.05, i) for i in [4, 5]],
        )

    def test_scalar_score_and_rank(self):
        rng = np.random.default_rng(4345)
        for _ in range(50):
            a = np.r_[0, np.cumsum(rng.uniform(0.08, 0.31, 4))]
            b = np.r_[0, np.cumsum(rng.uniform(0.05, 0.4, 3))]
            z = rng.uniform(-0.15, 0.15, 20)
            assert_allclose(
                geometry.score(a, b, z), [scalar(a, b + d) for d in z], atol=1e-13
            )
            p = pair(a, b + z[0])
            if p is not None:
                self.assertEqual(
                    p.best,
                    10 * sum(p.scores > p.scores[p.actual] + 1e-10) < len(p.scores),
                )
                self.assertLessEqual(len(p.scores), 200)
                self.assertTrue(all(paths.valid(a, b, p.offsets)))
        self.assertAlmostEqual(scalar([0, 2, 4], [1, 3]), 1.0)

    def test_timing_vertex_on_discrete_hexagon(self):
        rng = np.random.default_rng(1311)
        e = 3
        X, Y, Z = np.array(list(it.product(range(-e, e + 1), repeat=3))).T
        for _ in range(100):
            d, n, m, k, h = map(
                int, [60, *rng.integers(-46, 46, 2), *rng.integers(1, 10, 2)]
            )
            val = rank_check.vertex(d, n, m, k, h, e)
            z = 2 * Z - X - Y
            v = Y - X
            ds = (1 - abs(m + z) / (d + v)) / h - (1 - abs(n + z) / (d + v)) / k
            self.assertLessEqual(float(val), np.min(ds) + 1e-12)

    def test_bound_under_independent_mark_errors(self):
        rng = np.random.default_rng(672)
        n = hits = 0
        for _ in range(60):
            a = np.r_[0, np.cumsum(rng.uniform(0.053, 0.21, 4))]
            b = np.r_[0, np.cumsum(rng.uniform(0.08, 0.33, 3))] + rng.uniform(
                -0.149, 0.149
            )
            p = pair(a, b)
            if p is None:
                continue
            least = bounds.better(p, [p.w], 0.002)
            for _ in range(10):
                q = pair(
                    a + rng.uniform(-0.002, 0.002, len(a)),
                    b + rng.uniform(-0.002, 0.002, len(b)),
                )
                if q is None or abs(q.o.start - q.w.start) >= 0.15:
                    continue
                n += 1
                hits += least >= 20
                self.assertGreaterEqual(
                    sum(q.scores > q.scores[q.actual] + 1e-10), least
                )
        self.assertGreater(n, 200)
        self.assertGreater(hits, 70)

    def test_inserted_coordinate_interval(self):
        rng = np.random.default_rng(1857)
        excluded = passed = 0
        for _ in range(45):
            a = np.r_[0, np.cumsum(rng.uniform(0.08, 0.25, 3))]
            b = np.r_[0.0267, 0.194, 0.413, 0.59]
            delta = np.arange(-106, 94) * 0.00025
            z = np.r_[0, delta[delta != 0]]
            for side in (0, 1):
                x = (a, b)[side]
                t = rng.uniform(x[1] + 0.021, x[2] - 0.021)
                kill = continuous.impossible(
                    a, b, [], z, side, 2, t - 0.0005, t + 0.0005
                )
                for pos in np.linspace(t - 0.0005, t + 0.0005, 7):
                    v = np.insert(x, 2, pos)
                    q = pair(a, v) if side else pair(v, b)
                    if q is not None:
                        passed += q.best
                        excluded += kill
                        self.assertFalse(kill and q.best)
        self.assertGreater(excluded, 100)
        self.assertGreater(passed, 0)

    def test_receiver_bound_against_dense_grid(self):
        a = np.array([0, 0.152, 0.324, 0.471, 0.603])
        b = np.array([0, 0.124, 0.296, 0.467])
        z, win = paths.allowed(a, b, 0.02627)
        some = none = 0
        for low in np.arange(-0.14, 0.135, 0.006):
            upper = low + 0.0015
            ruled = paths.entire(a, b, low, upper)
            ok = ((z >= low) & (z <= upper) & win).any()
            some += ok
            none += ruled
            self.assertFalse(ok and ruled)
        self.assertGreater(some, 0)
        self.assertGreater(none, 0)


class TimingChecks(unittest.TestCase):
    def test_exact_rotation_against_all_ticks(self):
        rng = np.random.default_rng(5356)
        for width in [3, 15, 37]:
            for n in range(20):
                arcs = list(
                    zip(
                        rng.integers(width, size=n),
                        rng.integers(width + 1, size=n),
                        rng.integers(2, size=n),
                    )
                )
                outcomes = Counter(
                    tuple(
                        sum(1 for x, d, b in arcs if b == kind and (t - x) % width < d)
                        for kind in (0, 1)
                    )
                    for t in range(width)
                )
                self.assertEqual(
                    exact.rotation(arcs, width),
                    {k: v / width for k, v in outcomes.items()},
                )

    def test_conditional_and_mixture(self):
        law = exact.mixed(
            [np.array([[0.25, 0.25], [0.5, 0]]), np.array([[0.5, 0, 0.5]])]
        )
        assert_allclose(law.sum(), 1.0)
        assert_allclose(exact.conditional(law, 1), [1 / 3, 2 / 3])
        self.assertRaises(ValueError, exact.conditional, law, 3)
        p, d, a = exact.marginals(law)
        assert_allclose(p, [0.375, 0.375, 0.25, 0])
        assert_allclose(exact.combine([d, a]), np.convolve(d, a))

    def test_uniform_wrap(self):
        w = np.array([0.008, 1.0, 2.0, 14.1, 29.9])[:, None]
        o = np.array([0.012, 1.1, 2.1, 14.4, 29.8])[None, :]
        shifts = (np.arange(10000) + 0.5) / 10000 - 0.5
        brute = (abs((o[:, :, None] + shifts) % 30.0 - w[:, :, None]) < 0.15).mean(
            axis=-1
        )
        assert_allclose(onset.rigid(w, o, 30, [(-0.5, 0.5)]), brute, atol=1e-8)

    def test_batched_ratio_and_limits(self):
        rng = np.random.default_rng(791)
        z = rng.uniform(0.25, 8, (15, 7, 4))
        r, d = ascertainment.rates(z)
        assert_allclose(r, [onset.fit(x) for x in z])
        self.assertTrue(np.all(d == 7))
        z = np.array([[[0, 5, 1, 1]], [[2, 0, 1, 1]], [[2, 1, 0, 1]], [[2, 1, 4, 8]]])
        r, d = ascertainment.rates(z)
        assert_allclose(r, [0, np.inf, np.nan, 4], equal_nan=True)
        assert_allclose(d, [1, 1, 0, 1])

    def test_adversary_on_small_table(self):
        rng = np.random.default_rng(7531)
        for _ in range(12):
            base = np.column_stack(
                [
                    rng.integers(2, 5, 3),
                    rng.integers(1, 5, 3),
                    rng.uniform(0.5, 2, 3),
                    rng.uniform(1, 2, 3),
                ]
            )
            tables = []
            for tag, z in enumerate(base):
                options = []
                for k in range(int(z[0]) + 1):
                    val = z - np.array([k, 0, k * 0.05, 0])
                    options.append((tuple([tag] * k), val[None, :]))
                tables.append(options)
            for ratio in [1.0, 2.2]:
                best = 100
                for rows in it.product(*tables):
                    arr = np.stack([q[1][0] for q in rows])
                    if (
                        arr[:, 0].sum() > 0
                        and sum(fragility.score(r, ratio) for r in arr) <= 1e-10
                    ):
                        best = min(best, sum(len(q[0]) for q in rows))
                ans = fragility.adversary(tables, 0, ratio)
                self.assertEqual(100 if ans is None else ans[0], best)

    def test_screens_and_stretches(self):
        a = example([0.1, 0.2, 0.3])
        x = example([0.1001, 0.145, 0.263], False, 2)
        y = example([0.17, 0.27, 0.37], False, 3)
        z = example([0.19, 0.25, 0.325], False, 4)
        kept, counts = screened([a, x, y, z])
        self.assertEqual(kept, [a, z])
        self.assertEqual(counts, {"shared": 1, "shape": 1})
        late = [
            example([25, 25.15, 25.25], True, 5),
            example([25.1, 25.3, 25.5], False, 6),
        ]
        self.assertFalse(stretches([a, x, y, z]))
        (s,) = stretches([a, x, y, z, *late])
        self.assertEqual(len(s.close()), 2)


class PredictionChecks(unittest.TestCase):
    def test_own_phase_not_future(self):
        train = (np.zeros((25, 2)), np.ones(25))
        x = [0, 0.12, 0.26]
        calls = [0.013, 0.16, 0.30, 0.42, 0.71]
        ok, before = phase.forecast(x, calls, train, 0.05)
        later = phase.forecast(x, calls[:2] + [0.215, 0.35], train, 0.05)[1]
        self.assertTrue(ok)
        assert_allclose(before, later)
        self.assertEqual(before[0], 140.0)
        self.assertFalse(phase.forecast(x, calls[:1], train, 0)[0])
        rng = np.random.default_rng(5435)
        for _ in range(1000):
            anchor, period, target = (
                -rng.uniform(0.01, 0.5),
                rng.uniform(0.02, 0.4),
                rng.uniform(0.01, 0.5),
            )
            for d in [0, 0.5]:
                times = anchor + (np.arange(75) + d) * period
                answer = min((t for t in times if t > 0), key=lambda t: abs(t - target))
                self.assertAlmostEqual(
                    answer, phase.nearest_pos(anchor, period, target, d)
                )

    def test_between_coda_prefix(self):
        def marks(starts, wear):
            return [
                example([v, v + 0.1, v + 0.2], wear, i) for i, v in enumerate(starts)
            ]

        ws = marks([0, 2, 4, 7], True)
        os = marks([0.22, 2.07, 4.08, 4.16], False)
        s = Stretch("t", 0, ws, os, 0.0, 30.0)
        code, vals = cadence.forecast(s, ws[2], 2)
        self.assertEqual(code, "scored")
        self.assertAlmostEqual(vals[0], 6.0)
        s.wear = ws[:-1]
        s.other = os[:-1]
        assert_allclose(vals, cadence.forecast(s, ws[2], 2)[1])
        s.wear += marks([4.01], True)
        self.assertEqual(cadence.forecast(s, ws[2], 2)[0], "intervening")

    def test_listener_no_call_and_group_vote(self):
        y = np.array([1, 0], bool)
        gains = power.losses(y, np.zeros(2, bool), np.array([0.45, 0.55]), 1, -1)
        self.assertTrue((gains == 0).all())
        v = np.ones((4, 8, 2))
        keep = np.ones((4, 8), bool)
        v[0] = 0
        v[1, 0] = -20
        keep[2, :3] = False
        self.assertEqual(power.vote(v, keep).tolist(), [False, False, False, True])


class ReceiverTests(unittest.TestCase):
    def test_sliding_score_symmetry_and_signed_boundaries(self):
        p = position
        m = p.MS
        a = tuple(x * m for x in [0, 156, 312, 468, 624])
        b = a[:3]
        wins = p.winning(a, b)
        self.assertEqual(p.winning(a, a), [])
        for x, expected in [
            (0, False),
            (44, False),
            (45, True),
            (49, True),
            (50, False),
            (78, True),
            (100, True),
            (105, False),
            (150, False),
        ]:
            for sign in (-1, 1):
                self.assertEqual(sum(r.has(sign * m * x) for r in wins), int(expected))
        self.assertEqual(p.winning(b, a), wins)
        self.assertFalse(any(s.has(2 * m) for s in wins))

    def test_endpoints_and_moves(self):
        p = position
        p1 = p.Case(1, "a", 0, [p.Span(-4, -2)], [])
        p2 = p.Case(2, "a", 1, [p.Span(-2, 4, False, True)], [])
        p3 = p.Case(3, "a", 2, [p.Span(-2, -2)], [])
        self.assertEqual(p.peak([p1, p2], p.Span(-4, 4)), 1)
        self.assertEqual(p.peak([p1, p2, p3], p.Span(-4, 4)), 2)
        self.assertEqual(p.peak([p1, p2, p3], p.Span(-2, -2)), 2)
        self.assertEqual(p.peak([p1, p2, p3], p.Span(0, 0)), 1)
        self.assertEqual(p.peak([p1, p2, p3], p.Span(5, 6)), 0)
        self.assertEqual(p.dist([p.Span(1, 2)], 0), float("inf"))
        self.assertEqual(p.offsets(29, 0), p.Span(-40 * p.MS, 0))
        self.assertEqual(p.offsets(29, 29), p.Span(-40 * p.MS, 40 * p.MS))

    def test_motion_infimum(self):
        p = position
        m = p.MS
        reg = p.Span(-4 * m, 4 * m)
        rows = [
            p.Case(1, "a", 0, [p.Span(-4 * m, -m, True, False)], []),
            p.Case(2, "a", 2 * p.v.SEC, [p.Span(2 * m, 3 * m)], []),
        ]
        self.assertEqual(tolerance.minima(rows, reg, 2), (3 * m, p.Q(3, 2)))
        self.assertEqual(tolerance.rigid_count(rows, reg, 3 * m), 1)
        self.assertEqual(tolerance.rigid_count(rows, reg, 3 * m + 1), 2)
        self.assertEqual(sequence.moving(rows, reg, p.Q(3, 2)), 1)
        self.assertEqual(sequence.moving(rows, reg, p.Q(151, 100)), 2)
        self.assertIsNone(tolerance.minima(rows, p.Span(-4 * m, 0), 2))

    def test_motion_enumeration(self):
        p = position
        # Toy windows and rates on an integer grid. Half-steps also exercise
        # genuinely open windows, with one second between observations.
        m = p.MS
        reg = p.Span(-2 * m, 2 * m)
        windows = [
            [p.Span(-2 * m, -m, True, False)],
            [p.Span(m, 2 * m, False, True)],
            [p.Span(-m, m, False, False)],
            [p.Span(-m, -m), p.Span(2 * m, 2 * m)],
        ]
        rows = [p.Case(j, "t", j * p.v.SEC, w, [0]) for j, w in enumerate(windows)]
        lattice = [j * m // 2 for j in range(-4, 5)]
        for rate in range(5):
            best = max(
                sum(any(w.has(z) for w in wins) for z, wins in zip(path, windows))
                for path in it.product(lattice, repeat=len(rows))
                if all(abs(a - b) <= rate * m for a, b in it.pairwise(path))
            )
            self.assertEqual(sequence.moving(rows, reg, p.Q(rate)), best)
        self.assertEqual(
            sequence.union([p.Span(-m, 0, True, False), p.Span(0, m, False, True)]),
            [p.Span(-m, 0, True, False), p.Span(0, m, False, True)],
        )
        self.assertEqual(
            sequence.union([p.Span(-m, 0), p.Span(0, m, False, True)]), [p.Span(-m, m)]
        )
        (null,) = sequence.constant_null(rows, [reg], np.random.default_rng(42))
        self.assertTrue(np.all(null == p.peak(rows, reg)))

    def test_uneven_gaps_against_grid(self):
        p = position
        a = tuple(x * p.MS for x in [0, 69, 238, 330, 466])
        b = tuple(x * p.MS for x in [0, 93, 222, 333])
        wins = p.winning(a, b)
        rev = p.winning(b, a)
        self.assertEqual(
            [p.Span(-r.hi, -r.lo, r.right, r.left) for r in reversed(rev)], wins
        )
        for t in (0, 0.000007, 0.0000123):
            z, hit = paths.allowed(
                np.array(a) / p.MS / 1000, np.array(b) / p.MS / 1000, t
            )
            self.assertEqual(
                [
                    any(r.has(int(round(q * 1e7)) * (p.MS // 10000)) for r in wins)
                    for q in z
                ],
                hit.tolist(),
            )


if __name__ == "__main__":
    unittest.main()
