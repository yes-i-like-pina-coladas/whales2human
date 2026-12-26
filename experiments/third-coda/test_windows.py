"""Deterministic edge cases. No field data or network access."""

import unittest
from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import fixed
from content import flips
from detections import common_max, loose_clock, recover
from fetch import obtain
from forecast import features
from records import MS, S, Timeline, Train, same_shape, ticks
from rhythm import distance
from second_view import anchors, match
from windows import (
    Window,
    arm,
    copy_or_share,
    first_windows,
    fits,
    guard,
    nearest,
    opportunities,
    past_form,
    read_answer,
    role_at,
)

TAG = "061b"
ACT = {(TAG): (0, 200 * S)}


def train(line, who, time, ms=(105, 114, 161, 118)):
    z = [time]
    for v in ms:
        z.append(z[-1] + v * MS)
    return Train(
        TAG, line, (TAG, "one", 1), who, who == 1, len(z), tuple(z), tuple(m * MS for m in ms)
    )


class Eligibility(unittest.TestCase):
    def test_blind_pairing(self):
        a, b = train(1, 2, 40 * S), train(2, 3, 40 * S + 90 * MS, (110, 175, 135))
        for delta, phase in (
            (-200, "blocked"),
            (0, "tied"),
            (60, "before_B"),
            (90, "tied"),
            (100, "during"),
            (1300, "guard"),
            (2000, "later"),
            (10000, "later"),
            (10001, "unlisted"),
        ):
            c = train(3, 1, 40 * S + delta * MS)
            t = Timeline([a, b, c])
            pool = fixed.choose({TAG: t}, ACT, [TAG])
            if phase == "blocked":
                self.assertFalse(pool)
            else:
                self.assertEqual(len(pool), 1)
                self.assertEqual(fixed.label(t, ACT, pool[0]).status, phase)
                self.assertEqual(pool[0].a, a)
                self.assertEqual(pool[0].b, b)

    def setUp(self):
        self.p = train(2, 1, 39 * S)
        self.a = train(3, 2, 40 * S)
        self.b = train(4, 3, 40 * S + 70 * MS, (145, 157, 130, 134))
        self.w = Window(self.a, self.b, 1, "near", self.b.end + S, 10 * S)
        self.r = train(5, 1, self.w.time + S)
        self.initial = [self.p, self.a, self.b]

    def tape(self, *rows):
        return Timeline(self.initial + list(rows))

    def test_exact_time(self):
        self.assertEqual(ticks(".15"), 150 * MS)
        self.assertEqual(ticks("0.0000000000000001"), 1)
        with self.assertRaises(ValueError):
            ticks(".00000000000000001")

    def test_arm_endpoints(self):
        x = self.a

        def name(lag):
            return arm(x, train(8, 3, x.t + lag))

        self.assertIsNone(name(0))
        self.assertEqual(name(150 * MS - 1), "near")
        self.assertEqual(name(150 * MS), "offset")
        self.assertEqual(name(x.duration - 100 * MS), "offset")
        self.assertIsNone(name(x.duration - 100 * MS + 1))
        self.assertEqual(name(x.duration + 150 * MS), "stagger")
        self.assertEqual(name(x.duration + 500 * MS), "stagger")
        self.assertIsNone(name(x.duration + 500 * MS + 1))
        self.assertIsNone(name(149 * MS + x.duration))
        a = train(1, 2, x.t, (340, 360))
        self.assertEqual(arm(a, train(2, 3, a.t + 500 * MS)), "offset")
        self.assertIsNone(arm(a, train(2, 3, a.t + 500 * MS + 1)))

    def test_duplicate_and_share(self):
        x = self.a
        self.assertEqual(copy_or_share(x, train(4, 3, x.t + 2 * S, (115, 124, 151, 108))), "copy")
        self.assertIsNone(copy_or_share(x, train(4, 3, x.t + 2 * S + 1)))
        self.assertEqual(copy_or_share(x, train(4, 3, x.end + 2 * MS, (110, 130))), "shared")
        self.assertIsNone(copy_or_share(x, train(4, 3, x.end + 2 * MS + 1, (110, 130))))

    def test_clock_and_ties(self):
        w = self.w
        self.assertTrue(fits(w, {TAG: (w.a.t - 30 * S, w.stop + 4 * S)}))
        self.assertFalse(fits(w, {TAG: (w.a.t - 30 * S + 1, w.stop + 4 * S)}))
        self.assertFalse(fits(w, {TAG: (0, w.stop + 4 * S - 1)}))
        ws, _ = opportunities({TAG: self.tape()}, ACT, "wearer", roster=[TAG])
        self.assertEqual(ws, [w])
        xs, _ = opportunities({TAG: self.tape(train(9, 4, w.a.t))}, ACT, "wearer", roster=[TAG])
        self.assertEqual(xs, [])

    def test_active(self):
        def why(x):
            return guard(self.tape(x), self.w)

        self.assertEqual(why(train(8, 1, self.a.t - self.a.duration)), "prior_active")
        self.assertEqual(why(replace(self.p, n=7)), "prior_active")
        self.assertEqual(why(train(8, 1, self.b.t)), "through_b")
        self.assertEqual(why(train(8, 1, self.b.t + 1)), "during")
        self.assertEqual(why(train(8, 1, self.w.time)), "guard")
        self.assertIsNone(why(train(8, 1, self.w.time + 1)))

    def test_first_return(self):
        def status(*extras):
            return read_answer(self.tape(*extras), ACT, self.w).status

        self.assertEqual(status(), "unlisted")
        self.assertEqual(status(train(5, 1, self.w.stop)), "five")
        self.assertEqual(status(train(5, 1, self.w.stop + 1)), "unlisted")
        self.assertEqual(status(train(5, 1, self.w.time)), "unlisted")
        self.assertEqual(status(self.r, train(6, 4, self.r.t)), "tied")
        self.assertEqual(status(replace(self.r, n=8), train(8, 1, self.r.end + S)), "partial")
        other = replace(train(7, 4, self.r.t - 1), scene=(TAG, "two", 1))
        self.assertEqual(status(other, self.r), "boundary")
        late = replace(self.r, clicks=self.r.clicks[:-1] + (210 * S,))
        self.assertEqual(status(late), "off")
        label = read_answer(self.tape(self.r, train(8, 4, self.r.t - 10 * MS)), ACT, self.w)
        self.assertEqual(label.status, "five")
        self.assertFalse(label.next_after_b or label.next_at_cutoff)

    def test_previous_and_role(self):
        tl = self.tape()
        self.assertEqual(past_form(tl, self.a, 1), self.p)
        self.assertEqual(role_at(tl, self.a, self.b, "prior"), 1)
        tl = self.tape(train(7, 4, self.p.t))
        self.assertIsNone(role_at(tl, self.a, self.b, "prior"))
        self.assertIsNone(past_form(self.tape(replace(self.p, line=10)), self.a, 1))

    def test_future_changes(self):
        signatures = []
        values = []
        for t in (
            self.tape(),
            self.tape(self.r),
            self.tape(replace(self.r, n=7)),
            self.tape(train(8, 1, self.r.t, (135, 197)), train(9, 4, self.r.t + 10 * S)),
        ):
            pool, _ = opportunities({TAG: t}, ACT, "wearer", roster=[TAG])
            w = first_windows(pool, "stagger")[0]
            signatures.append((w, features(t, w, "stagger", lambda a: (2.0, 0.0))))
            values.append(read_answer(t, ACT, w).status)
        self.assertTrue(all(v == signatures[0] for v in signatures))
        self.assertEqual(values, ["unlisted", "five", "partial", "other"])

    def test_thinning_and_pairing(self):
        w = self.w
        earlier = replace(w, a=train(6, 2, w.stop), time=w.stop + S, kind="stagger")
        later = replace(w, a=train(7, 2, w.stop + 1), time=w.stop + 2 * S, kind="stagger")
        self.assertEqual(first_windows([earlier, later, w], "stagger"), [w, later])
        self.assertEqual(nearest([w, later], [earlier], lambda x, y: True), (2, [(w, earlier)]))

    def test_shape(self):
        a = train(1, 2, 30 * S, (500, 500))
        b = train(3, 4, 50 * S, (560, 440))
        self.assertTrue(same_shape(a, b))
        self.assertFalse(same_shape(a, train(5, 4, 50 * S, (561, 439))))
        self.assertAlmostEqual(distance(a, b), 0.06 / 3)
        self.assertAlmostEqual(distance(a, a), 0)
        self.assertEqual(flips([1] * 4 + [0], [1] * 3 + [0, 0]), (1, 2))

    def test_clock_oracle(self):
        ts = [t + 10 * S for t in self.a.clicks]
        self.assertFalse(loose_clock(self.a, ts, 9 * S, MS))
        self.assertTrue(loose_clock(self.a, ts, 10 * S, MS))
        self.assertFalse(loose_clock(self.a, ts[:-1], 10 * S, 2 * S))
        self.assertEqual(recover(self.a, ts, MS, 10 * S), (True, 5))
        self.assertEqual(common_max([[(1, 0, 3), (2, 1, 4)], [(3, 4, 5)]]), 2)

    def test_centered_pulse(self):
        x = self.a
        y = train(8, 4, x.t + S)
        self.assertEqual(len(anchors(Timeline([x]), Timeline([y]))[0]), 1)
        y = replace(
            y, clicks=(y.t + 3 * MS,) + y.clicks[1:], gaps=(y.gaps[0] - 3 * MS,) + y.gaps[1:]
        )
        self.assertIsNone(match(Timeline([x]), Timeline([y]), x, S, "strict"))
        self.assertEqual(match(Timeline([x]), Timeline([y]), x, S, "centered"), y)
        self.assertIsNone(match(Timeline([x]), Timeline([y, replace(y, line=9)]), x, S, "centered"))

    def test_bad_input_never_overwritten(self):
        with TemporaryDirectory() as temp, patch("fetch.subprocess.run") as run:
            base = Path(temp)
            (base / "bad").write_bytes(b"X")
            item = dict(path="bad", bytes=1, sha256="0" * 64, url="https://example.invalid/")
            for k in ("bad", "../escape", "/absolute"):
                with self.assertRaises(ValueError):
                    obtain({**item, "path": k}, base)
            run.assert_not_called()
            self.assertEqual((base / "bad").read_bytes(), b"X")
