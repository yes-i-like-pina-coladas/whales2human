"""Artificial checks of contested marks, eligibility and simultaneous choices."""

import unittest
from collections import Counter
from decimal import Decimal
from types import SimpleNamespace

import credit
import joint_credit
import opening


def train(line, *times, wearer=False, rec="r", tag="061b", full=True):
    times = list(map(Decimal, times))
    return SimpleNamespace(
        line=line,
        tag=tag,
        scene=(rec, "b"),
        role=str(line),
        wearer=wearer,
        complete=full,
        start=times[0],
        end=times[-1],
        times=times,
        n=len(times),
        form="unmodified",
    )


def components(r, *trains):
    return sorted(credit.components({t.line: t for t in trains}, r))


class Credits(unittest.TestCase):
    def test_radius_and_recording(self):
        a = train(1, 0, 100, 200)
        for option in ({"rec": "s", "wearer": True}, {"wearer": None}, {"wearer": False}):
            b = train(2, 1, 150, 240, **option)
            self.assertEqual(components(1, a, b), [])
            self.assertEqual(components(2, a, b), [((1, 1), (2, 1))])
        b = train(2, 1, "102.0001", 202, wearer=True)
        self.assertEqual(components(1, a, b), [((1, 1), (2, 1))])
        self.assertEqual(components(2, a, b), [((1, 1), (2, 1)), ((1, 3), (2, 3))])
        b.tag = "078a"
        self.assertEqual(components(10, a, b), [])
        b.tag = a.tag
        a.scene = b.scene = ("", "b")
        self.assertEqual(components(1, a, b), [])

    def test_connected_not_pairwise_disjoint(self):
        a, b, c = train(1, 0, 1, 60), train(2, "1.7", 100, 200), train(3, "3.1", 110, 300)
        self.assertEqual(components(2, a), [])
        self.assertEqual(components(2, a, b), [((1, 1), (1, 2), (2, 1))])
        self.assertEqual(components(2, a, b, c), [((1, 1), (1, 2), (2, 1), (3, 1))])

    def test_remove_by_original_index_once(self):
        data = {1: train(1, 10, 20, 30, 40, 50), 2: train(2, 11, 101, 201, 301)}
        changed = credit.award(data, ((1, 1), (1, 3), (2, 1)), (2, 1))
        self.assertEqual(changed[1].times, [20, 40, 50])
        self.assertEqual(changed[1].gaps, [20, 10])
        self.assertEqual((changed[1].start, changed[1].end, changed[1].n), (20, 50, 3))
        self.assertIsNone(changed[1].form)
        self.assertEqual(data[1].times, [10, 20, 30, 40, 50])
        self.assertEqual(changed[2].form, "unmodified")
        self.assertEqual(credit.award(data, ((2, 4),), None)[2].end, 201)

    def test_jointly_unsupported(self):
        data = {1: train(1, 0, 40, 60, 90), 2: train(2, 5, 45, 65, 95, full=False)}
        self.assertIsNotNone(credit.award(data, ((1, 1),), None))
        self.assertIsNone(credit.award(data, ((1, 1), (1, 4)), None))
        self.assertIsNone(credit.award(data, ((2, 1),), None))

    def test_modes(self):
        groups = [
            (False, ((1, 1), (2, 1))),
            (False, ((1, 2), (2, 2))),
            (True, ((1, 3), (1, 4), (2, 4))),
        ]
        for allow in (True, False):
            trials = list(joint_credit.edits(groups, allow))
            tally = Counter(m for modes, lost in trials for m in modes)
            self.assertEqual(tally, Counter(normal=4, extended=12, mixed=36 if allow else 0))
            self.assertEqual(len(set(lost for _, lost in trials)), len(trials))
            self.assertEqual(sum(not lost for _, lost in trials), int(allow))
            for modes, lost in trials:
                if "extended" in modes:
                    self.assertEqual(len(lost), 4)
                if "normal" in modes:
                    self.assertEqual(len(lost), 2)
                    self.assertTrue(all(j <= 2 for _, j in lost))

    def test_early_and_missing_are_not_post(self):
        rows = [
            ("near", 1, 2, 3, 5, True),
            ("near", 4, 5, 6, 5, False),
            ("stagger", 7, 8, None, None, False),
        ]
        counts, gap = credit.measures(rows)
        self.assertEqual(counts, (2, 0, 1, 1, 1, 1, 1, 0, 0, 0))
        self.assertIsNone(gap)
        self.assertEqual(credit.measures(rows + [("stagger", 9, 10, 11, 4, True)])[1], 1)

    def test_revised_second_clock(self):
        data = {
            421: train(421, 40000, 40100, 40400, 40500, 40600),
            422: train(422, 40110, 40300, 40530, 40690),
            423: train(423, 40400, 40550, 40730, 40980, 41120, wearer=True),
        }
        wear = {tag: (0, 100000) for tag in credit.Q.PRIMARY}
        self.assertEqual(credit.chronology(data, wear, 421), ("near", True, 5, True, True))
        edited = credit.award(data, ((421, 3), (423, 1)), (421, 3))
        self.assertEqual(credit.chronology(edited, wear, 421), ("near", True, 4, True, False))
        self.assertEqual(joint_credit.analyze_tag(edited, wear)[-1], ("110", "xxx", "xxx"))

    def test_limit_with_contested_end_and_beginning(self):
        abc = {
            1: train(1, 0, 50, 400, 700),
            2: train(2, 120, 280, 610),
            3: train(3, 240, 350, 510, 750),
        }
        row = dict(zip(opening.COLUMNS, opening.bound(abc, {(1, 4), (3, 1)}, 1)))
        self.assertEqual(row["subsets"], 4)
        self.assertEqual(row["C_start_lo_ms"], 240)
        self.assertEqual(row["C_start_hi_ms"], 350)
        self.assertEqual(row["radius_limit_m"], Decimal("50.75"))
        self.assertAlmostEqual(float(row["past_openings_ms"]), 120 - 15 - 30 / 1.45)
        self.assertAlmostEqual(float(row["until_A_end_ms"]), 50 - 15 - 20 / 1.45)
        self.assertAlmostEqual(float(row["from_second_until_B_end_ms"]), 100 - 15 - 20 / 1.45)

    def test_no_guaranteed_order(self):
        abc = {
            1: train(1, 0, 50, 400, 700),
            2: train(2, 120, 280, 610),
            3: train(3, 240, 350, 510, 750),
        }
        for changes in [{(1, 1)}, {(2, 2)}, {(3, 1), (3, 2)}]:
            with self.assertRaises(ValueError):
                opening.bound(abc, changes, 1)
        abc[3] = train(3, 120, 160, 185)
        with self.assertRaises(ValueError):
            opening.bound(abc, set(), 1)
