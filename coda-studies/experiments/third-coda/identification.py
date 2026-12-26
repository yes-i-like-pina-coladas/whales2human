"""Exact finite checks of the causal identification argument and marginal equality."""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement
from math import log


def margins(cells):
    # Rows 0 (stagger), columns 1 (near). Response order F, O, no call.
    Ff, Fo, Fq, Of, Oo, Oq, Qf, Qo, Qq = cells
    f0, o0 = Ff + Fo + Fq, Of + Oo + Oq
    f1, o1 = Ff + Of + Qf, Fo + Oo + Qo
    return (sum(cells), f0, o0, f1, o1), Ff + Fo + Of + Oo, Of - Fo, Of + Fo


def bounds(n, f0, o0, f1, o1):
    a0 = max(0, f0 + o0 + f1 + o1 - n)
    a1 = min(f0 + o0, f1 + o1)
    if a1 == 0:
        return a0, a1, None, None, 0
    # In integer counts the right limit is attained at one shared call.
    a = max(a0, 1)
    low = max(0, a - o1) - min(f0, a)
    high = min(f1, a) - max(0, a - o0)
    return a0, a1, Fraction(low, a), Fraction(high, a), max(0, f1 + o0 - n, f0 + o1 - n)


def verify_finite(out):
    for n in range(1, 11):
        cases = {}
        count = 0
        for draws in combinations_with_replacement(range(9), n):
            count += 1
            r = Counter(draws)
            key, a, net, switches = margins(tuple(r[k] for k in range(9)))
            lo, hi, best, worst, need = cases.get(key, (n, 0, None, None, n))
            if a:
                d = Fraction(net, a)
                best = min(best, d) if best is not None else d
                worst = max(worst, d) if worst is not None else d
            cases[key] = (min(lo, a), max(hi, a), best, worst, min(need, switches))
        for key, v in cases.items():
            if v != bounds(*key):
                raise AssertionError((key, v, bounds(*key)))
        out.put("proof", "n tables margin_sets mismatches", n, count, len(cases), 0)


def analyze(out):
    # Same row and column margins. Neither matrix claims these are true assignments.
    examples = {
        "ten_switch": (2, 0, 0, 1, 2, 0, 0, 0, 5),
        "ten_selection": (2, 0, 0, 0, 2, 1, 1, 0, 4),
        "label_switch": (54, 0, 3, 18, 18, 2, 8, 2, 275),
        "label_selection": (57, 0, 0, 0, 20, 18, 23, 0, 262),
        "label_decrease": (0, 20, 37, 0, 0, 38, 80, 0, 205),
    }
    for name, v in examples.items():
        key, a, net, switch = margins(v)
        n, f0, o0, f1, o1 = key
        if name.startswith("ten"):
            assert key == (10, 2, 3, 3, 2)
        else:
            assert key == (380, 57, 38, 80, 20)
        p0, p1 = f0 / (f0 + o0), f1 / (f1 + o1)
        # Expected gain in nats per opportunity, equally likely assignment.
        base = (f0 + f1) / (f0 + o0 + f1 + o1)
        gain = sum(
            (f * log(p / base) + o * log((1 - p) / (1 - base))) / (2 * n)
            for f, o, p in [(f0, o0, p0), (f1, o1, p1)]
        )
        out.put(
            "worlds",
            "case FF FO FQ OF OO OQ QF QO QQ n call0 call1 prob5_0 prob5_1 always switches net_change gain",
            name,
            *v,
            n,
            (f0 + o0) / n,
            (f1 + o1) / n,
            p0,
            p1,
            a,
            switch,
            net / a,
            gain,
        )
    for name, args in [("artificial_label_margins", (380, 57, 38, 80, 20))] + [
        (f"call_{q}", (1000, 4 * q, 6 * q, 6 * q, 4 * q))
        for q in (25, 50, 70, 80, 83, 84, 85, 90, 95, 100)
    ]:
        n, f0, o0, f1, o1 = args
        a, b, lo, hi, m = bounds(*args)
        out.put(
            "bounds",
            "condition q0 q1 min_always max_always min_change max_change min_switch_all",
            name,
            (f0 + o0) / n,
            (f1 + o1) / n,
            a / n,
            b / n,
            float(lo),
            float(hi),
            m / n,
        )
    verify_finite(out)
