"""Common change of type versus two controls. See joint-plan.md."""

from collections import Counter
from itertools import combinations_with_replacement, product
from math import comb, lcm

from scipy.stats import binom

from windows import ARMS, first_windows


def forced(n, a, b, c):
    """Three aligned lists of verified code counts out of n in each arm."""
    if len(a) < 2 or any(len(m) != len(a) or sum(m) > n or min(m) < 0 for m in (a, b, c)):
        raise ValueError("invalid margins")
    free = 2 * n - sum(b) - sum(c)
    uncovered = sum(max(0, i - j - k) for i, j, k in zip(a, b, c))
    return max(0, uncovered - free)


def best(a, b, c):
    """Check all subsets S. In S predicts near. Outside predicts either control."""
    return max(
        sum(x if s else y + z for x, y, z, s in zip(a, b, c, signs))
        for signs in product((False, True), repeat=len(a))
    )


def illustrations(out, panel, code):
    for role, pool in panel.pools.items():
        ws = first_windows(pool)
        assert ARMS == ("near", "stagger", "offset")
        counts = [Counter(code(panel.answers[w].c) for w in ws if w.kind == arm) for arm in ARMS]
        terms = sorted(set().union(*counts) - {None})
        sizes = [sum(x.values()) for x in counts]
        known = [s - x[None] for s, x in zip(sizes, counts)]
        n = lcm(*sizes)
        m = [[f[k] * (n // s) for k in terms] for f, s in zip(counts, sizes)]
        val = best(*m)
        need = forced(n, *m)
        assert need == max(0, val - 2 * n)
        out.put(
            "joint_limits",
            "role codes near stagger offset near_known stagger_known offset_known best_accuracy min_shared",
            role,
            len(terms),
            *sizes,
            *known,
            val / (3 * n),
            need / n,
        )


def proof(out):
    for k, last in ((2, 4), (3, 3)):
        for n in range(1, last + 1):
            # Keep full observed margins including unknown and quiet. Encode
            # each as a sum of powers of n+1 (each digit is at most n).
            radix = n + 1
            base = [radix**j for j in range(k + 2)]
            cells = [
                (base[i], base[j], base[h], int(max(i, j, h) < k and i not in (j, h)))
                for i, j, h in product(range(k + 2), repeat=3)
            ]
            checked = {}
            rows = 0
            for sample in combinations_with_replacement(cells, n):
                rows += 1
                a = b = c = cost = 0
                # A missing entry can always be set quiet for the minimum.
                for i, j, h, change in sample:
                    a += i
                    b += j
                    c += h
                    cost += change
                key = a, b, c
                if checked.get(key, n + 1) > cost:
                    checked[key] = cost
            assert rows == comb(len(cells) + n - 1, n)
            assert len(checked) == comb(k + 1 + n, n) ** 3
            bad = 0
            for key, observed in checked.items():
                m = [[(x // b) % radix for b in base[:k]] for x in key]
                bad += not (observed == forced(n, *m) == max(0, best(*m) - 2 * n))
            out.put("joint_proof", "codes n tables margins errors", k, n, rows, len(checked), bad)
            assert not bad


def examples(out):
    for name, cells in [
        ("different", {"FFF": 2, "FOF": 2, "FFO": 2, "OOO": 4}),
        ("same", {"FFF": 4, "FOO": 2, "OOO": 4}),
    ]:
        order = ["".join(w) for w in product("FO", repeat=3)]
        counts = [cells.get(w, 0) for w in order]
        cols = [sum(n for w, n in cells.items() if w[j] == "F") for j in range(3)]
        assert cols == [6, 4, 4] and sum(counts) == 10
        changed = [sum(n for w, n in cells.items() if w[0] != w[j]) for j in (1, 2)]
        both = sum(n for w, n in cells.items() if w[0] not in w[1:])
        assert changed == [2, 2] and both == (0 if name == "different" else 2)
        out.put(
            "joint_worlds",
            "case " + " ".join(order) + " F_near F_stagger F_offset vs_stagger vs_offset both",
            name,
            *counts,
            *cols,
            *changed,
            both,
        )


def check(out):
    patterns = [pair for pair in product((0, 1), repeat=3) if sum(pair) <= 2]
    for n in range(1, 10):
        count = worst = errors = 0
        reference = [sum(comb(n, k) * 2**k for k in range(t, n + 1)) for t in range(n + 2)]
        target = next(t for t, v in enumerate(reference) if 20 * v <= 3**n)
        assert target == int(binom.isf(0.05, n, 2 / 3)) + 1
        for tests in combinations_with_replacement(patterns, n):
            count += 1
            ways = [1]
            for arms in tests:
                # Exact enumeration of assignment totals by convolution.
                new = [0] * (len(ways) + 1)
                for j, m in enumerate(ways):
                    for z in arms:
                        new[j + z] += m
                ways = new
            errors += int(any(sum(ways[j:]) > upper for j, upper in enumerate(reference)))
            worst = max(worst, sum(ways[target:]))
        assert not errors and worst == reference[target]
        out.put(
            "joint_assignment",
            "n multisets sequences target worst_null tail_errors",
            n,
            count,
            3**n,
            target,
            worst / (3**n),
            errors,
        )


def sizes(out):
    ns = [2**k for k in range(5, 16)]
    targets = [int(binom.isf(0.05, n, 2 / 3)) + 1 for n in ns]
    for u, v in ((0.6, 0.4), (0.8, 0.2), (0.9, 0.1), (0.3, 0.05)):
        for q, loss in product((0.9, 1.0), (0.0, 0.05)):
            probs = [[x, 1 - x] for x in (u, v, v)]
            p = q * (1 - loss) * best(*probs) / 3
            first = None
            for n, t in zip(ns, targets):
                assert binom.sf(t - 1, n, 2 / 3) <= 0.05 < binom.sf(t - 2, n, 2 / 3)
                power = float(binom.sf(t - 1, n, p))
                if power < 0.80:
                    first = None
                elif first is None:
                    first = n
            out.put(
                "joint_sizes",
                "near control call loss designated_accuracy best_accuracy forced first_n power_at_max",
                u,
                v,
                q,
                loss,
                q * (1 - loss) * (u + 2 - 2 * v) / 3,
                p,
                max(0.0, 3 * p - 2),
                first,
                power,
            )


def analyze(out):
    proof(out)
    examples(out)
    check(out)
    sizes(out)
