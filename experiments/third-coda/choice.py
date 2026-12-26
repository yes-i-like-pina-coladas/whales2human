"""Sharp multiple-form bounds and a conditional randomization thought experiment.

See choice-plan.md. The randomized design is synthetic only. No causal test of
the recordings. A correctly validated response can distinguish its condition
at most half the time under 'no change of code among would-be callers'.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import comb

from scipy.stats import binom


def limits(n, a, b):
    """Integer counts. Final two entries are verified quiet and unknown."""
    if len(a) < 4 or len(a) != len(b) or min(*a, *b) < 0 or n != sum(a) or n != sum(b):
        raise ValueError("two aligned margins with at least two codes required")
    h = n - a[-2]
    j = n - b[-2]
    same = list(zip(a[:-2], b[:-2]))
    lower = max(0, sum(max(x, y) for x, y in same) - n)
    upper = min(h, j, h + j - max(x + y for x, y in same))
    return lower, upper


def illustrations(out, panel, code):
    """Compatibility exercise only. Give controls and near a common denominator."""
    for (role, comp), windows in panel.retained.items():
        counts = [
            Counter(code(panel.answers[w].c) for w in windows if w.kind == arm)
            for arm in (comp, "near")
        ]
        terms = sorted((set(counts[0]) | set(counts[1])) - {None})
        n0, n1 = (sum(x.values()) for x in counts)
        n = n0 * n1
        for reading in ("missing", "quiet"):
            a, b = [
                [f[k] * scale for k in terms]
                + [f[None] * scale * int(t == reading) for t in ("quiet", "missing")]
                for f, scale in zip(counts, (n1, n0))
            ]
            lo, hi = limits(n, a, b)
            # All partitions into two sets, even one empty set. These are
            # post hoc ceilings, not candidate tests on the same recordings.
            best = max(
                sum(row[i] for i, row in enumerate(rows))
                for rows in product((a, b), repeat=len(terms))
            )
            assert max(0, best - n) == lo
            out.put(
                "type_limits",
                "role control unresolved codes verified0 verified1 best_accuracy min_switch max_switch",
                role,
                comp,
                reading,
                len(terms),
                sum(a[:-2]) / n,
                sum(b[:-2]) / n,
                best / (2 * n),
                lo / n,
                hi / n,
            )


def proof(out):
    """Enumerate all observed tables, independent of the endpoint formulas."""
    for k in (2, 3):
        cats = range(k + 2)
        quiet, missing = k, k + 1
        actual = {x: (x,) if x != missing else range(k + 1) for x in cats}
        cells = list(product(cats, repeat=2))
        costs = {}
        for i, j in cells:
            vals = [int(x != y and quiet not in (x, y)) for x, y in product(actual[i], actual[j])]
            costs[i, j] = min(vals), max(vals)
        for n in range(1, 6):
            check = {}
            total = 0
            for sample in combinations_with_replacement(cells, n):
                total += 1
                a = [0] * len(cats)
                b = a.copy()
                low = high = 0
                for i, j in sample:
                    a[i] += 1
                    b[j] += 1
                    least, most = costs[i, j]
                    low += least
                    high += most
                key = tuple(a), tuple(b)
                left, right = check.get(key, (n, 0))
                check[key] = min(left, low), max(right, high)
            wrong = sum(limits(n, a, b) != bounds for (a, b), bounds in check.items())
            assert total == comb(len(cells) + n - 1, n)
            assert len(check) == comb(len(cats) + n - 1, n) ** 2 and not wrong
            out.put("type_proof", "codes n tables margins errors", k, n, total, len(check), wrong)


def critical(n, alpha=0.05):
    """Smallest acceptable number of successes. n+1 means impossible."""
    if n < 0 or not 0 < alpha < 1:
        raise ValueError("invalid trial size or tail probability")
    return int(binom.isf(alpha, n, 0.5)) + 1


def forced(n, wins, b=0, alpha=0.025):
    """Lower confidence bound on genuine switchers in this randomized pool."""
    if not 0 <= wins <= n or not 0 <= b <= n:
        raise ValueError("invalid successes or error bound")
    # k always-success trials and n-k fair guesses stochastically dominate.
    lo, hi = 0, n
    while lo < hi:
        k = (lo + hi) // 2
        if wins - b >= k + critical(n - k, alpha):
            lo = k + 1
        else:
            hi = k
    return lo


def calibration(out):
    """Enumerate every assignment of every multiset of trial success pairs."""
    for n in range(1, 8):
        arms = list(product((0, 1), repeat=n))
        limit = critical(n)
        patterns = list(combinations_with_replacement(list(product((0, 1), repeat=2)), n))
        for b in (0, 1):
            rejects = miss = bad_tail = 0
            lbs = [forced(n, w, b) for w in range(n + 1)]
            for trial in patterns:
                # The fewest latent switches compatible with each pattern.
                k = trial.count((1, 1))
                scores = [sum(pair[z] for pair, z in zip(trial, zs)) for zs in arms]
                observed = [min(n, s + b) for s in scores]
                if not k:
                    rejects = max(rejects, sum(s - b >= limit for s in observed))
                miss = max(miss, sum(lbs[s] > k for s in observed))
                for t in range(n + 1):
                    bound = (2**k) * sum(comb(n - k, j) for j in range(max(t - k, 0), n - k + 1))
                    bad_tail += sum(s - b >= t for s in observed) > bound
            assert not bad_tail
            assert Fraction(rejects, 2**n) <= Fraction(1, 20)
            assert Fraction(miss, 2**n) <= Fraction(1, 40)
            out.put(
                "assignment_check",
                "n b multisets coins tail_errors worst_rejection worst_undercoverage",
                n,
                b,
                len(patterns),
                len(arms),
                bad_tail,
                rejects / len(arms),
                miss / len(arms),
            )


def power(out):
    sizes = [2**j for j in range(5, 16)]
    cut = {n: critical(n) for n in sizes}
    for d, q, loss, allowed in product(
        (0.0, 0.10, 0.20), (0.5, 0.8, 5 / 6, 0.9, 0.95, 1.0), (0.0, 0.05, 0.10), (0.0, 0.01)
    ):
        p = q * (1 - loss) * (1 + d) / 2
        found = []
        for n in sizes:
            errors = n // 100 if allowed else 0
            target = cut[n] + errors
            one = float(binom.sf(target - 1, n, p))
            false = float(binom.sf(cut[n] - 1, n, 0.5))
            assert false <= 0.05 < binom.sf(cut[n] - 2, n, 0.5)
            if p <= 0.5:
                assert one <= 0.05
            out.put(
                "assignment_power",
                "difference call loss error_ceiling p_win n b target max_null one_power joint_power",
                d,
                q,
                loss,
                allowed,
                p,
                n,
                errors,
                target,
                false,
                one,
                one**2,
            )
            if one**2 >= 0.8:
                found.append(n)
            else:
                found.clear()
        out.put(
            "assignment_sizes",
            "difference call loss error_ceiling p_win first_n both_pools largest_joint_power",
            d,
            q,
            loss,
            allowed,
            p,
            found[0] if found else None,
            2 * found[0] if found else None,
            one**2,
        )


def analyze(out):
    proof(out)
    calibration(out)
    power(out)
