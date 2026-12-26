"""How much can ten scorable labels tell us? Exact tests and plant checks."""

import numpy as np
from scipy.stats import beta, binom, norm

from records import GROUPS


def cp(k, n):
    return (
        0.0 if k == 0 else float(beta.ppf(0.025, k, n - k + 1)),
        1.0 if k == n else float(beta.ppf(0.975, k + 1, n - k)),
    )


def oracle(m, d):
    """m responses per arm. Randomized optimal .05 test for a symmetric alternative."""
    n = 2 * m
    k = int(binom.ppf(0.025, n, 0.5))
    w = (0.025 - binom.cdf(k - 1, n, 0.5)) / binom.pmf(k, n, 0.5)
    assert 0 <= w <= 1
    return float(
        sum(binom.cdf(k - 1, n, p) + w * binom.pmf(k, n, p) for p in (0.5 - d / 2, 0.5 + d / 2))
    )


def wilson_all(n):
    z = norm.ppf(0.975)
    return float(n / (n + z * z))


def analyze(out, p):
    rng = np.random.default_rng(241125)
    for d in (0.1, 0.2):
        m = next(j for j in range(1, 2001) if oracle(j, d) >= 0.80)
        for size in (5, m - 1, m):
            out.put(
                "information",
                "difference responses_each optimal_power ideal_all_one_class_Wilson_lower",
                d,
                size,
                oracle(size, d),
                wilson_all(size),
            )
    n = 5000
    for (role, k), ws in p.retained.items():
        labels = [w for w in ws if p.answers[w].c]
        i = np.array([GROUPS.index(w.group) for w in labels])
        near = np.array([w.kind == "near" for w in labels])
        possible = len(set(i[near]) & set(i[~near]))
        # The maximum possible number of paired groups is invariant to any relabeling.
        if possible >= 6:
            raise ValueError("Support changed. Implement the supported branch before testing.")
        for d in [0, -0.10, 0.10, -0.20, 0.20]:
            center = 0.4 + 0.2 * rng.integers(2, size=(n, len(GROUPS)))
            f = rng.random((n, len(labels))) < (center[:, i] + d * (near - 0.5))
            known = rng.random(f.shape) >= 0.20
            f ^= rng.random(f.shape) < 0.05
            a, b = (known[:, m].sum(axis=1) for m in (near, ~near))
            x, y = ((f[:, m] & known[:, m]).sum(axis=1) for m in (near, ~near))
            good = (a > 0) & (b > 0)
            raw = int((good & (5 * abs(x * b - y * a) >= a * b)).sum())
            paired = np.zeros(n, dtype=int)
            for j in np.unique(i):
                paired += known[:, (i == j) & near].any(axis=1) & known[:, (i == j) & ~near].any(
                    axis=1
                )
            assert paired.max() <= possible
            out.put(
                "small_plants",
                "role control d draws possible_groups mean_near_losses mean_comp_losses no_contrast raw_ge20 lower upper unsupported full_pass lower_pass upper_pass",
                role,
                k,
                d,
                n,
                possible,
                float(near.sum() - a.mean()),
                float((~near).sum() - b.mean()),
                int((~good).sum()),
                raw,
                *cp(raw, n),
                int((paired < 6).sum()),
                0,
                *cp(0, n),
            )
