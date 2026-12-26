"""Planning exercise only, using no whale observations."""

import numpy as np
from scipy.stats import t, binomtest

GROUPS = [8, 16, 32, 64, 128, 256]
DRAWS = 5000
PAIRS = 10
MARGIN = t.ppf(0.95, np.maximum(1, np.arange(max(GROUPS) + 1) - 1))


def losses(y, call, b0, sign, pseudo):
    """No-call probabilities are identical. A verified no-call gives zero gain."""
    b = np.where(y, b0, 1 - b0)
    inc = np.where(y, 0.10, -0.10)
    p = b + inc * sign
    placebo = b + inc * pseudo
    return np.stack([np.where(call, np.log(p / q), 0.0) for q in (b, placebo)], axis=-1)


def vote(gain, eligible):
    """One-sided positive lower endpoint and all leave-one-group-out means >0."""
    n = eligible.sum(axis=1)
    z = np.where(eligible[:, :, None], gain, 0.0)
    total = z.sum(axis=1)
    alpha = total / np.maximum(n[:, None], 1)
    variance = np.maximum((z * z).sum(axis=1) - total * alpha, 0) / np.maximum(
        1, n[:, None] - 1
    )
    lower = alpha - MARGIN[n, None] * np.sqrt(variance / np.maximum(1, n[:, None]))
    passed = (lower > 0) & (total > z.max(axis=1) + 1e-12)
    return (n >= 6) & np.all(passed, axis=1)


def simulate(rng, n, delta, reply=0.50, loss=0.2, preceding=0.0):
    """Pair members have the same baseline. The unmeasured mean and slope vary by group."""
    groups = max(GROUPS)
    shape = (n, groups, PAIRS, 2)

    def sign(s):
        return 2 * rng.integers(2, size=s, dtype=np.int8) - 1

    keep = np.all(rng.random(shape) >= loss, axis=-1)
    count = keep.sum(axis=2)
    eligible = count > 0
    base = 0.5 + 0.15 * sign((*shape[:3], 1))
    intercept = 0.08 * sign((n, groups, 1, 1))
    effect = 0.08 * sign((n, groups, 1, 1))
    label = np.array([1, -1])

    def make_size(magnitude):
        prob = base + intercept + label * (magnitude + effect) / 2
        y = rng.random(shape) < prob
        call = rng.random(shape) < reply
        # A previous matched pair's order is independent of the current pair.
        earlier = label * sign((*shape[:3], 1))
        z = losses(y, call, base, label, earlier)
        return (z.mean(axis=3) * keep[..., None]).sum(axis=2) / np.maximum(
            count[..., None], 1
        )

    target = make_size(delta)
    pre = make_size(preceding)
    for G in GROUPS:
        score = vote(target[:, :G], eligible[:, :G])
        placebo = vote(pre[:, :G], eligible[:, :G])
        yield np.array(
            [
                np.sum(score & ~placebo),
                np.sum(score),
                np.sum(placebo),
                np.sum(eligible[:, :G].sum(axis=1) < 6),
                count[:, :G].sum(),
            ]
        )


def run(draws=DRAWS):
    rng = np.random.default_rng(250328)
    print("SYNTHETIC GROUPS ONLY. chance of any reply and loss are per episode")
    print(
        "positive joint and negative pre, positive joint, positive pre, ineligible, mean retained pairs, probability and MC interval"
    )
    for condition, d, reply, loss, pre in [
        ("centered null", 0.0, 0.50, 0.2, 0.0),
        ("minimum", 0.2, 0.50, 0.2, 0.0),
        ("weak", 0.1, 0.50, 0.2, 0.0),
        ("reverse", -0.2, 0.50, 0.2, 0.0),
        ("low coverage", 0.2, 0.25, 0.4, 0.0),
        ("low coverage null", 0.0, 0.25, 0.4, 0.0),
        ("shared cause only at cue", 0.2, 0.50, 0.2, 0.0),
        ("shared cause also before", 0.2, 0.50, 0.2, 0.2),
    ]:
        results = np.zeros((len(GROUPS), 5), dtype=int)
        for i in range(0, draws, 40):
            results += np.array(
                list(simulate(rng, min(40, draws - i), d, reply, loss, pre))
            )
        print(
            condition, "delta", d, "q", reply, "loss", loss, "pre", pre, "draws", draws
        )
        for G, (passed, raw, placebo, missing, samples) in zip(GROUPS, results):
            limits = binomtest(passed, draws).proportion_ci()
            print(
                G,
                passed,
                raw,
                placebo,
                missing,
                round(samples / draws, 1),
                *np.round([passed / draws, limits.low, limits.high], 5),
            )


if __name__ == "__main__":
    run()
