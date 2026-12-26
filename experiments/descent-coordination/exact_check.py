"""Independent check of rotational probabilities by direct midpoints and Fourier products.

Coordinates are re-created from the ordinary record loader. Clock cuts are made
before the shift, including wrap points. A polynomial keeps the two counts:
overall near starts and near starts during descent.
"""

from collections import defaultdict
from pathlib import Path
import sys
import numpy as np
from records import Stages, calls, check, roster, SEVEN
from audit import group, rebuild, T
import exact

US = 1000000
RANGE = 150000


def cell(pairs, width):
    # Break at a circular wrap or either crossing of a target boundary.
    cuts = {0, width}
    for t, s, down in pairs:
        cuts.update([(-t) % width, (s - RANGE - t) % width, (s + RANGE - t) % width])
    z = sorted(cuts)
    weights = defaultdict(int)
    for a, b in zip(z, z[1:]):
        hits = [
            down
            for t, s, down in pairs
            if abs((2 * t + a + b) % (2 * width) - 2 * s) < 2 * RANGE
        ]
        weights[len(hits), sum(hits)] += b - a
    return weights


def multinomial(blocks, width):
    # Convolution via roots of unity, with enough points to eliminate aliasing.
    m = 1 + sum(max(i for i, j in p) for p in blocks)
    n = 1 + sum(max(j for i, j in p) for p in blocks)
    z = np.ones((m, n), complex)
    for block in blocks:
        factor = np.zeros((m, n))
        for (total, down), v in block.items():
            factor[total, down] = v / width
        z *= np.fft.fft2(factor)
    out = np.fft.ifft2(z)
    assert np.max(abs(out.imag)) < 1e-10
    return out.real


def grid(st, seq, width):
    result = []
    for offset in range(0, width, 100000):
        bins = defaultdict(list)
        for g in seq:
            anchors = [
                (round(w.start * US), int(st.stage(g.tag, w.start) == "descent"))
                for w in g.wear
            ]
            for o in g.other:
                t = round(o.start * US)
                assert abs(o.start * US - t) < 0.0001
                base = (t - offset) // width * width + offset
                bins[base].extend(
                    (t - base, v - base, d)
                    for v, d in anchors
                    if -RANGE < v - base < width + RANGE
                )
        result.append(
            multinomial([cell(pairs, width) for pairs in bins.values() if pairs], width)
        )
    mixed = np.zeros(np.max([a.shape for a in result], axis=0))
    for a in result:
        mixed[: len(a), : a.shape[1]] += a / len(result)
    return mixed


def evaluate(root):
    check(root)
    st = Stages()
    raw = rebuild(root)
    tags = defaultdict(list)
    for g in group(raw):
        tags[g[0].tag].append(g)
    seq = roster(calls(root))
    for width in [US // 2, US, 2 * US]:
        err = 0
        all_probs = np.array([1.0])
        fixed = np.array([1.0])
        for tag in tags:
            selected = [g for g in seq if g.tag == tag]
            z = grid(st, selected, width)
            all_probs = np.polynomial.polynomial.polymul(all_probs, z.sum(axis=1))
            if tag in SEVEN:
                actual = sum(
                    abs(w.start - o.start) < 0.15
                    for g in selected
                    for w in g.wear
                    for o in g.other
                )
                fixed = np.polynomial.polynomial.polymul(
                    fixed, z[actual] / z[actual].sum()
                )
            # Compare the full table only after our own reconstruction.
            u = width * (T // US)
            y = exact.mixed(
                [exact.distribution(tags[tag], a, u) for a in range(0, u, T // 10)]
            )
            common = np.zeros(
                (max(z.shape[0], sum(y.shape)), max(z.shape[1], y.shape[0]))
            )
            common[: z.shape[0], : z.shape[1]] = z
            for i, j in zip(*np.nonzero(y)):
                common[i + j, i] -= y[i, j]
            err = max(err, np.max(abs(common)))
        assert err < 1e-10 and abs(fixed.sum() - 1) < 1e-10
        print(
            "width",
            width / US,
            "all mean, upper, given mean, upper",
            *[
                round(v, 10)
                for v in [
                    np.arange(len(all_probs)) @ all_probs,
                    all_probs[116:].sum(),
                    np.arange(len(fixed)) @ fixed,
                    fixed[32:].sum(),
                ]
            ],
            "full tables agree at 1e-10",
        )


if __name__ == "__main__":
    evaluate(Path(sys.argv[1]))
