"""Independent path, convolution and five-way direct-waveform comparisons."""

from pathlib import Path
import sys
import numpy as np
import soundfile as sf
from double import inputs, cut, pairs, NAMES, FS, stats, comparison


def chain(x, y):
    # No path list is used in the forward pass. Backtrack earliest tips.
    delta = y[None, :, :] - x[:, None, :]
    ok = (
        ((delta >= 0.0005) & (delta <= 0.3)).all(axis=2)
        & (y[None, :, 0] >= x[0, 0])
        & (y[None, :, 0] <= x[-1, 0])
    )
    i, j = np.where(ok)
    d = delta[i, j]
    edge = (
        (i[:, None] > i)
        & (j[:, None] > j)
        & (
            abs(d[:, None, :] - d).max(axis=2)
            <= 0.001 + 0.01 * (x[i, 0, None] - x[i, 0])
        )
    )
    lengths = np.ones(len(i), int)
    for k in range(len(i)):
        lengths[k] += lengths[edge[k]].max(initial=0)
    out = []
    k = lengths.argmax()
    while True:
        out.append((int(i[k]), int(j[k])))
        if lengths[k] == 1:
            return out[::-1]
        k = np.flatnonzero(edge[k] & (lengths == lengths[k] - 1))[0]


def similarity(x, y):
    z = np.correlate(x, y, "full")
    return np.max(abs(z[len(x) - 121 : len(x) + 120])) / np.sqrt((x @ x) * (y @ y))


def score(xa, xb, ya, yb):
    j = similarity(np.convolve(xa, yb), np.convolve(xb, ya))
    r = similarity(np.convolve(xa, ya), np.convolve(xb, yb))
    return j - r


def inspect(q, before, diff, table):
    for parity in [0, 1]:
        i = pairs(table, parity)
        v = np.array(
            [
                [score(q[a, 0, k], q[b, 0, k], q[a, 1, k], q[b, 1, k]) for k in (0, 1)]
                for a, b in i
            ]
        )
        expected = np.subtract(*comparison(q[i, 0], q[i, 1]))
        assert np.allclose(v, expected, rtol=0.0, atol=1e-12)
        d = v.mean(axis=1)
        z = np.sort(d)[::-1]
        print(
            "  direct error",
            f"{np.max(abs(v - expected)):.2e}",
            "parity",
            parity,
            stats(d),
        )
        print(
            "  top margin, fraction 1 and 5, mean without 5",
            np.round([z[0], z[0] / z.sum(), sum(z[:5]) / z.sum(), z[5:].mean()], 6),
        )
        print(
            "  omitted block means",
            np.round(
                [np.delete(d, np.s_[k : k + 4]).mean() for k in range(0, len(d), 4)], 6
            ),
        )
        for name, x, y in [("before", before, q), ("raw differences", diff, diff)]:
            alt = np.subtract(*comparison(x[i, 0], y[i, 1]))
            print("  ", name, stats(alt.mean(axis=1)))


def rank(z):
    n = len(z)
    i = np.arange(5)
    centered = (
        z
        - z.mean(axis=1, keepdims=True)
        - z.mean(axis=2, keepdims=True)
        + z.mean(axis=(1, 2), keepdims=True)
    )
    shift = np.array([centered[:, i, (i + d) % 5].mean() for d in range(5)])
    shifts = []
    for d in range(5):
        jj = (i + d) % 5
        v = z[:, i, jj]
        other = np.where(np.eye(5)[jj][None, :, :] > 0, -np.inf, z).max(axis=2)
        shifts.append(int((v > other + 1e-10).sum()))
        if d == 0:
            at = v >= 0.8
            count = [at.sum(), (at & (v - other >= 0.1)).sum()]
            mid = np.median(centered[:, i, i])
    print(
        "N",
        n * 5,
        "rank1 at shifts",
        shifts,
        "high / clear",
        *map(int, count),
        "median, means by shift",
        round(mid, 4),
        shift.round(4),
    )


def identify(q, early):
    views = {
        "same": (early[:, 0], q[:, 1]),
        "across": (early[:, 0], q[:, 1, ::-1]),
        "early control": (q[:, 0, 0:1], q[:, 0, 1:2]),
        "late control": (q[:, 1, 0:1], q[:, 1, 1:2]),
    }
    for name, (u, v) in views.items():
        if early is not q and name.endswith("control"):
            continue
        scores = np.array(
            [
                [
                    [
                        [similarity(x, y) for x, y in zip(u[i], v[j])]
                        for j in range(k, k + 5)
                    ]
                    for i in range(k, k + 5)
                ]
                for k in range(0, len(q) - 4, 5)
            ]
        )
        print("  ", name, end=" ")
        rank(scores.mean(axis=-1))
        if scores.shape[-1] > 1:
            for k in range(2):
                print("    ", k, end=" ")
                rank(scores[..., k])


def main(root):
    cache = []
    waves, tables = inputs(root, cache)
    high = []
    for f in NAMES:
        x, hz = sf.read(root / "S04" / f)
        assert hz == FS
        high.append(np.diff(x, prepend=x[0]))
    for number, (table, (x, y, path, tags)) in enumerate(zip(tables, cache)):
        links = chain(x, y)
        assert path == links
        print("series", number, "same path", len(path))
        prior = {"onset": table["onset"] - 0.013}
        overlap = np.zeros(len(path), bool)
        for k, r in enumerate(tags):
            dt = table["onset"][:, 0, k, None] - r["peak"][None, :]
            overlap |= np.any((dt >= 0.002) & (dt <= 0.014), axis=1)
        print("before windows with another peak", overlap.sum())
        q = cut(waves, table)
        inspect(q, cut(waves, prior), cut(high, table), table)
        for width in [12, 3, 6]:
            print("  time ms", width, "leftovers", len(path) % 5)
            q = cut(waves, table, width)
            identify(q, q)
            print("  before")
            identify(q, cut(waves, prior, width))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
