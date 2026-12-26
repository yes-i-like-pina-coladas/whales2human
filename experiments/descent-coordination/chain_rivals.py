"""Simple reflected pulses versus a second click profile. No identity test."""

from pathlib import Path
import sys
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.signal import correlate
from chain import target, peaks, PRE, POST, MS
from tails import ANCHOR, alignment, leave_one, snippets
from field import Audio

FACTORS = 1 + np.arange(-80, 81) * 0.0005


def match(query, ref):
    """Cubic resampling, center moves ±0.5 ms on the 120 kHz sample grid."""
    coords = np.arange(-PRE - 60, POST + 60)
    make = CubicSpline(np.arange(len(ref)) - ANCHOR, ref)
    waves = make(coords[None, :] / FACTORS[:, None])
    dot = correlate(waves, query[None, :], mode="valid", method="fft")
    power = np.column_stack([np.zeros(len(waves)), np.cumsum(waves**2, axis=1)])
    scale = (power[:, len(query) :] - power[:, : -len(query)]) * np.sum(query**2)
    return dot / np.sqrt(np.maximum(scale, 1e-27))


def summary(x):
    middle = x[80]
    return np.array(
        [
            middle.max(),
            abs(middle).max(),
            abs(x[55:106]).max(),
            abs(x).max(),
            FACTORS[np.unravel_index(abs(x).argmax(), x.shape)[0]],
        ]
    )


def describe(libraries, x, key, k):
    print(key, "signed, absolute, absolute at ±1.25%, at ±4%, best length factor")
    for ch in [0, 1]:
        query = x[k - PRE : k + POST, ch]
        for name, group in libraries.items():
            sims = np.stack([summary(match(query, y[:, ch])) for y in group])
            print(
                ch,
                name,
                "strongest over donors",
                np.round(sims[:, :4].max(axis=0), 5),
                "all broad factors",
                sims[:, 4].round(5),
            )


def interval(x):
    idx = peaks(x, ANCHOR, period=3.10)
    return np.diff(idx) / MS


def main(root):
    data = Audio(root)
    u, k, off, refs, base = target(data)
    z = u[3] - leave_one(u, alignment(u), 3)
    libraries = {
        "earlier 136": refs,
        "134": snippets(data, data.cs[134])[0],
        "138": snippets(data, data.cs[138])[0],
        "137 loud": u,
        "parent 137:4": u[3:4],
    }
    for key, x in [("post-subtraction", z), ("filtered first", u[3])]:
        describe(libraries, x, key, k)
    print(
        "loud first-peak periods (ms) relative to 3.10 ms",
        np.array([interval(v) for v in u]).round(5),
    )
    late = np.diff(peaks(z)) / MS
    for name, q in [("all 137", u), ("parent", u[3:4])]:
        periods = np.array([interval(v) for v in q])
        print(
            name,
            "late over mean, late over median, late over earlier annotated median",
            np.round(
                [
                    late.mean() / periods.mean(),
                    np.median(late) / np.median(periods),
                    late.mean() / np.median(data.cs[137].ipi),
                ],
                5,
            ),
        )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
