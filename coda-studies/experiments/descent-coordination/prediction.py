"""Conditional pulse prediction at known times. Selected after hearing this example."""

from pathlib import Path
import sys
import numpy as np
from numpy.lib.stride_tricks import sliding_window_view
from scipy.interpolate import CubicSpline
from scipy.fft import rfft, irfft, next_fast_len
from field import Audio
from chain import target, eligible, segments, MS
from chain_plants import add
from self_plants import echo
from tails import ANCHOR, snippets, alignment, leave_one

START, END, CUT, STOP = -48, 576, 600, 1632
RADIUS, EXTRA = 60, 8
RATES = 1 + np.arange(-80, 81) * 0.0005
FFT = next_fast_len(END - START + 2 * RADIUS, real=True)


class Bank:
    """One template, separate fits on each channel. Only the prefix can select a fit."""

    def __init__(self, y):
        self.f = CubicSpline(np.arange(len(y)) - ANCHOR, y)
        locations = np.arange(START - RADIUS, END + RADIUS)
        stretched = self.f(locations[None, :] / RATES[:, None])
        sq = np.pad(np.cumsum(stretched**2, axis=1), ((0, 0), (1, 0), (0, 0)))
        self.norm = np.sqrt(
            np.maximum(1e-30, sq[:, END - START :] - sq[:, : START - END])
        )
        self.spectra = rfft(stretched, FFT, axis=1)

    def estimate(self, y):
        assert y.shape == (END - START, 2)
        q = rfft(y, FFT, axis=0)
        dot = irfft(self.spectra * q.conj()[None], FFT, axis=1)[:, : 2 * RADIUS + 1, :]
        scores = abs(dot) / self.norm
        loc = np.array(
            [
                np.unravel_index(scores[:, :, i].argmax(), scores.shape[:2])
                for i in [0, 1]
            ]
        )
        offsets = loc[:, 1] - RADIUS
        rate = RATES[loc[:, 0]]
        at = np.arange(START - EXTRA, STOP + EXTRA)
        X = np.array(
            [self.f((at + d) / s)[:, i] for i, (d, s) in enumerate(zip(offsets, rate))]
        )
        design = sliding_window_view(X, 2 * EXTRA + 1, axis=-1)
        fit = design[:, : END - START]
        simple = fit[:, :, EXTRA]
        gain = np.sum(simple * y.T, axis=1) / np.maximum(1e-30, (simple**2).sum(axis=1))
        H = fit.transpose(0, 2, 1) @ fit
        ridge = 0.001 * np.diagonal(H, axis1=-2, axis2=-1).mean(axis=-1)
        H += np.eye(2 * EXTRA + 1)[None] * ridge[:, None, None]
        rhs = fit.transpose(0, 2, 1) @ y.T[:, :, None]
        filt = np.linalg.solve(H, rhs)
        pred = design[:, CUT - START :]
        return (
            np.stack([pred[:, :, EXTRA] * gain[:, None], (pred @ filt)[:, :, 0]]),
            offsets,
            rate,
        )

    def evaluate(self, y, k, verbose=False):
        assert k + START >= 0 and k + STOP <= len(y)
        estimates, shift, rate = self.estimate(y[k + START : k + END])
        truth = y[k + CUT : k + STOP].T
        scores = 1 - ((estimates - truth) ** 2).sum(axis=-1) / (truth**2).sum(axis=-1)
        if verbose:
            print(
                "  ref shifts, rates, channel gains scalar, FIR",
                shift,
                rate,
                scores.round(5).tolist(),
            )
        return scores.mean(axis=1)


def field(u, k, late, refs, pred):
    parent = Bank(pred)
    heads = [Bank(r) for r in refs]
    errors = u[3] - pred
    for name, i in [("candidate", k), ("annotated", late)]:
        print(name)
        s = slice(i - 60, i + 60)
        print(
            "  one ms subtracted fraction",
            round(1 - np.sum(errors[s] ** 2) / np.sum(u[3, s] ** 2), 5),
        )
        scores = np.array([h.evaluate(errors, i, True) for h in [parent] + heads])
        print(
            "  mean channel scores, echo then each weak reference",
            scores.round(6).tolist(),
        )
        print(
            "  both beat echo and zero",
            np.all(scores[1:] > np.maximum(0, scores[0]), axis=0),
        )


def controls(data, level):
    rng = np.random.default_rng(250326)
    ids = [136, 134, 138]
    pulse = np.stack([snippets(data, data.cs[i])[0][:2] for i in ids])
    refs = [[Bank(r) for r in row] for row in pulse]
    flags = []
    trains = []
    phase = []
    for c in eligible(data):
        u, _ = segments(data, c)
        up = alignment(u)
        for i, x in enumerate(u):
            pos = ANCHOR + rng.integers(5 * MS, 20 * MS + 1)
            pred = leave_one(u, up, i)
            bank = Bank(pred)
            a = echo(x, 1.022)
            colored = a + 0.5 * np.pad(a[:-4], ((4, 0), (0, 0)))
            noise = [
                x - pred,
                add(x, a, pos, level) - pred,
                add(x, colored, pos, level) - pred,
            ]
            limits = [bank.evaluate(y, pos) for y in noise]
            case = np.zeros((len(ids), 2, 4, 2), dtype=bool)
            for fi in range(len(ids)):
                for di in (0, 1):
                    y = add(x, pulse[fi, di], pos, level) - pred
                    alt = np.stack(
                        [refs[fi][1 - di].evaluate(z, pos) for z in noise + [y]]
                    )
                    base = np.stack(limits + [bank.evaluate(y, pos)])
                    case[fi, di] = alt > np.maximum(0, base)
            flags.append(case)
            phase.append(data.st.stage(c.tag, c.start) == "descent")
            trains.append(c.line)
    z = np.stack(flags)
    down = np.array(phase)
    print(
        "counts favoring a second sound at known lag. columns none, stretch, colored stretch, genuine implant"
    )
    for j, key in enumerate(ids):
        print("template pair", key)
        for m, model in enumerate(["scalar", "FIR"]):
            q = z[:, j, :, :, m]
            for label, mask in [
                ("all", np.ones(len(z), bool)),
                ("down", down),
                ("other", ~down),
            ]:
                print(" ", model, label, mask.sum() * 2, q[mask].sum(axis=(0, 1)))
            by_train = np.stack(
                [q[np.array(trains) == k].any(axis=(0, 1)) for k in sorted(set(trains))]
            )
            print("  trains with a pass", len(by_train), by_train.sum(axis=0))
            rates = q.mean(axis=(0, 1))
            print("  both targets", rates[-1] >= 0.80 and rates[:-1].max() <= 0.05)


def main(root):
    data = Audio(root)
    u, k, off, refs, _ = target(data)
    pred = leave_one(u, alignment(u), 3)
    late = off + round(data.cs[136].rel[2] * 120000)
    field(u, k, late, refs, pred)
    controls(data, abs((u[3] - pred)[k]).sum())


if __name__ == "__main__":
    main(Path(sys.argv[1]))
