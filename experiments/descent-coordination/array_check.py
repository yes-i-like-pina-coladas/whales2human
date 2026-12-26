"""S130. Reconcile T_H0_loc and T_H0 using long-window delay estimates."""

from pathlib import Path
import sys
import numpy as np
from scipy.signal import sosfiltfilt, correlate
import soundfile as sf
from mauritius import HZ, marks, SCENES, report
from acoustics import masks
from array_audio import BAND


def delays(y):
    """Square-root-whitened periodic delay and unweighted linear alternative."""
    wave = np.fft.fft(y, axis=0)
    spectrum = wave[:, 1:] * np.conj(wave[:, 0, None])
    whitened = spectrum / np.sqrt(np.maximum(abs(spectrum), 1e-30))
    shift = np.arange(-100, 100)
    weighted = np.fft.ifft(whitened, axis=0).real[shift]
    linear = np.array(
        [
            correlate(channel, y[:, 0], method="fft")[len(y) - 1 + shift]
            for channel in y.T[1:]
        ]
    ).T
    out = []
    for surface in (weighted, linear):
        k = surface.argmax(axis=0).clip(1, len(shift) - 2)
        left, center, right = [surface[k + i, np.arange(2)] for i in [-1, 0, 1]]
        refined = shift[k] + 0.5 * (left - right) / (left + right - 2 * center)
        out.append(refined)
    return np.array(out)


def compute(folder, ms):
    peaks = np.full(len(ms), -1.0)
    ds = np.full((2, 2, len(ms), 2), np.nan)
    for s in sorted({cfg[0] for cfg in SCENES.values()}):
        with sf.SoundFile(
            folder / "S130/01_data/raw_audio" / f"20230504_{s:06}UTC_V12.wav"
        ) as f:
            assert f.samplerate == HZ and f.channels == 5
            for m in ms:
                if SCENES[m.scene][0] != s:
                    continue
                i = round(m.t * HZ)
                h = 6144
                f.seek(i - h)
                y = sosfiltfilt(BAND, f.read(2 * h)[:, [0, 1, 4]] * [1, 1, -3], axis=0)
                for j, t in enumerate((m.t, m.loc)):
                    if t is None:
                        continue
                    k = round(t * HZ) - i + h - 500
                    part = y[k : k + 2048]
                    assert len(part) == 2048
                    ds[j, :, m.index] = delays(part)
                    if j == 0:
                        peaks[m.index] = (i + k - h + np.argmax(abs(part[:, 0]))) / HZ
    assert (peaks > 0).all() and np.isfinite(ds[0]).all()
    return peaks, ds


def sweep(z):
    """Optimal two-group split in R² with at least three points each.

    For fixed group size the objective is proportional to the squared norm
    of the centered sum S of the chosen group. At a maximum, the bottom
    member's projection on S exceeds the highest excluded projection.
    A reversed pair or tie between distinct points would strictly improve
    the norm on exchange. Identical boundary points imply ambiguous labels.
    """
    n = len(z)
    assert n >= 6
    v = z - z.mean(axis=0)
    i, j = np.triu_indices(n, k=1)
    dif = v[i] - v[j]
    dif = dif[np.any(dif != 0, axis=1)]
    if not len(dif):
        return None, 0.0
    cuts = np.unique((np.arctan2(dif[:, 1], dif[:, 0]) + np.pi / 2) % np.pi)
    mid = (cuts + np.r_[cuts[1:], cuts[0] + np.pi]) / 2
    orders = np.argsort(np.column_stack([np.cos(mid), np.sin(mid)]) @ v.T, axis=1)
    k = np.arange(3, n - 2)
    s = v[orders].cumsum(axis=1)[:, k - 1]
    between = n * np.sum(s * s, axis=2) / (k * (n - k))
    best = between.max()
    ii, jj = np.where(np.isclose(between, best, rtol=1e-12, atol=1e-8))
    winner = None
    for i, j in zip(ii, jj):
        seq = orders[i]
        if np.array_equal(z[seq[k[j] - 1]], z[seq[k[j]]]):
            return None, best
        t = np.zeros(n, dtype=bool)
        t[seq[: k[j]]] = True
        t = t != t[0]
        if winner is not None and not np.array_equal(t, winner):
            return None, best
        winner = t
    return winner, best


def brute(z):
    basis = masks(len(z))
    between = np.sum((basis @ z) ** 2, axis=1)
    best = between.max()
    if np.isclose(between, best, rtol=1e-12, atol=1e-8).sum() > 1:
        return None, best
    mask = basis[np.argmax(between)] > 0
    return mask != mask[0], best


def crosscheck(z):
    a, b = sweep(z)
    if len(z) <= 16:
        x, y = brute(z)
        assert np.isclose(b, y, atol=1e-8) and np.array_equal(a, x)
    return a


def partitions(rows, d=None, linked=False):
    skipped = ambiguous = ok = tried = wrong = total = 0
    for _, block in rows:
        sub = [m for m in block if m.loc is not None or not linked]
        truth = np.array([m.b for m in sub])
        if min(truth.sum(), len(truth) - truth.sum()) < 3:
            skipped += 1
            continue
        coords = np.array([m.link if d is None else d[m.index] for m in sub])
        answer = crosscheck(coords)
        if answer is None:
            ambiguous += 1
            continue
        tried += 1
        errors = (truth != answer).sum()
        loss = min(errors, len(truth) - errors)
        wrong += loss
        total += len(truth)
        ok += int(loss == 0)
    print(
        "short, ties, exact, tried, disagreements, marks",
        skipped,
        ambiguous,
        ok,
        tried,
        wrong,
        total,
    )


def main(folder):
    ms = marks(folder, True)
    rng = np.random.default_rng(251212)
    for n in range(6, 17):
        for _ in range(40):
            crosscheck(rng.normal(size=(n, 2)))
            crosscheck(rng.integers(-2, 3, (n, 2)))
    print("sweep verified on 880 synthetic sets")
    peaks, ds = compute(folder, ms)
    for scene in SCENES:
        ss = [m for m in ms if m.scene == scene]
        idx = [m.index for m in ss]
        linked = [m.index for m in ss if m.link is not None]
        truth = np.array([m.link for m in ss if m.link is not None])
        print("scene", scene, "all, linked", len(idx), len(linked))
        delta = (peaks[idx] - np.array([m.t for m in ss])) * 1000
        print(
            "peak offsets ms p05,50,95",
            np.round(np.percentile(delta, [5, 50, 95]), 4),
            "outside 2ms, repeats",
            np.sum(abs(delta) > 2),
            len(idx) - len(np.unique(peaks[idx])),
        )
        base = report(ms, scene)
        print("full H0 peak", end=" ")
        report(ms, scene, peaks=peaks)
        for j, t in enumerate(("T_H0", "T_H0_loc")):
            for a, kind in enumerate(("whitened", "linear")):
                d = ds[j, a]
                errors = abs(truth - d[linked])
                print(
                    t,
                    kind,
                    "median |error| samples",
                    np.round(np.median(errors, axis=0), 7),
                    "max",
                    round(errors.max(), 8),
                    "both within 2",
                    np.all(errors <= 2, axis=1).sum(),
                )
                partitions(base, d, bool(j))
        print("optical delay coordinates", end=" ")
        partitions(base, linked=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
