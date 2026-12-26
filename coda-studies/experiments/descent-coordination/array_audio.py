"""S130. Arrival-time sensitivity and two-delay checks on the specified waveforms."""

from collections import Counter
import sys
from pathlib import Path
import numpy as np
from scipy.signal import butter, sosfiltfilt
import soundfile as sf
from acoustics import masks, group_key
from mauritius import HZ, marks, SCENES, report

BAND = butter(4, 5000, "highpass", fs=HZ, output="sos")


def measure(x, k):
    # Half-millisecond target. Positive measured delay means H0 arrives first.
    a = x[k - 64 : k + 64, 0]
    b = np.lib.stride_tricks.sliding_window_view(x[k - 320 : k + 320, 1:], 128, axis=0)
    den = np.linalg.norm(a) * np.linalg.norm(b, axis=2)
    if np.min(den) <= 0:
        raise ValueError("silent pulse comparison")
    cc = np.abs(b @ a) / den
    best = cc.argmax(axis=0)
    return best - 256, cc.max(axis=0)


def survey(folder, ms):
    n = len(ms)
    measures = {}
    for width in [128, 512]:
        measures[width] = (np.full((n, 3), -1.0), np.zeros((n, 2)), np.zeros((n, 2)))
    for s in sorted(set(sess for sess, _, _ in SCENES.values())):
        path = folder / "S130/01_data/raw_audio" / f"20230504_{s:06}UTC_V12.wav"
        with sf.SoundFile(path) as f:
            assert f.samplerate == HZ and f.channels == 5
            for m in ms:
                if SCENES[m.scene][0] != s:
                    continue
                i = m.index
                center = round(m.t * HZ)
                h = 4096
                f.seek(center - h)
                raw = f.read(2 * h)
                assert raw.shape == (2 * h, 5)
                y = sosfiltfilt(BAND, raw[:, [0, 1, 4]] * [1, 1, -3], axis=0)
                for w, (peaks, lags, qualities) in measures.items():
                    k = np.abs(y[h - w : h + w + 1]).argmax(axis=0) - w
                    peaks[i] = (center + k) / HZ
                    lags[i], qualities[i] = measure(y, h + k[0])
    for peaks, lags, qualities in measures.values():
        assert (peaks > 0).all()
    return measures


def partition(block, ds):
    if min(sum(m.b == role for m in block) for role in (False, True)) < 3:
        return "short"
    if len(block) > 16:
        return "large"
    basis = masks(len(block))
    z = np.array([ds[m.index] if ds is not None else m.link for m in block])
    between = ((basis @ z) ** 2).sum(axis=1)
    if np.count_nonzero(np.isclose(between, between.max(), rtol=0, atol=1e-8)) != 1:
        return "tie"
    best = basis[np.argmax(between)] > 0
    return "match" if group_key(best) == group_key([m.b for m in block]) else "conflict"


def qc(full, peaks, lags, qualities):
    idx = [m.index for m in full]
    t = np.array([m.t for m in full])
    delta = (peaks[idx] - t[:, None]) * 1e6
    collisions = [len(full) - len(np.unique(p)) for p in peaks[idx].T]
    print(
        "  peak error us med, absolute 95%, repeated peaks",
        np.round(np.median(delta, axis=0), 3),
        np.round(np.percentile(abs(delta), 95, axis=0), 3),
        collisions,
    )
    print("  correlation medians", np.round(np.median(qualities[idx], axis=0), 4))
    linked = [m for m in full if m.link is not None]
    ids = [m.index for m in linked]
    print("  linked", len(linked))
    for sign in [1, -1]:
        errors = abs(lags[ids] - sign * np.array([m.link for m in linked]))
        print(
            "  versus sign",
            sign,
            "median |error| samples",
            np.round(np.median(errors, axis=0), 3),
            "within 2 samples per axis and both",
            *(errors <= 2).sum(axis=0),
            np.all(errors <= 2, axis=1).sum(),
        )


def main(folder):
    ms = marks(folder, True)
    base = {s: report(ms, s) for s in SCENES}
    for width, (peaks, ds, q) in survey(folder, ms).items():
        print("search radius samples", width)
        for scene in SCENES:
            print("scene", scene)
            qc([m for m in ms if m.scene == scene], peaks, ds, q)
            for name, d, linked in [
                ("measured", ds, False),
                ("measured-linked", ds, True),
                ("published-linked", None, True),
            ]:
                verdicts = Counter()
                for _, block in base[scene]:
                    sub = [m for m in block if m.link is not None or not linked]
                    verdicts[partition(sub, d)] += 1
                print("  delay split", name, dict(sorted(verdicts.items())))
            for j in range(3):
                print("  H" + str(j), end=" ")
                report(ms, scene, peaks=peaks[:, j])


if __name__ == "__main__":
    main(Path(sys.argv[1]))
