"""Independent mono template search on all local S07 and S04 close marks."""

from itertools import combinations
from pathlib import Path
import sys
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.signal import butter, sosfiltfilt, correlate
import soundfile as sf
from field import Audio
from other_audio import may, candidates


def view(data, c):
    if c.rec.startswith("sw061"):
        x, _ = data.read(c)
        fs = 120000
        origin = c.start - 0.5
    else:
        f = data.root / "S04" / (c.rec + ".flac")
        fs = 60000
        start = max(round((c.start - 0.1) * fs), 0)
        origin = start / fs
        x, hz = sf.read(f, always_2d=True, start=start, stop=round((c.end + 0.1) * fs))
        assert hz == fs
    return (
        sosfiltfilt(
            butter(5, [3000, 24000], fs=fs, btype="bandpass", output="sos"), x, axis=0
        ),
        fs,
        origin,
    )


def snippets(data, c):
    y, fs, start = view(data, c)
    ms = fs // 1000
    nominal = [round((t - start) * fs) for t in c.t]
    assert min(nominal) > 5 * ms and max(nominal) + 54 * ms < len(y)
    center = np.array(
        [
            i - 2 * ms + abs(y[i - 2 * ms : i + 2 * ms + 1]).argmax(axis=0)
            for i in nominal
        ]
    )
    points = center[:, :, None] + np.arange(-3 * ms, 51 * ms)
    return y[points, np.arange(y.shape[1])[None, :, None]], center / fs + start, ms


def subtract(u, i, ms):
    target = u[i]
    samples = np.arange(len(target))
    fit = samples[round(2.65 * ms) : round(3.75 * ms)]
    grid = np.arange(-round(0.35 * ms * 4), round(0.35 * ms * 4) + 1) / 4
    estimates = []
    for j, x in enumerate(u):
        if i == j:
            continue
        f = CubicSpline(samples, x)
        v = f(fit + grid[:, None])
        d = v @ target[fit]
        p = np.sum(v * v, axis=1)
        k = np.argmax(d / np.sqrt(p))
        estimates.append(d[k] / p[k] * f((samples + grid[k]).clip(0, len(x) - 1)))
    return target - np.mean(estimates, axis=0)


def locate(x, template, ms):
    left = round(0.4 * ms)
    right = round(13.6 * ms)
    ref = template[3 * ms - left : 3 * ms + right]
    window = x[5 * ms - left : 38 * ms + right]
    dots = correlate(window, ref, mode="valid", method="fft")
    power = np.r_[0.0, np.cumsum(window * window)]
    den = np.sqrt(np.maximum(power[len(ref) :] - power[: -len(ref)], 1e-25))
    z = dots / (den * np.linalg.norm(ref))
    k = np.argmax(z)
    return 2 + k / ms, z[k]


def scan(loud, times, weak, ms, i, j):
    # dims: template × channel × original/subtracted × (time ms relative to weak mark, score)
    out = np.empty((len(weak), loud.shape[1], 2, 2))
    for ch in range(loud.shape[1]):
        cut = loud[:, ch]
        for k, x in enumerate([cut[i], subtract(cut, i, ms)]):
            for r, template in enumerate(weak):
                z, score = locate(x, template[ch], ms)
                out[r, ch, k] = [z + (times[i, ch] - j) * 1000, score]
    return out


def check_pair(samples, ids, level):
    hits = []
    for group in combinations(ids, 2):
        test = samples[list(group)]
        times = test[:, :, :, 0]
        if test[:, :, :, 1].min() >= level and np.ptp(times) <= 0.35 + 1e-7:
            hits.append(round(float(np.median(times)), 5))
    return sorted(hits)


def evaluate(data, seq, w, o, i, j):
    loud, centers, ms = snippets(data, w)
    weak, weakcenters, other_ms = snippets(data, o)
    assert ms == other_ms and loud.shape[1] == weak.shape[1]
    near = [(c.line, k, t) for c in seq for k, t in enumerate(c.t)]
    if not o.complete:
        print("  available timestamps", o.line, len(o.t), "of", o.n)
    indices = [k for k in range(len(o.t)) if k != j]
    limits = []
    for k in indices:
        dt = np.array(
            [t - o.t[k] for line, num, t in near if (line, num) != (o.line, k)]
        )
        limits.append((np.all(abs(dt) > 0.025), np.all((dt < -0.020) | (dt > 0.0145))))
    trials = [scan(loud, centers, weak[indices], ms, q, o.t[j]) for q in range(w.n)]
    score = trials[i]
    print(
        w.rec,
        w.line,
        o.line,
        i + 1,
        j + 1,
        "donors",
        len(indices),
        "25ms / directional",
        np.sum(limits, axis=0),
    )
    print("  donor number, clean, min corr, min and max offset ms (incl subtraction)")
    for r, z in enumerate(score):
        print(
            "  ",
            indices[r] + 1,
            int(limits[r][0]),
            int(limits[r][1]),
            round(z[:, :, 1].min(), 4),
            *np.round([z[:, :, 0].min(), z[:, :, 0].max()], 4),
        )
    labels = []
    for key in ["25", "direction", "all"]:
        passed = [
            a
            for a, (ok, after) in enumerate(limits)
            if key == "all" or (ok if key == "25" else after)
        ]
        for threshold in (0.70, 0.55):
            hits = check_pair(score, passed, threshold)
            n = sum(
                bool(check_pair(q, passed, threshold))
                for h, q in enumerate(trials)
                if h != i
            )
            if hits or n:
                print(
                    "  threshold",
                    key,
                    threshold,
                    "hits N / offset range ms",
                    len(hits),
                    [hits[0], hits[-1]] if hits else [],
                    "other windows passing",
                    n,
                    "of",
                    w.n - 1,
                )
            labels.append(any(abs(h) > 2 for h in hits))
            for h in hits[:1]:
                others = [
                    (line, r + 1)
                    for line, r, x in near
                    if (line, r) != (o.line, j) and abs((x - o.t[j]) * 1000 - h) < 2
                ]
                if others:
                    print("    near another catalog mark", others)
    return labels


def main(root):
    data = Audio(root)
    for name, groups in [("S07", {"061b": list(data.cs.values())}), ("S04", may(root))]:
        print(name)
        labels = []
        controls = set()
        windows = []
        for fid, seq in sorted(groups.items()):
            for w, o, i, j in candidates(seq):
                labels.append(evaluate(data, seq, w, o, i, j))
                controls.update((fid, w.line, h) for h in range(w.n) if i != h)
                windows.append((fid, w.line, i))
        print(
            "scans, unique windows, unique decoys, overlap",
            len(windows),
            len(set(windows)),
            len(controls),
            len(set(windows) & controls),
        )
        print(
            "different ≥2 ms by probe class (.70,.55) 25, directional, all",
            np.sum(labels, axis=0),
        )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
