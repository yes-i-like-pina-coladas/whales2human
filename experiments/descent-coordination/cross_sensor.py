"""Independent S07 readout and reranking as a function of capture radius."""

from pathlib import Path
import sys
import numpy as np
from scipy.signal import butter, sosfiltfilt
from scipy.io import wavfile
from scipy.interpolate import CubicSpline
from numpy.lib.stride_tricks import sliding_window_view
from channels import clock, read
from field import Audio, keystr
from acoustics import assess, extract, measure, group_key
from local import local


def peak(y, i):
    return i - 240 + np.argmax(abs(y[i - 240 : i + 241]))


def correlate(y, template, lower, upper):
    u = sliding_window_view(y[lower - 48 : upper + 1632], 1680)
    z = u @ template / (np.linalg.norm(u, axis=1) * np.linalg.norm(template))
    return lower + np.argmax(z), z.max()


def direct(y, k):
    x = y[k - 24 : k + 24, 0]
    z = np.array(
        [
            v @ x / max(1e-20, np.linalg.norm(v) * np.linalg.norm(x))
            for v in sliding_window_view(y[k - 30 : k + 30, 1], 48)
        ]
    )
    i = np.argmax(z)
    if i == 0 or i == len(z) - 1:
        return np.nan, z[i]
    q = 0.5 * (z[i - 1] - z[i + 1]) / (z[i - 1] + z[i + 1] - 2 * z[i])
    return (i + q - 6) * 1000 / 120, z[i]


def independent(root):
    times, files = read(root)
    fs, pcm = wavfile.read(files[137])
    assert fs == 120000
    y = sosfiltfilt(
        butter(5, [3000, 24000], fs=fs, btype="bandpass", output="sos"), pcm, axis=0
    )
    marks = clock(times, 137, 137)
    other = clock(times, 136, 137)
    found = other[0] + 35834
    parent = marks[3]
    for ch in [0, 1]:
        centers = [peak(y[:, ch], p) for p in marks]
        refs = [peak(y[:, ch], p) for p in other[:2]]
        k = centers[3]
        print("selected channel", ch, "direct ±2ms amplitudes of earlier references")
        for r in refs:
            loc, val = correlate(y[:, ch], y[r - 48 : r + 1632, ch], k + 240, k + 4200)
            print(
                "  optimum ms and correlation",
                round((loc - other[0]) / 120, 5),
                round(val, 5),
            )
        # Estimate a 13-tap transfer between channels using only the early three loud clicks.
        matrix = sliding_window_view(y[:, ch], 13)
        rows = (np.array(centers[:3])[:, None] + np.arange(-48, 780)).ravel()
        coef = np.linalg.lstsq(matrix[rows - 6], y[rows, 1 - ch], rcond=None)[0]
        residue = y[6:-6, 1 - ch] - matrix @ coef
        for r in refs:
            loc, val = correlate(
                residue, residue[r - 54 : r + 1626], k + 240 - 6, k + 4200 - 6
            )
            print(
                "  spatial optimum ms and correlation",
                round((loc + 6 - other[0]) / 120, 5),
                round(val, 5),
            )
        # Fit on channel ch only. Check the other channel with the same shift and scale.
        target = y[found - 48 : found + 1632]
        print(
            "  fit on one channel only. donor, shift samples, energy explained on fit and unseen"
        )
        for i, r in enumerate(refs + centers[:3]):
            fit = CubicSpline(np.arange(-128, 1712), y[r - 128 : r + 1712])
            grid = np.arange(-480, 481) / 8
            # Interpolate just once for all shifts.
            waves = fit(np.arange(-108 * 8, 1692 * 8) / 8)
            row = waves[8 * np.arange(1680)[None, :] + np.arange(961)[:, None]]
            a = row[:, :, ch]
            dot = a @ target[:, ch]
            q = np.sum(a * a, axis=1)
            best = np.argmax(dot**2 / q)
            guess = row[best] * (dot[best] / q[best])
            ratio = 1 - np.sum((target - guess) ** 2, axis=0) / np.sum(
                target * target, axis=0
            )
            print("  ", i + 1, grid[best], ratio[[ch, 1 - ch]].round(5))
    print("0.4 ms normalized correlation. L→R shift in microseconds, quality")
    for p in [
        *other[:2],
        parent,
        other[2],
        *[found + round(3.158 * 120 * j) for j in range(5)],
    ]:
        k = p - 30 + np.argmax(abs(y[p - 30 : p + 31]).sum(axis=1))
        print("  ", round((k - other[0]) / 120, 5), np.round(direct(y, k), 5))


def radii(data, line, update):
    w, o = data.cs[line], data.cs[line - 1]
    raw, y = data.read(w)
    z = o.t if not update else (*o.t[:2], o.start + 35834 / 120000)
    times = np.sort(w.t + z)
    mask = group_key([t in w.t for t in times])
    loc = [data.index(w, t) for t in times]
    patches = [extract(raw, y, i) for i in loc]
    selected = list(times).index(z[2])
    refs = data.references(w.rec, times[0])
    rows = []
    for r in sorted(set([42] + list(range(12, 241, 12)))):
        v = measure(patches, r)
        res = assess(v, times, refs)
        q = local(v, times, res, mask)
        rows.append(
            (
                r,
                *[int(k) for k in (q["success"], q["both"], res["strict"] == mask)],
                round(v.peak[selected] / 120, 5),
                *v.delay[selected].round(4),
            )
        )
        if r in [42, 240]:
            print(
                "  radius ms",
                r / 120,
                "label, joint, continuation, lag, shape1, shape2",
                *[
                    keystr(k)
                    for k in (
                        mask,
                        res["A"],
                        res["B"],
                        q["lag"],
                        q["first"],
                        q["second"],
                    )
                ],
            )
    print("  radius range ms, local, both, strict, third peak shift ms, delays us")
    old = None
    for r, *vals in rows:
        if vals != old:
            print("  from", r / 120, *vals)
            old = vals


def main(root):
    data = Audio(root)
    independent(root)
    for line, change in [(137, False), (137, True), (143, False)]:
        print("line, candidate", line, change)
        radii(data, line, change)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
