"""Recheck the C23/B22 projection from source, without importing either estimator.

Use the independent waveform reader from verify_direction, direct harmonic sums,
physical insertion/subtraction on PCM arrays and two-column least squares.
"""

import itertools
from decimal import Decimal
from math import floor, ceil, sqrt
from pathlib import Path
import sys
import numpy as np
from scipy.signal import butter, sosfiltfilt, detrend
import soundfile as sf

from verify_direction import load, locate, same

IDS = [f"{c}{j}" for c, n in (("C", 5), ("B", 4)) for j in range(1, n + 1)]


def equals(row, col, target):
    assert abs(float(row[col]) - target) < 5.2e-9, (col, row[col], target)


def direction(X, band):
    # Evaluate complex exponentials at original 240-frame Fourier frequencies.
    # Zero padding the real inverse to 7680 doubles the old Nyquist contribution.
    lower, r = {"wide": (0, 120), "low": (6, 20), "high": (34, 48)}[band]
    k = np.arange(lower, r + 1)
    w = 2j * np.pi * k / 240
    p, q = (np.exp(-np.outer(w, np.arange(120))) @ (np.hanning(120)[:, None] * X)).T
    weights = np.where((k == 0) | (k == 120), 1, 2)
    norm = sqrt((weights @ abs(p) ** 2) * (weights @ abs(q) ** 2))
    t = np.arange(-153, 154)
    corr = (np.exp(np.outer(t / 32, w)) @ (np.where(k == 0, 1, 2) * q * p.conj())).real / norm
    assert corr.max() >= 0.7 and 0 < corr.argmax() < 306
    return t[corr.argmax()] / 3.84, corr.max()


def audio(root, out):
    src = load(root / "S19A/dswp-2014-2016-retagged-maor-2025.csv")
    points = {}
    for voice, row in (("C", src[21]), ("B", src[20])):
        start = Decimal(row["TsTo"]) * 120000
        marks = [start]
        for j in range(1, 5):
            marks.append(marks[-1] + Decimal(row["ICI" + str(j)]) * 120000)
        points.update({voice + str(j): t for j, t in enumerate(marks, 1)})
    a, b = [
        sf.read(next(p for p in (root / "S07").rglob("*") if p.stem == i), dtype="int16")[0]
        for i in ("1217", "1241")
    ]
    delta = round(points["B1"] - points["C1"])
    (shift,) = [d for d in range(delta - 20, delta + 21) if same(a, b, d)]
    samples = {"marked": {k: v - points["C1"] + 60000 for k, v in points.items()}}
    table = load(out / "collision_delays.tsv")
    for mode in ("strong", "early"):
        samples[mode] = {}
        for label, t in points.items():
            ref = 60000 + round(t - points[label[0] + "1"]) + (shift if label[0] == "B" else 0)
            delay, j = locate(a, ref, mode == "early")
            assert delay is not None
            samples[mode][label] = j
            centered = a[j - 60 : j + 60] - a[ref - 1440 : ref + 1200].mean(axis=0)
            for row in table:
                if row["method"] == mode and row["click"] == label:
                    us, corr = direction(centered, row["band"])
                    equals(row, "channel_us", us)
                    equals(row, "correlation", corr)
    assert len(table) == 60
    projected = []
    for row in load(out / "collision_times.tsv"):
        t = samples[row["clock"]]
        gap = t["C5"] - t["C4"]
        c = t["C5"] + gap
        b = t["B4"] + (t["B4"] - t["B3"])
        projected.extend([c, b])
        if row["clock"] == "strong":
            middle = round((c + b) / 2)
        for label, x in (
            ("C_beat", c - t["C1"]),
            ("B_beat", b - t["C1"]),
            ("apart", b - c),
            ("B5_after_C5", t["B5"] - t["C5"]),
            ("C_gap", gap),
            ("B5_after_second_C_beat", t["B5"] - c - gap),
        ):
            equals(row, label, float(x) / 120)
    return a / 32768, samples["strong"], (floor(min(projected)), ceil(max(projected))), middle


def array(x, m=180):
    # Rows are successive candidate waveforms in channel-interleaved order.
    return np.lib.stride_tricks.sliding_window_view(x.reshape(-1), 2 * m)[::2]


def fit(y, w, pairs):
    # Unnormalized templates, direct template translation. For each displacement
    # solve the normal equations in a batch. Nonoverlapping cuts separate exactly.
    c = (array(y) @ w.T).T
    q = np.sum(w**2, axis=1)
    for row in pairs:
        i, j = (IDS.index(row[a]) for a in ("C", "B"))
        p, m = c[i], c[j]
        a, b = q[i], q[j]
        original = w[i].reshape(180, 2)
        target = w[j].reshape(180, 2)
        candidate = array(np.pad(original, ((179, 179), (0, 0))))
        r = candidate @ target.reshape(-1)
        equals(row, "rho", max(abs(r)) / sqrt(a * b))
        max_c, max_b = np.max(abs(p)) / a, np.max(abs(m)) / b
        equals(row, "C_single", max_c)
        equals(row, "B_single", max_b)
        for d, rho in enumerate(r, -179):
            inv = np.linalg.inv([[a, rho], [rho, b]])
            lo = max(0, -d)
            hi = min(len(p), len(p) - d)
            k = inv @ np.stack([p[lo:hi], m[lo + d : hi + d]])
            x, z = np.max(abs(k), axis=1)
            max_c, max_b = max(x, max_c), max(z, max_b)
        equals(row, "C_fit", max_c)
        equals(row, "B_fit", max_b)
    return len(pairs)


def plants(y, w, mid, case, naive):
    # Rebuild coefficients from altered recordings, not a correlation update.
    sizes = np.linalg.norm(w, axis=1)
    norm = w / sizes[:, None]
    count = 0
    fields = ["B_loud", "B_placed", "C_loud", "C_placed", "both"]
    for row in case:
        source = row["sources"]
        d = int(row["offset"])
        gain = float(row["scale"])
        polarity = int(row["polarity"])
        if source == "CB" and (d, polarity) not in [
            (0, 1),
            (12, -1),
            (-120, 1),
            (480, -1),
            (-1200, 1),
        ]:
            continue
        total = np.zeros(5)
        old = np.zeros(5)
        at = {"C": mid, "B": mid + d}
        for c, b in itertools.product(range(5), range(5, 9)):
            pool = {"C": [i for i in range(5) if i != c], "B": [i for i in range(5, 9) if i != b]}
            insert = y.copy()
            for letter, ref, scale in [("B", b, polarity), ("C", c, 1)]:
                if letter in source:
                    insert[at[letter] : at[letter] + 180] += gain * scale * w[ref].reshape(180, 2)
            X = array(insert)
            columns = X @ norm.T
            once = []
            for letter in ("B", "C"):
                sub = pool[letter]
                scores = abs(columns[:, sub]) / sizes[sub]
                i, j = np.unravel_index(scores.T.argmax(), scores.T.shape)
                passed = scores[j, i] > 0.1
                once.extend([passed, passed and abs(j - at[letter]) <= 60])
            old += once + [once[1] and once[3]]
            refs = pool["C"] + pool["B"]
            targets = {}
            mats = []
            residual = insert.copy()
            for stage in range(2):
                dots = columns[:, refs] if stage == 0 else array(residual) @ norm[refs].T
                i, j = np.unravel_index(abs(dots.T).argmax(), dots.T.shape)
                idx = refs[i]
                letter = IDS[idx][0]
                v = np.zeros_like(y)
                v[j : j + 180] = w[idx].reshape(180, 2)
                mats.append(v.ravel())
                residual -= v * (dots[j, i] / sizes[idx])
                targets[letter] = (j, stage)
                refs = pool["C" if letter == "B" else "B"]
            values = np.linalg.lstsq(np.stack(mats, axis=1), insert.ravel(), rcond=None)[0]
            chosen = []
            for letter in ("B", "C"):
                j, k = targets[letter]
                ok = abs(values[k]) > 0.1
                chosen.extend([ok, ok and abs(j - at[letter]) <= 60])
            total += chosen + [chosen[1] and chosen[3]]
            count += 1
        (other,) = [
            r
            for r in naive
            if all(r[x] == row[x] for x in ("sources", "offset", "scale", "polarity"))
        ]
        for values, r in ((total, row), (old, other)):
            assert all(int(r[k]) == v for k, v in zip(fields, values)), (values, r)
    return count


def run(root, out):
    x, grid, (u, v), center = audio(root, out)
    limits = load(out / "collision_limits.tsv")
    alt = load(out / "collision_sensitivity.tsv")
    trials = load(out / "collision_recover.tsv")
    single = load(out / "collision_recovery.tsv")
    tested = 0
    checked = 0
    for name in ("raw", "band", "constant", "linear", "1-45", "5-35", "3-10", "17-24"):
        y = x
        if name not in ("raw", "constant", "linear"):
            a, b = (2, 45) if name == "band" else map(int, name.split("-"))
            f = butter(4, [a / 60, b / 60], btype="bandpass", output="sos")
            y = np.column_stack([sosfiltfilt(f, z) for z in x.T])
        waves = np.array([y[grid[k] - 72 : grid[k] + 108] for k in IDS])
        if name in ("constant", "linear"):
            waves = detrend(waves, axis=1, type=name)
        w = waves.reshape(9, -1)
        for radius in (10, 25, 50) if name in ("raw", "band") else (25,):
            start, end = u - radius * 120, v + radius * 120
            cut = y[start - 72 : end + 108]
            if name in ("raw", "band"):
                rows = [r for r in limits if r["signal"] == name and int(r["radius"]) == radius]
            else:
                rows = [r for r in alt if r["method"] == name]
            assert len(rows) == 20
            tested += fit(cut, w, rows)
            if radius != 25:
                continue
            if name in ("raw", "band"):
                checked += plants(
                    cut,
                    w,
                    center - start,
                    [r for r in trials if r["method"] == name and r["first"] == "largest"],
                    [r for r in single if r["signal"] == name],
                )
            if name in ("raw", "constant", "linear"):
                continue
            for n, left in ((180, 72), (1320, 120)):
                norms = np.linalg.norm(array(y[start - left : end + n - left], n), axis=1)
                m = min(np.linalg.norm(y[grid[k] - left : grid[k] + n - left]) for k in IDS)
                for row in load(out / "collision_free.tsv"):
                    if row["method"] == name and int(row["frames"]) == n:
                        equals(row, "largest", max(norms))
                        equals(row, "smallest", m)
                        scale = (1 + int(row["background"])) * sqrt(2) * max(norms) / m
                        equals(row, "needed_0.1", sqrt(max(0, 1 - (10 * scale) ** 2)))
    print(
        "C23 and B22. Checked 60 delay estimates,",
        tested,
        "two-source searches and",
        checked,
        "digital trials.",
    )


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
