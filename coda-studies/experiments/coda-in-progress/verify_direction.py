"""Independent check of two stereo examples using temporal cross-correlation."""

import csv
from decimal import Decimal
from pathlib import Path
from statistics import median
import sys

import numpy as np
import soundfile as sf

LAGS = np.arange(-153, 154)
D = np.pi * (LAGS[:, None] / 32 - np.arange(-119, 120)[None, :]) / 240
# The 240 -> 7680 zero-padding convention treats the former Nyquist
# coefficient as a pair. This interpolant therefore includes harmonic 120.
KERNEL = np.sinc(241 * D / np.pi) / np.sinc(D / np.pi) * 241 / 240


def lag(a, b):
    # No FFT. Evaluate at all lags by the Dirichlet interpolation formula.
    h = np.hanning(120)
    u, v = h * a, h * b
    z = np.correlate(v, u, "full")
    den = np.linalg.norm(u) * np.linalg.norm(v)
    y = (KERNEL @ z) / den
    j = np.argmax(y)
    return int(LAGS[j]) if 0 < j < len(y) - 1 and y[j] >= 0.7 else None


def load(file):
    with open(file, encoding="utf-8-sig", newline="") as src:
        return list(csv.DictReader(src, delimiter="\t" if file.suffix == ".tsv" else ","))


def locate(x, k, early):
    a = x[k - 1440 : k + 1200].astype(float)
    ref = a - np.mean(a, axis=0)
    z = np.sum(abs(ref), axis=1)
    peak = max(range(1200, 1681), key=z.__getitem__)
    gate = z[peak] / 2
    if early:
        peak = next(
            (i for i in range(1200, 1681) if z[i] > z[i - 1] and z[i] >= max(z[i + 1], gate)), peak
        )
    w = ref[peak - 60 : peak + 60]
    d = lag(w[:, 0], w[:, 1])
    invalid = (early and max(z[240:1200]) >= gate) or abs(a[peak - 60 : peak + 60]).max() >= 32767
    if invalid or np.any(abs(w).max(axis=0) < 10 * np.median(abs(ref), axis=0)):
        d = None
    return d, k - 1440 + peak


def same(x, y, d):
    a, b = max(0, d), max(0, -d)
    n = min(len(x) - a, len(y) - b)
    return n > 0 and np.array_equal(x[a : a + n], y[b : b + n])


def check(root, out):
    labels = load(root / "S19A/dswp-2014-2016-retagged-maor-2025.csv")
    points = {}
    for i, r in enumerate(labels, 2):
        if not r["Tag"].endswith("061b"):
            continue
        v = [Decimal(r["TsTo"]) * 120000]
        for j in range(1, min(41, int(Decimal(r["nClicks"])))):
            d = Decimal(r["ICI" + str(j)] or "0")
            if d <= 0:
                break
            v.append(v[-1] + 120000 * d)
        points[i] = v
    files = {
        i: next(p for p in (root / "S07").rglob("*") if p.stem == str(i))
        for i in (1304, 1329, 1217, 1241)
    }
    anchors = {(int(r["line"]), int(r["click"])): r for r in load(out / "source_marks.tsv")}
    table = {int(r["C"]): r for r in load(out / "bearing.tsv")}
    for c, b, j in ((116, 117, 0), (23, 22, 1)):
        times = {c: points[c], b: points[b]}
        index = {116: 1304, 117: 1329, 22: 1241, 23: 1217}
        data = {z: sf.read(files[index[z]], dtype="int16")[0] for z in times}
        offset = round(times[b][0] - times[c][0])
        candidates = [d for d in range(offset - 12, offset + 13) if same(data[c], data[b], d)]
        assert len(candidates) == 1
        for method in ("strong", "early"):
            directions = {c: [], b: []}
            centers = {}
            for row, seq in times.items():
                for ordinal, t in enumerate(seq, 1):
                    assert (
                        sum(abs(v - t) <= 1200 for values in points.values() for v in values) == 1
                    )
                    h, center = locate(data[row], 60000 + round(t - seq[0]), method == "early")
                    raw = anchors[row, ordinal][method + "_lag"]
                    if h is None:
                        assert not raw
                    else:
                        assert abs(float(raw) - h / 3.84) < 5.1e-9
                    directions[row].append(h)
                    centers[row, ordinal] = center
            prior = centers[c, 1]
            later = centers[c, 2]
            cue = centers[b, j + 1] + candidates[0]
            assert abs(float(table[c][method + "_elapsed"]) - (cue - prior) / 120) < 5.1e-9
            assert abs(float(table[c][method + "_wait"]) - (later - cue) / 120) < 5.1e-9
            m = median(h for h in directions[c][2:] if h is not None)
            n = median(h for h in directions[b][j + 1 :] if h is not None)
            assert abs((m - n) / 3.84 - float(table[c][method + "_bearing_diff"])) < 5.1e-9
            print(
                c,
                b,
                method,
                "lag difference",
                round((m - n) / 3.84, 4),
                "us, wait",
                round((later - cue) / 120, 4),
                "ms",
            )


if __name__ == "__main__":
    check(*map(Path, sys.argv[1:]))
