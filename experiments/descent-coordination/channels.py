"""Independent time-domain and held-out hydrophone check on disputed late marks."""

from pathlib import Path
from decimal import Decimal
import sys
import csv
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.io import wavfile
from scipy.optimize import minimize_scalar
import xlrd
import soundfile as sf
from records import S19A, check
from other_audio import may

EVENTS = [(42, 43, 1, 1), (93, 92, 4, 4), (137, 136, 4, 3), (190, 189, 3, 3)]


def read(folder):
    lines = {}
    groups = {}
    with open(folder / S19A, newline="", encoding="utf-8-sig") as f:
        for i, r in enumerate(csv.DictReader(f), 2):
            if i > 219:
                break
            ordinal = int(r["Whale"])
            groups.setdefault(r["REC"], {}).setdefault(ordinal, []).append(i)
            clock = [Decimal(r["TsTo"])]
            for j in range(1, int(float(r["nClicks"]))):
                if not r.get("ICI" + str(j)):
                    break
                clock.append(clock[-1] + Decimal(r["ICI" + str(j)]))
            lines[i] = clock
    files = {}
    k = 1203
    for g in groups.values():
        for label in sorted(g):
            for i in g[label]:
                k += 1
                if k == 1390:
                    k += 1
                files[i] = folder / "S07" / f"{k}.wav"
    assert k == 1422
    return lines, files


def clock(times, i, origin, fs=120000):
    return [int(round((t - times[origin][0] + Decimal(".5")) * fs)) for t in times[i]]


def alignment(x, z, d):
    def slices(lag):
        a, b = x[max(lag, 0) :], z[max(-lag, 0) :]
        n = min(len(a), len(b))
        return a[:n], b[:n]

    def mismatch(lag):
        a, b = slices(lag)
        return np.mean(abs(a.astype(float) - b))

    lag = min(range(d - 5, d + 6), key=mismatch)
    a, b = slices(lag)
    err = abs(a.astype(float) - b)
    print(
        "  shared frames, shift correction, exact fraction, worst PCM mismatch",
        len(a),
        lag - d,
        round((err == 0).mean(), 6),
        int(err.max()),
    )
    return lag


def fit(x, marks, j, probe, fs, train, history=False):
    """No filter. Cubic interpolation only on predictors. No tail in fit."""
    unit = fs // 1000
    centers = [
        m - 2 * unit + np.argmax(abs(x[m - 2 * unit : m + 2 * unit + 1, train]))
        for m in marks
    ]
    bl = [x[k - 3 * unit : k - 2 * unit].mean(axis=0) for k in centers]
    lead = np.arange(round(-0.35 * unit), round(0.75 * unit))
    target = centers[j]
    late = probe - target + np.arange(-unit // 2, unit // 2)
    assert min(late) > max(lead) + 4
    u = x[target + lead, train] - bl[j][train]
    truth = x[target + late] - bl[j]
    predictions = []
    for i, k in enumerate(centers):
        if i == j or (history and i > j):
            continue
        coords = np.arange(-unit, int(max(late)) + unit + 2)
        f = CubicSpline(coords, x[k + coords] - bl[i])

        def objective(q):
            g = f(lead + q)[:, train]
            a = g @ u / (g @ g)
            return np.sum((u - a * g) ** 2)

        r = 0.35 * unit
        seed = min(np.arange(-r, r + 0.25, 0.5), key=objective)
        opt = minimize_scalar(
            objective,
            bounds=(max(-r, seed - 0.5), min(r, seed + 0.5)),
            method="bounded",
        )
        g = f(lead + opt.x)[:, train]
        predictions.append(f(late + opt.x) * (g @ u / (g @ g)))
    if not predictions:
        return None
    d = truth - np.mean(predictions, axis=0)
    return 1 - np.sum(d * d, axis=0) / np.sum(truth * truth, axis=0)


def report(x, marks, j, probe, fs):
    for train in range(x.shape[1]):
        results = []
        for history in [False, True]:
            out = fit(x, marks, j, probe, fs, train, history)
            results.append(None if out is None else out.round(5).tolist())
        print(
            "  fit channel",
            train,
            "scores by channel, all donors then preceding only",
            results,
        )


def main(root):
    check(root, True)
    times, files = read(root)
    for a, b, i, j in EVENTS:
        fs, x = wavfile.read(files[a])
        hz, z = wavfile.read(files[b])
        assert hz == fs == 120000 and x.dtype == z.dtype == np.int16
        print(a, b, files[a].name, files[b].name)
        lag = alignment(x, z, int(round((times[b][0] - times[a][0]) * fs)))
        probe = clock(times, b, a)[j - 1]
        marks = clock(times, a, a)
        report(x.astype(float), marks, i - 1, probe, fs)
        if a == 137:
            print("  other crop using raw alignment, not a second encounter")
            report(z.astype(float), [m - lag for m in marks], i - 1, probe - lag, fs)
    may(root)
    book = root / "S04/sw140a_Coda_2.xls"
    sheet = xlrd.open_workbook(str(book)).sheet_by_index(0)
    x, fs = sf.read(book.with_suffix(".flac"), always_2d=True)
    assert fs == 60000 and x.shape[1] == 1
    marks = [round(float(t) * fs) for t in sheet.row_values(16)[4:] if t != ""]
    probe = round(float(sheet.cell_value(17, 8)) * fs)
    print("S04 sw140a_Coda_2 lines 17,18 mono native")
    report(x, marks, 3, probe, fs)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
