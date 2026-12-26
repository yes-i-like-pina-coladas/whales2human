"""Independent check of published and swept arrivals on the raw NOAA recordings.

Use decimal source times, manually decimated FIR convolution and FFT cross-correlation.
Check all unshifted marks, then classify the crossings from the verified measurements.
"""

from collections import defaultdict
from decimal import Decimal as D
from functools import lru_cache
from pathlib import Path
import sys
import numpy as np
from scipy.signal import butter, sosfiltfilt, firwin, fftconvolve
import soundfile as sf
from verify_pacific import rows, extract, load, limit

DECIMATOR = firwin(101, 1 / 5, window=("kaiser", 5.0))
TRIALS = np.arange(-3100, 3101)
SETS = {
    "2017-07-19": ([34833, 34931, 35031, 38687, 38783, 38883], (3, 2, 4), (5, 0, 1)),
    "2017-09-18": ([34833, 34931, 35031, 39119, 39215, 39315], (0, 3, 1), (2, 4, 5)),
}


def check(r, column, number, slack=5.1e-8):
    assert abs(float(r[column]) - number) < slack, (
        r.get("line"),
        r.get("mark"),
        column,
        r[column],
        number,
    )


def filter_block(signal, mode):
    band = [0.02, 0.088] if mode == "other" else [0.01, 0.06]
    coef = butter(4, band, "bandpass", output="sos")
    source = sosfiltfilt(coef, signal, axis=0)
    return [np.convolve(z, DECIMATOR, "same")[::5] for z in source.T]


def nearest(x, current, other, span):
    a = x[current - 80 : current + 80]
    b = other[current - span - 80 : current + span + 80]
    cross = fftconvolve(b, a[::-1], mode="valid")
    energy = np.convolve(b**2, np.ones(160), "valid")
    return cross / np.sqrt(energy * (a @ a))


@lru_cache(maxsize=24)
def to_grid(n, d, span):
    z = np.array([round(int(j) * n / d) for j in TRIALS])
    return np.clip(z[:, None] + span + 6 + np.arange(-5, 6), 0, 2 * span + 12), abs(z) <= span


def measure(cut, row, sweep, aux, positions, origin, true, additional):
    a, b, d = filter_block(cut, row["band"])
    wide = 250 if sweep else 100
    v = np.convolve(np.pad(a * a, (15, 14), "symmetric"), np.ones(30), "valid")
    lo = 8000 - wide
    point = lo + int(np.argmax(v[lo : 8001 + wide]))
    power = v[point] / np.median(v)
    check(row, "level", power, 3.0e-4)
    other = 3400 if additional else 120
    curves = [nearest(a, point, x, span) for x, span in ((b, 3400), (d, other))]
    if sweep:
        built = []
        indexes = []
        for curve, span, dist in zip(curves, (3400, other), positions[1:]):
            grid, keep = to_grid(dist, positions[0], span)
            choices = np.maximum(0, np.pad(curve, 6)[grid])
            built.append(np.where(keep, choices.max(axis=1), 0))
            indexes.append(grid[:, 0] + choices.argmax(axis=1) - 6)
        profile = np.minimum(*built)
        idx = profile.argmax()
        location = TRIALS[idx]
        competitor = profile[abs(TRIALS - location) > 50].max()
        check(aux, "peak", location / 100)
        check(aux, "score", profile[idx])
        check(aux, "score_rival", competitor)
        i, j = (int(v[idx]) for v in indexes)
        estimated = location / 100
        mismatch = profile[idx] - competitor < 0.05
    else:
        i, j = [z.argmax() for z in curves]
        l1 = (i - 3400) / 100 * positions[0] / positions[1]
        l2 = (j - other) / 100 * positions[0] / positions[2]
        estimated = (l1 + l2) / 2 if additional else l1
        mismatch = (
            abs(l1 - l2) > 0.15 + 1e-10
            if additional
            else abs((j - other) / 100 - true * positions[2] / positions[0]) > 0.1 + 1e-10
        )
    lags = ((i - 3400) / 100, (j - other) / 100)
    for k, target in (
        ("lagA", lags[0]),
        ("lagB", lags[1]),
        ("scoreA", curves[0][i]),
        ("scoreB", curves[1][j]),
        ("delay_error", estimated - true),
    ):
        check(row, k, target)
    clip = np.any(abs(cut[(point - 80) * 5 : (point + 80) * 5, 0]) >= 32767 / 32768)
    reason = (
        "clipped"
        if clip
        else "level"
        if power < 4
        else "similarity"
        if min(curves[0][i], curves[1][j]) < 0.5
        else "disagreement"
        if mismatch
        else "direction"
        if abs(estimated - true) > 0.25 + 1e-10
        else "hit"
    )
    assert row["status"] == reason, (row, reason)
    return reason == "hit", np.array([0, *lags]) + origin + (point - 8000) / 100, estimated


def scan(root, out):
    base = Path(__file__).resolve().parents[1]
    pool = rows(base)
    selected = {
        line: name for name, i, j, _, m, loud in extract(pool) if m or loud for line in (i, j)
    }
    minutes = load(base / "hawaii-codas-minutes.csv")
    work = defaultdict(list)

    def key(r):
        return int(r["line"]), int(r["mark"]), r["set"], r["band"]

    other = {key(r): r for r in load(out / "rival_sweeps.tsv")}
    for label in ("pacific", "rival"):
        for r in load(out / (label + "_pulses.tsv")):
            i, j, which, mode = key(r)
            day = selected[i]
            times, delay, _, _ = pool[day][i]
            t = times[j - 1]
            (file,) = [
                rec
                for rec in minutes
                if rec["encounter"] == day
                and D(rec["start"]) <= t / 1000 < D(rec["start"]) + D(rec["seconds"])
            ]
            pos, standard, unused = SETS[day]
            extra = which == "spare"
            ids = unused if extra else standard
            dist = pos[standard[1]] - pos[standard[0]]
            pos0 = pos[ids[0]]
            shift = (
                0
                if label == "rival"
                else D(pos0 * 2 - pos[standard[0]] - pos[standard[2]]) * delay / (2 * dist)
            )
            zero = D(file["start"]) * 1000
            center = round((t - zero + shift) * 500)
            origin = float(zero) + center / 500
            mapping = (dist, pos[ids[1]] - pos0, pos[ids[2]] - pos0)
            work[file["file"]].append(
                (
                    center,
                    ids,
                    r,
                    label,
                    extra,
                    origin,
                    mapping,
                    float(delay),
                    pos0 - pos[standard[0]],
                    t,
                )
            )
    saved = {}
    for name, lst in sorted(work.items()):
        with sf.SoundFile(root / "HICEAS" / (name + ".flac")) as src:
            start = end = -1
            for point, ids, r, label, extra, origin, mapping, delay, to_ref, t in sorted(
                lst, key=lambda x: x[0]
            ):
                if point + 40000 > end:
                    start = point - 40000
                    src.seek(start)
                    audio = src.read(1100000)
                    end = start + len(audio)
                cut = audio[point - 40000 - start : point + 40000 - start][:, ids]
                ok, v, d = measure(
                    cut, r, label == "rival", other[key(r)], mapping, origin, delay, extra
                )
                stamp = v[0] - d * to_ref / mapping[0]
                check(r, "peak_minus_mark", stamp - float(t))
                saved[label, *key(r)] = (ok, v, stamp)
    return saved


def check_bridges(saved, out):
    for name in ("pacific", "rival"):
        votes = defaultdict(list)
        for (label, i, j, phones, band), (ok, _, _) in saved.items():
            if label == name:
                votes[i, phones, band].append(ok)
        for row in load(out / (name + "_links.tsv")):
            c, b, k, j = [int(row[x]) for x in ("recipient", "cue", "k", "j")]
            strict = True
            versions = defaultdict(list)
            for phones in ("spare", "first"):
                for band in ("main", "other"):
                    accept = True
                    for i in [b, c]:
                        v = votes[i, phones, band]
                        accept &= sum(v) >= max(3, len(v) * 0.75)
                    hits = [
                        saved[name, i, n, phones, band] for i, n in ((c, k), (b, j), (c, k + 1))
                    ]
                    valid = accept and all(x[0] for x in hits)
                    direct = np.stack([x[1] for x in hits])
                    order = np.diff(direct, axis=0)
                    ok = (
                        valid
                        and min(order[:, 0]) > 1
                        and all(y[2] > x[2] for x, y in zip(hits, hits[1:]))
                    )
                    exact = ok and np.all(order > 0)
                    strict &= exact
                    w = min(limit(float(t)) for t in order[1])
                    versions[band].append(w)
                    if phones == "spare" and band == "main":
                        assert int(row["passes"]) == ok and int(row["ordered"]) == exact
                        if valid:
                            check(row, "max_ms", w)
            assert int(row["strict"]) == strict
            if strict:
                check(row, "strict_max", max(map(min, versions.values())))
        for row in load(out / (name + "_three.tsv")):
            y = [
                saved[name, i, j, row["set"], row["band"]]
                for i, j in [(429, 1), (430, 1), (431, 1), (429, 2)]
            ]
            assert int(row["marks"]) == all(z[0] for z in y)
            if int(row["marks"]):
                a, b, c, d = [z[1][int(row["index"])] for z in y]
                check(row, "apart_ms", c - b)
                check(row, "max_ms", limit(float(d - max(b, c))))


if __name__ == "__main__":
    root, out = map(Path, sys.argv[1:])
    signals = scan(root, out)
    check_bridges(signals, out)
    print(len(signals), "unshifted acoustic checks and both sets of bridges agree")
