"""S08. Can held-out channels recover the same arrival paths at given times?"""

from itertools import combinations
from pathlib import Path
import sys
import numpy as np
from scipy.signal import butter, sosfiltfilt, fftconvolve
import soundfile as sf
from records import read_csv, PARENT
from hawaii import WAVE, inventory, SETS, place

HZ = 500000
BAND = butter(4, [2500, 15000], "bandpass", fs=HZ, output="sos")


def segment(folder, entries, band=BAND):
    table = [
        r for r in read_csv(PARENT / "hawaii-codas-minutes.csv") if r["file"] in WAVE
    ]
    day = entries[0].day
    begin = min(c.times[0] for c in entries)
    finish = max(c.times[-1] for c in entries)
    (item,) = [
        r
        for r in table
        if r["encounter"] == day
        and 0 <= begin * 1e-6 - float(r["start"]) < float(r["seconds"])
    ]
    origin = round(float(item["start"]) * HZ)
    left = begin // 2 - origin - HZ // 2
    right = finish // 2 - origin + HZ // 2
    with sf.SoundFile(folder / "S08" / (item["file"] + ".flac")) as f:
        assert f.samplerate == HZ and f.channels == 6 and 0 < left < right < f.frames
        f.seek(left)
        data = f.read(right - left)
    print(
        "  minute", item["file"], "clip samples", np.count_nonzero(abs(data) >= 0.999)
    )
    return sosfiltfilt(band, data, axis=0), left + origin


def energy(x, width):
    s = np.r_[0.0, np.cumsum(x * x)]
    return np.maximum(s[width:] - s[:-width], 1e-28)


def near_center(wave, k):
    cut = wave[k - 875 : k + 875]
    return k - 800 + np.argmax(energy(cut, 150))


def estimate(y, k, near, others, factors):
    """Use only the supplied time. Return positive and polarity-free matches."""
    radius = 15500
    k = near_center(y[:, near], k)
    a = y[k - 400 : k + 400, near]
    noise = np.median(energy(y[k - radius - 400 : k + radius + 400, near], 800))
    level = 10 * np.log10(max(1e-28, a @ a) / noise)
    rows = []
    for j, factor in zip(others, factors):
        signal = y[k - radius - 400 : k + radius + 400, j]
        power = energy(signal, 800)
        corr = fftconvolve(signal, a[::-1], mode="valid") / np.sqrt(
            power * max(1e-28, a @ a)
        )
        locations = np.array([corr.argmax(), abs(corr).argmax()])
        lag = (locations - radius) * 1000 / HZ / factor
        far_level = 10 * np.log10(power[locations] / np.median(power))
        rows.append(
            np.column_stack((lag, corr[locations], np.minimum(level, far_level)))
        )
    return np.stack(rows, axis=1)


def channels(wire, original):
    near, side = map(int, wire["pair"].split())
    far = int(wire["far"])
    ratio = float(wire["ratio"])
    if original:
        return near, [far], [1.0]
    rest = sorted(set(range(6)) - {near, side, far})
    (close,) = [i for i in rest if i // 3 == near // 3]
    far_set = [i for i in rest if i != close]
    return close, far_set, [1 + ((j - far) - (close - near)) / ratio for j in far_set]


def agree(table, d, limit=0.15):
    lag, corr, level = table.T
    valid = np.all((abs(corr) >= 0.50) & (level >= 6), axis=0)
    return valid, np.all(abs(lag - d) <= limit, axis=0) & valid


def count(table, d, foils, detail=False):
    valid, hit = agree(table, d)
    n = hit.sum()
    passed = bool(n >= 3 and n * 2 > len(table))
    wide = agree(table, d, 0.50)[1]
    wrong = np.any([agree(table, q)[1] for q in foils], axis=0)
    if detail:
        print(
            "  marks, valid, matched, wide, other matches, path",
            len(table),
            valid.sum(),
            n,
            wide.sum(),
            wrong.sum(),
            int(passed),
        )
    return passed, hit


def survey(y, origin, entries, wire, original):
    cfg = channels(wire, original)
    print("  sensors", cfg[0], cfg[1], "delay factors", np.round(cfg[2], 4))
    approved = []
    for c in entries:
        d = c.delay / 1000
        rivals = [q.delay / 1000 for q in entries if q.line != c.line]
        marks = np.rint(c.times / 2).astype(int) - origin
        measurements = np.array([estimate(y, k, *cfg) for k in marks])
        print(" line", c.line, "expected ms", d)
        passed, hits = count(measurements[:, 0], d, rivals, True)
        print("  absolute", end=" ")
        count(measurements[:, 1], d, rivals, True)
        if passed:
            approved.append(c.line)
        if original:
            continue
        mu = measurements[hits, 0, :, 0].mean(axis=1)
        if len(mu) > 1:
            est = np.polyfit((marks[hits] - marks[0]) / HZ, mu, 1)[0]
            print(
                "  matched med ms, slope ms/s, range ms",
                *np.round([np.median(mu), est, np.ptp(mu)], 5),
            )
        print(
            "  correlation rejects, level rejects",
            np.sum(np.any(measurements[:, 0, :, 1] < 0.5, axis=1)),
            np.sum(np.any(measurements[:, 0, :, 2] < 6, axis=1)),
        )
        trials = []
        for shift in [-0.2, -0.1, 0.1, 0.2]:
            t = np.array([estimate(y, k + round(HZ * shift), *cfg)[0] for k in marks])
            ok, h = count(t, d, rivals)
            trials.append((int(h.sum()), int(ok)))
        print("  clock decoys hits, path", trials)
    print("  passing", approved)
    return approved


def main(folder):
    calls, wires = inventory(folder)
    for indices in SETS:
        entries = [calls[i] for i in indices]
        print("SET", indices, "other species", any(c.other for c in entries))
        y, origin = segment(folder, entries)
        wire = wires[entries[0].day]
        supported = survey(y, origin, entries, wire, False)
        survey(y, origin, entries, wire, True)
        print("all supported", len(supported) == len(entries))
        print(
            "supported pairs",
            [(i, j, place(calls[i], calls[j])) for i, j in combinations(supported, 2)],
        )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
