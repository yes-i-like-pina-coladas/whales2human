"""Recheck the relative lags within and across each array at native sample rate."""

from collections import defaultdict
from itertools import permutations
from pathlib import Path
import sys
import numpy as np
from scipy.signal import butter, sosfiltfilt, fftconvolve
import soundfile as sf

from archive import files
from pacific import Files, table
from pending import MS, ticks, write
from reversal import observations, load

FREQUENCIES = {"main": (2500, 15000), "other": (5000, 22000)}
SELECT = {(417, 2), (418, 1), (417, 4), (418, 3), (429, 1), (429, 2), (430, 1), (431, 1)}
FILTERS = {
    k: butter(4, v, btype="bandpass", fs=500000, output="sos") for k, v in FREQUENCIES.items()
}


def centers(out, runs, settings):
    positions = defaultdict(dict)
    for r in load(out / "rival_pulses.tsv"):
        if r["band"] != "main" or r["status"] == "edge":
            continue
        i, j = int(r["line"]), int(r["mark"])
        row = runs[i]
        w = settings[row.name]
        h, x, y = w.setup(r["set"])
        base = row.marks[j - 1] / MS
        origin = (
            base
            + float(r["peak_minus_mark"])
            + (row.delay + float(r["delay_error"])) * w.scale(h, w.a)
        )
        for k, lag in zip((h, x, y), (0.0, float(r["lagA"]), float(r["lagB"]))):
            positions[i, j][k] = round((origin + lag) * 500)
    return {k: np.array([a[i] for i in range(6)]) for k, a in positions.items() if len(a) == 6}


def pulses(paths, runs, pts):
    starts = {d["file"]: ticks(d["start"]) for d in table("hawaii-codas-minutes.csv")}
    tape = Files()
    tasks = defaultdict(list)
    for (i, j), arr in pts.items():
        t = runs[i].marks[j - 1]
        name = tape.lookup(runs[i].name, t)
        center = round((t - starts[name]) / MS * 500)
        tasks[name].append((center, i, j, arr - round(starts[name] / MS * 500) - center + 40000))
    for stem, items in sorted(tasks.items()):
        with sf.SoundFile(paths[stem]) as src:
            assert src.samplerate == 500000 and src.channels == 6
            low = high = -1
            for center, i, j, loc in sorted(items):
                left = center - 40000
                if left < 0 or center + 40000 > len(src):
                    continue
                if center + 40000 > high:
                    src.seek(left)
                    low = left
                    audio = src.read(1500000)
                    high = left + len(audio)
                z = audio[left - low : left - low + 80000]
                yield (i, j), loc, z


def estimates(raw, filtered, loc, radius):
    measures = {}
    for i, j in permutations(range(6), 2):
        limit = 800 if i // 3 == j // 3 else 17000
        a, b = loc[i] - radius, loc[i] + radius
        if a < limit or b + limit > len(raw):
            return None
        ref = filtered[a:b, i]
        x = filtered[a - limit : b + limit, j]
        num = fftconvolve(x, ref[::-1], "valid")
        en = np.cumsum(np.r_[0.0, x * x])
        bottom = np.sqrt(np.maximum(0, (en[len(ref) :] - en[: -len(ref)]) * (ref @ ref)))
        v = np.divide(num, bottom, out=np.zeros_like(num), where=bottom > 0)
        base = loc[j] - loc[i]
        idx = int(v.argmax())

        def make(h):
            dt = h - limit
            clipping = (
                max(np.max(abs(raw[a:b, i])), np.max(abs(raw[a + dt : b + dt, j]))) >= 32767 / 32768
            )
            return dt, float(v[h]), int(clipping)

        measures[i, j, "free"] = make(idx)
        if limit > 800:
            lo, hi = max(0, base + limit - 125), min(len(v), base + limit + 126)
            if lo >= hi:
                return None
            measures[i, j, "local"] = make(lo + int(v[lo:hi].argmax()))
    return measures


def process(data, key, loc, signature, mode):
    if signature is None:
        data["measurements"].append(dict(**key, mode=mode, usable=0))
        return
    short = []
    lags = {}
    power = []
    consistency = []
    for i, j in ((0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3)):
        u, v = (signature[a, b, "free"] for a, b in [(i, j), (j, i)])
        p = (u[0] - v[0]) / 2
        lags[i, j] = p
        lags[j, i] = -p
        short.append(abs(p - (loc[j] - loc[i])) / 500)
        power.extend([r[1] if not r[2] else -1 for r in (u, v)])
        consistency.append(abs(u[0] + v[0]) / 500)
    cycle = [(lags[a, a + 1] + lags[a + 1, a + 2] + lags[a + 2, a]) / 500 for a in (0, 3)]
    passed = min(power) >= 0.5 and max(consistency) <= 0.02 and max(map(abs, cycle)) <= 0.03
    z, w = signature[2, 3, mode], signature[3, 2, mode]
    long = (z[0] - w[0]) / 2
    checks = [abs(z[0] - loc[3] + loc[2]), abs(w[0] - loc[2] + loc[3])]
    far = (
        min(z[1], w[1]) >= 0.5
        and not (z[2] or w[2])
        and abs(z[0] + w[0]) <= 25
        and max(checks) <= 125
    )
    t = np.array([lags[2, 0], lags[2, 1], 0, long, long + lags[3, 4], long + lags[3, 5]])
    ok = 0
    for (a, b, which), (dt, p, clipping) in signature.items():
        if a // 3 == b // 3 or which != mode:
            continue
        ok += int(abs(dt - t[b] + t[a]) <= 25 and p >= 0.5 and not clipping)
    data["measurements"].append(
        dict(
            **key,
            mode=mode,
            usable=1,
            short=int(passed),
            long=int(far),
            passed=int(passed and far),
            low_rho=min(power),
            opposite=max(consistency),
            cycle0=cycle[0],
            cycle1=cycle[1],
            difference=float(np.median(short)),
            worst=max(short),
            long_rho=min(z[1], w[1]),
            long_clipped=z[2] or w[2],
            long_opposite=abs(z[0] + w[0]) / 500,
            long_error=max(checks) / 500,
            consistent=ok,
            q=long / 500,
            p0=t[0] / 500,
            p1=(t[5] - long) / 500,
        )
    )


def run(root, out):
    paths = {p.stem: p for p in files(root, "HICEAS")}
    _, runs, settings, stored = observations(root, out)
    pts = centers(out, runs, settings)
    for (i, j, how, band), u in stored.items():
        if how == "rival" and band == "main":
            assert np.array_equal(u, pts[i, j])
    data = defaultdict(list)
    for (i, j), positions, raw in pulses(paths, runs, pts):
        for band, sos in FILTERS.items():
            y = sosfiltfilt(sos, raw, axis=0)
            for radius in (400, 800):
                key = dict(
                    line=i,
                    mark=j,
                    band=band,
                    frames=2 * radius,
                    six_sensors=int((i, j, "rival", "main") in stored),
                )
                sign = estimates(raw, y, positions, radius)
                if (i, j) in SELECT and sign:
                    for (a, b, method), (dt, peak, sat) in sign.items():
                        data["detail"].append(
                            dict(
                                **key,
                                source=a,
                                target=b,
                                method=method,
                                delay=dt / 500,
                                score=peak,
                                clip=sat,
                                dev=(dt - positions[b] + positions[a]) / 500,
                            )
                        )
                for mode in ("free", "local"):
                    process(data, key, positions, sign, mode)
    for key, rows in data.items():
        write(out, "aperture_" + key, rows)
    print(len(pts), "mark positions,", len(data["measurements"]), "channel comparisons")


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
