"""Measure the predicted common beat and the displaced mark. See collision-plan.md."""

import argparse
from fractions import Fraction
from itertools import product
from math import ceil, floor
from pathlib import Path
from statistics import median

import numpy as np
from scipy.signal import butter, sosfiltfilt

from direction import detect, frame, join
from flags import contact
from pending import MAIN, MAIN_SHA, S, read, records, write
from stereo import FS, bank

LEFT, RIGHT = 72, 108
LENGTH = LEFT + RIGHT
CODES = ["C" + str(j) for j in range(1, 6)]
BCODES = ["B" + str(j) for j in range(1, 5)]
REFS = CODES + BCODES
ORDER = REFS + ["B5"]
RADIUS = (10, 25, 50)


def cut(data, j):
    return data[j - LEFT : j + RIGHT]


def view(data, lo, hi):
    return np.lib.stride_tricks.sliding_window_view(
        data[lo - LEFT : hi + RIGHT], LENGTH, axis=0
    ).swapaxes(1, 2)


def waveforms(x):
    sos = butter(4, [2000, 45000], fs=FS, btype="bandpass", output="sos")
    return {"raw": x, "band": sosfiltfilt(sos, x, axis=0)}


def project(t):
    return (2 * t["C5"] - t["C4"], 2 * t["B4"] - t["B3"])


def observed(root, out):
    seq, raw, index = bank(root)
    tags = read(root)[0]
    near = contact(tags, 10)[1]
    links = join(seq, raw, out)
    c, b = seq[21], seq[20]
    assert (c.line, b.line, index[23], index[22]) == (23, 22, 1217, 1241)
    shift = links[23, 22]
    data = raw[23]
    coord = {"marked": {}, "strong": {}, "early": {}}
    picked = {}
    for role, x, s in [("C", c, 0), ("B", b, shift)]:
        for j, t in enumerate(x.marks, 1):
            label = role + str(j)
            coord["marked"][label] = Fraction((t - c.start) * FS, S) + FS // 2
            i = frame(t - x.start) + FS // 2
            peak = i + s
            a = data[peak - 1440 : peak + 1200]
            assert len(a) == 2640 and np.array_equal(a, raw[x.line][i - 1440 : i + 1200])
            picked[label] = {}
            for name in ("strong", "early"):
                v = detect(data, peak, j in near.get(x.line, ()), name == "early")
                coord[name][label] = v.sample
                picked[label][name] = (
                    a.astype(float) - a.mean(axis=0),
                    v.sample - peak + 1440,
                    v.reason,
                )
    windows = {}
    projections = [j for v in coord.values() for j in project(v)]
    for radius in RADIUS:
        pad = FS * radius // 1000
        lo = floor(min(projections)) - pad
        hi = ceil(max(projections)) + pad
        assert lo >= LEFT and hi + RIGHT <= len(data)
        assert np.array_equal(
            data[lo - LEFT : hi + RIGHT], raw[22][lo - shift - LEFT : hi - shift + RIGHT]
        )
        windows[radius] = (lo, hi)
    return data.astype(float) / 32768, coord, picked, windows


def timings(coord):
    for method, t in coord.items():
        p, q = project(t)

        def ms(x):
            return float(x * 1000 / FS)

        def origin(x):
            return ms(x - t["C1"])

        yield dict(
            clock=method,
            C_beat=origin(p),
            B_beat=origin(q),
            apart=ms(q - p),
            B5_after_C5=ms(t["B5"] - t["C5"]),
            C_gap=ms(t["C5"] - t["C4"]),
            B5_after_second_C_beat=ms(t["B5"] - 2 * p + t["C5"]),
        )


def limit(x, a, b):
    band = np.fft.rfftfreq(240, 1 / FS)
    left, right = np.fft.rfft(x.T * np.hanning(120), n=240)
    if a is not None:
        mask = (band < a) | (band > b)
        left[mask] = right[mask] = 0
    denom = np.linalg.norm(np.fft.irfft(left, n=240)) * np.linalg.norm(np.fft.irfft(right, n=240))
    if denom == 0:
        return None, None
    corr = np.fft.irfft(right * left.conj(), n=7680) * 32 / denom
    vals = corr[np.arange(-153, 154)]
    idx = int(np.argmax(vals)) - 153
    quality = float(vals[idx + 153])
    lag = idx * 1e6 / (FS * 32)
    return (lag if abs(idx) < 153 and quality >= 0.7 else None), quality


def directions(picked, meta):
    for method, band in product(("strong", "early"), ("wide", "low", "high")):
        a, b = {"wide": (None, None), "low": (3000, 10000), "high": (17000, 24000)}[band]
        lags = {}
        quality = {}
        for key in ORDER:
            centered, j, reason = picked[key][method]
            lag, q = limit(centered[j - 60 : j + 60], a, b)
            lags[key] = lag if reason in ("ok", "correlation") else None
            quality[key] = q
        for key, v in lags.items():
            cs = [lags[i] for i in CODES if i != key and lags[i] is not None]
            bs = [lags[i] for i in BCODES if i != key and lags[i] is not None]
            result = "missing"
            diff = margin = None
            if len(cs) >= 2 and len(bs) >= 2 and v is not None:
                diff = median(cs) - median(bs)
                margin = abs(v - median(bs)) - abs(v - median(cs))
                result = (
                    "close"
                    if abs(diff) <= 4
                    else "C"
                    if margin > 0
                    else "B"
                    if margin < 0
                    else "tie"
                )
            yield dict(
                method=method,
                band=band,
                click=key,
                channel_us=v,
                correlation=quality[key],
                ref_C=len(cs),
                ref_B=len(bs),
                separation=diff,
                C_margin=margin,
                closest=result,
                ipi_ms=float(meta[23 if key.startswith("C") else 22]["IPI" + key[1:]]),
            )


def norms(data, grid):
    samples = np.array([cut(data, grid[k]) for k in REFS])
    sizes = np.linalg.norm(samples.reshape(len(samples), -1), axis=1)
    return samples / sizes[:, None, None], sizes


def similarity(data, grid, signals):
    original = signals.reshape(len(REFS), -1)
    for key in ORDER:
        copies = view(data, grid[key] - 24, grid[key] + 24).reshape(49, -1)
        cc = (copies / np.linalg.norm(copies, axis=1, keepdims=True)) @ original.T
        for mode, mat in (("signed", cc), ("absolute", np.abs(cc))):
            maxima = mat.max(axis=0)
            x, y = [
                median(
                    [
                        float(maxima[i])
                        for i, k in enumerate(REFS)
                        if key != k and k.startswith(voice)
                    ]
                )
                for voice in ("C", "B")
            ]
            yield dict(
                mode=mode,
                click=key,
                toward_C=x,
                toward_B=y,
                closest="C" if x > y else "B" if x < y else "tie",
            )


def envelope(data, grid, windows):
    for pad, (lo, hi) in windows.items():
        area = data[lo : hi + 1]
        z = abs(area).max(axis=1)
        at = lo + int(z.argmax())
        power = np.sqrt(np.einsum("ijk,ijk->i", view(data, lo, hi), view(data, lo, hi)))
        row = dict(
            radius=pad,
            window_frames=len(z),
            peak=float(z.max()),
            norm=float(power.max()),
            peak_ms=(at - grid["C1"]) * 1000 / FS,
            clip=int(z.max() >= 32767 / 32768),
        )
        for keys in (CODES, BCODES):
            clips = [cut(data, grid[k]) for k in keys]
            for label, y, sample in [
                ("peak", z.max(), [abs(q).max() for q in clips]),
                ("norm", power.max(), [np.linalg.norm(q) for q in clips]),
            ]:
                for agg in (median, min):
                    row[keys[0][0] + "_" + label + "_" + agg.__name__] = float(y / agg(sample))
        yield row


def correlations(signals):
    return np.array(
        [
            [sum(np.correlate(a[:, i], b[:, i], mode="full") for i in (0, 1)) for b in signals]
            for a in signals
        ]
    )


def dots(data, templates, lo, hi):
    return np.array(
        [
            sum(
                np.correlate(data[lo - LEFT : hi + RIGHT, k], s[:, k], mode="valid") for k in (0, 1)
            )
            for s in templates
        ]
    )


def caps(a, b, r):
    if r >= 1:
        return float("inf"), float("inf")
    return (a + r * b) / (1 - r**2), (b + r * a) / (1 - r**2)


def extremes(x, y, cross):
    """Enumerate overlapping supports. A disjoint partner exists at every location."""
    if len(x) < 2 * LENGTH or len(x) != len(y):
        raise ValueError("window too short")
    xc, yc = float(np.max(abs(x))), float(np.max(abs(y)))
    for offset in range(1 - LENGTH, LENGTH):
        rho = cross[LENGTH - 1 + offset]
        if abs(rho) >= 1:
            return float("inf"), float("inf")
        a = x[max(-offset, 0) : len(x) - max(offset, 0)]
        b = y[max(offset, 0) : len(x) - max(-offset, 0)]
        xc = max(xc, float(np.abs(a - rho * b).max() / (1 - rho * rho)))
        yc = max(yc, float(np.abs(b - rho * a).max() / (1 - rho * rho)))
    return xc, yc


def overlap(coefs, norm, cross):
    maximum = abs(coefs).max(axis=1)
    for i, j in product(range(5), range(5, 9)):
        a, b = maximum[i], maximum[j]
        rho = float(abs(cross[i, j]).max())
        p, q = caps(a, b, rho)
        u, v = extremes(coefs[i], coefs[j], cross[i, j])
        assert u <= p + 1e-10 and v <= q + 1e-10
        row = dict(
            C=REFS[i],
            B=REFS[j],
            rho=rho,
            C_single=a / norm[i],
            B_single=b / norm[j],
            C_bound=p / norm[i],
            B_bound=q / norm[j],
            C_fit=u / norm[i],
            B_fit=v / norm[j],
        )
        for z, amount, size in [("C", p, norm[i]), ("B", q, norm[j])]:
            for multiple in (0.1, 1):
                row[z + "_noise_" + str(multiple)] = max(
                    0.0, (multiple * size - amount) * (1 - rho)
                )
        yield row


def recover(base, cross, norm, origin):
    # A translated, injected template changes the correlation by its shifted
    # cross-correlation with each reference. Check in source coordinates too.
    rho = abs(cross).max(axis=2)
    g = origin
    for i, j in product(range(5), range(5, 9)):
        cidx = [q for q in range(5) if q != i]
        bidx = [q for q in range(5, 9) if q != j]

        def score(mode, displacement, polarity, gain):
            coefs = base.copy()
            for code, idx, at, level in (
                ("C", i, g, gain),
                ("B", j, g + displacement, gain * polarity),
            ):
                if code in mode:
                    coefs[:, at - LENGTH + 1 : at + LENGTH] += level * norm[idx] * cross[idx]
            values = abs(coefs)
            heights = values.max(axis=1)
            when = values.argmax(axis=1)
            bounds = [0.0, 0.0]
            for h, k in product(cidx, bidx):
                r, s = caps(heights[h], heights[k], rho[h, k])
                bounds[0] = max(bounds[0], r / norm[h])
                bounds[1] = max(bounds[1], s / norm[k])
            result = {}
            for label, idx, at, cap in (
                ("C", cidx, g, bounds[0]),
                ("B", bidx, g + displacement, bounds[1]),
            ):
                col = max(idx, key=lambda q: heights[q] / norm[q])
                passes = heights[col] / norm[col] > 0.1
                result[label + "_loud"] = int(passes)
                result[label + "_placed"] = int(passes and abs(when[col] - at) <= 60)
                result[label + "_allowed"] = int(cap >= 0.1)
            result["both"] = result["C_placed"] * result["B_placed"]
            return result

        yield "none", 0, 1, 0.0, score("none", 0, 1, 0.0)
        for gain in (0.1, 0.3, 1.0):
            for source in ("C", "B"):
                yield source, 0, 1, gain, score(source, 0, 1, gain)
            for d, sign in product([0, 12, -12, 120, -120, 480, -480, 1200, -1200], (1, -1)):
                yield "CB", d, sign, gain, score("CB", d, sign, gain)


def challenge(base, cross, norm, origin):
    groups = {}
    for mode, delta, polarity, scale, result in recover(base, cross, norm, origin):
        group = groups.setdefault(
            (mode, delta, polarity, scale), dict(trials=0, **dict.fromkeys(result, 0))
        )
        group["trials"] += 1
        for k, v in result.items():
            group[k] += v
    for (mode, delta, polarity, scale), result in groups.items():
        yield dict(sources=mode, offset=delta, polarity=polarity, scale=scale, **result)


def run(root, out):
    data, coord, picked, windows = observed(root, out)
    grid = coord["strong"]
    info = dict(enumerate(records(root / MAIN, MAIN_SHA), 2))
    write(out, "collision_times", timings(coord))
    write(out, "collision_delays", directions(picked, info))
    stats, levels, pairs, tests = [], [], [], []
    for name, y in waveforms(data).items():
        signals, size = norms(y, grid)
        xcorr = correlations(signals)
        stats.extend(dict(signal=name, **z) for z in similarity(y, grid, signals))
        levels.extend(dict(signal=name, **z) for z in envelope(y, grid, windows))
        for pad, (lo, hi) in windows.items():
            vals = dots(y, signals, lo, hi)
            pairs.extend(dict(signal=name, radius=pad, **z) for z in overlap(vals, size, xcorr))
            if pad == 25:
                origin = round(Fraction(sum(map(int, project(grid))), 2)) - lo
                tests.extend(dict(signal=name, **z) for z in challenge(vals, xcorr, size, origin))
    write(out, "collision_similarity", stats)
    write(out, "collision_energy", levels)
    write(out, "collision_limits", pairs)
    write(out, "collision_recovery", tests)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
