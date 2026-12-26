"""Signal-level bounds and digital recovery through successive subtraction."""

import argparse
from fractions import Fraction
from itertools import product
from math import sqrt
from pathlib import Path
from statistics import median

import numpy as np
from scipy.signal import butter, sosfiltfilt

from budget import depth_upper
from collision import (
    observed,
    cut,
    view,
    norms,
    waveforms,
    project,
    dots,
    correlations,
    overlap,
    BCODES,
    CODES,
    REFS,
    FS,
    LENGTH,
)
from context import pressure
from pending import MS, read, wear, write

BANDS = ((1, 45), (5, 35), (3, 10), (17, 24))


def subtract(windows, trend):
    centered = windows - windows.mean(axis=1, keepdims=True)
    if trend:
        x = np.arange(windows.shape[1], dtype=float)
        x -= x.mean()
        slope = np.einsum("ijk,j->ik", centered, x) / (x @ x)
        centered -= slope[:, None, :] * x[None, :, None]
    return centered


def removed(y, lo, hi, grid, data):
    scan = view(y, lo, hi)
    waves = np.array([cut(y, grid[x]) for x in REFS])
    for name, degree in [("raw", None), ("constant", False), ("linear", True)]:
        testing = scan if degree is None else subtract(scan, degree)
        ref = waves if degree is None else subtract(waves, degree)
        x = np.linalg.norm(testing, axis=(1, 2))
        baseline = abs(testing).max()
        old = np.linalg.norm(ref, axis=(1, 2))
        peaks = abs(ref).max(axis=(1, 2))
        if degree is None:
            raw_max, raw_norm = baseline, x.max()
        row = dict(
            method=name,
            max_abs=baseline,
            cut_norm=x.max(),
            peak_ratio=baseline / raw_max,
            norm_ratio=x.max() / raw_norm,
        )
        for k, r in [("C", slice(5)), ("B", slice(5, None))]:
            row[k + "_peak"] = baseline / median(peaks[r])
            row[k + "_norm"] = x.max() / median(old[r])
        data["trend"].append(row)
        if degree is not None:
            units = ref / old[:, None, None]
            cross = correlations(units)
            vals = dots(y, units, lo, hi)
            data["sensitivity"].extend(dict(method=name, **z) for z in overlap(vals, old, cross))
    for k in range(2):
        z = y[lo : hi + 1, k]
        data["background"].append(
            dict(
                channel=k + 1,
                mean=z.mean(),
                sd=z.std(),
                maximum=abs(z).max(),
                rms=np.sqrt((z * z).mean()),
            )
        )


def level(y, grid, lo, hi, start, length):
    energy = np.sum(y * y, axis=1)
    run = np.cumsum(np.r_[0.0, energy])
    left = lo - start
    right = hi - start + 1
    e = sqrt(max(run[left + length : right + length] - run[left:right]))
    m = min(sqrt(run[grid[k] - start + length] - run[grid[k] - start]) for k in REFS)
    return e, m


def free(y, grid, lo, hi):
    for start, length in [(72, 180), (120, 1320)]:
        e, m = level(y, grid, lo, hi, start, length)
        for extra in [0, 1, 5]:
            bound = (1 + extra) * sqrt(2) * e / m
            ans = dict(frames=length, background=extra, largest=e, smallest=m, relative=e / m)
            for rho in [0, 0.7, 0.9, 0.99, 0.999]:
                ans["maximum_" + str(rho)] = bound / sqrt(1 - rho**2)
            for size in [0.1, 0.3, 1]:
                ans["needed_" + str(size)] = sqrt(max(0.0, 1 - (bound / size) ** 2))
            yield ans


def scenarios():
    yield "none", 0, 1, 0.0
    for scale in [0.1, 0.3, 1.0]:
        for role in ("B", "C"):
            yield role, 0, 1, scale
        for sign, d in product([1, -1], (0, 12, -12, 120, -120, 480, -480, 1200, -1200)):
            yield "CB", d, sign, scale


def update(coeff, idx, center, v, cross):
    lo = max(0, center - LENGTH + 1)
    hi = min(coeff.shape[1], center + LENGTH)
    offset = LENGTH - 1 - center
    coeff[:, lo:hi] += v * cross[idx, :, lo + offset : hi + offset]


def best(coeff, pool):
    i, j = np.unravel_index(abs(coeff[pool]).argmax(), (len(pool), coeff.shape[1]))
    return pool[i], int(j), coeff[pool[i], j]


def separate(coeff, cross, bank, choices, first):
    second = "B" if first == "C" else "C"
    # Subtract projection onto the selected first template over its full support.
    i, j, amplitude = choices[first]
    leftover = coeff.copy()
    update(leftover, i, j, -amplitude, cross)
    u, k, _ = best(leftover, bank[second])
    s = cross[i, u, LENGTH - 1 + k - j] if abs(k - j) < LENGTH else 0
    z = coeff[u, k]
    return {
        first: (i, j, (amplitude - s * z) / (1 - s * s)),
        second: (u, k, (z - s * amplitude) / (1 - s * s)),
    }


def attempts(original, cross, sizes, origin):
    for mode, d, polarity, scale in scenarios():
        rows = []
        for i, j in product(range(5), range(5, 9)):
            bank = dict(C=[k for k in range(5) if k != i], B=[k for k in range(5, 9) if k != j])
            peaks = {"C": origin, "B": origin + d}
            coefs = original.copy()
            for code, idx, gain in (("C", i, scale), ("B", j, polarity * scale)):
                if code in mode:
                    update(coefs, idx, peaks[code], gain * sizes[idx], cross)
            choices = {key: best(coefs, refs) for key, refs in bank.items()}
            lead = max(choices, key=lambda k: abs(choices[k][2]))
            for key in ("C", "B"):
                result = separate(coefs, cross, bank, choices, key)
                got = {}
                for voice, (tag, pos, amp) in result.items():
                    loud = abs(amp) > 0.1 * sizes[tag]
                    got[voice + "_loud"] = int(loud)
                    got[voice + "_placed"] = int(loud and abs(pos - peaks[voice]) <= 60)
                got["both"] = got["C_placed"] * got["B_placed"]
                rows.append((key, got))
                if key == lead:
                    rows.append(("largest", got))
        for order in ("largest", "C", "B"):
            selected = [v for k, v in rows if k == order]
            assert len(selected) == 20
            yield dict(
                sources=mode,
                offset=d,
                polarity=polarity,
                scale=scale,
                first=order,
                tests=len(selected),
                **{k: sum(r[k] for r in selected) for k in selected[0]},
            )


def echo(root):
    calls = read(root)[0]
    signals = pressure(root)
    masks = wear()
    a, b = calls[21], calls[20]
    latest = b.marks[4]
    z = depth_upper(signals, b.tag, latest, masks, 1) + 5
    cap = 2 * z / 1.435
    for marks, symbols in ((a.marks, CODES), (b.marks, BCODES)):
        for t, label in zip(marks, symbols):
            d = (latest - t) / MS
            earliest = d / 1.0001 - 15
            yield dict(
                stimulus=label,
                gap_ms=d,
                min_ms=earliest,
                upper_depth=z,
                max_echo_ms=cap,
                excluded=int(earliest > cap),
                min_extra_path_m=earliest * 1.45,
                required_depth_m=earliest * 1.435 / 2,
            )


def run(root, out):
    signal, coord, _, windows = observed(root, out)
    grid = coord["strong"]
    lo, hi = windows[25]
    mid = round(Fraction(sum(map(int, project(grid))), 2)) - lo
    data = {name: [] for name in ("background", "trend", "sensitivity", "free", "recover")}
    removed(signal, lo, hi, grid, data)
    variants = waveforms(signal)
    for a, b in BANDS:
        filt = butter(4, [1000 * a, 1000 * b], fs=FS, btype="bandpass", output="sos")
        variants[f"{a}-{b}"] = sosfiltfilt(filt, signal, axis=0)
    for name, y in variants.items():
        unit, size = norms(y, grid)
        coefs = dots(y, unit, lo, hi)
        cross = correlations(unit)
        if name != "raw":
            data["free"].extend(dict(method=name, **r) for r in free(y, grid, lo, hi))
        if name not in ("raw", "band"):
            data["sensitivity"].extend(dict(method=name, **r) for r in overlap(coefs, size, cross))
        else:
            data["recover"].extend(
                dict(method=name, **r) for r in attempts(coefs, cross, size, mid)
            )
    for name, values in data.items():
        write(out, "collision_" + name, values)
    write(out, "collision_echo", echo(root))


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
