"""Independent sensor test on HICEAS 19 July. See array-check.md."""

from collections import Counter
from contextlib import ExitStack
from statistics import median

import numpy as np
import soundfile as sf
from scipy.ndimage import maximum_filter1d, uniform_filter1d
from scipy.signal import butter, resample_poly, sosfiltfilt

from paths import needed, targets
from records import S

RAW = 500_000
HZ = 100_000
BAND = butter(4, [2500, 15_000], btype="bandpass", fs=RAW, output="sos")
PADDING = round(0.080 * RAW)
WINDOW = round(0.0008 * HZ)
SPAN = round(0.028 * HZ)


def correlation(reference, other, index):
    # Maximize over the full physical span, not just the predicted direction.
    x = other[index - WINDOW - SPAN : index + WINDOW + SPAN]
    total = np.r_[0, np.cumsum(x * x)]
    e = total[len(reference) :] - total[: -len(reference)]
    dot = np.correlate(x, reference, mode="valid")
    norm = np.sqrt(np.maximum(0, e) * (reference @ reference))
    corr = np.divide(dot, norm, out=np.zeros_like(dot), where=norm > 0)
    return corr


def lag(reference, other, index):
    corr = correlation(reference, other, index)
    k = int(np.argmax(corr))
    return (k - SPAN) * 1e3 / HZ, corr[k]


def signals(handle, t, dt, half):
    mid = round((t - dt * 0.001 * 1.48 / 36.56) * RAW)
    if mid < PADDING or mid + PADDING > len(handle):
        return "edge", None
    handle.seek(mid - PADDING)
    chunk = handle.read(2 * PADDING, dtype="float64", always_2d=True)[:, [0, 1, 5]].T
    u, v, z = resample_poly(sosfiltfilt(BAND, chunk, axis=1), 1, 5, axis=1)
    e = uniform_filter1d(z * z, round(0.00030 * HZ))
    d = round(half * HZ)
    i = len(z) // 2 - d
    i += int(np.argmax(e[i : i + 2 * d + 1]))
    if e[i] <= 0 or e[i] < 4 * np.median(e):
        return "weak", None
    ref = z[i - WINDOW : i + WINDOW]
    return "available", (ref, u, v, i)


def pulse(handle, t, dt):
    code, arr = signals(handle, t, dt, 0.001)
    if arr is None:
        return code, None
    ref, u, v, i = arr
    a, r = lag(ref, u, i)
    b, s = lag(ref, v, i)
    if min(r, s) < 0.50:
        return "correlation", None
    a *= 36.56 / 40.50
    b *= 36.56 / 39.52
    delta = (a + b) / 2 - dt
    if abs(a - b) > 0.15 + 1e-12 or abs(delta) > 0.25 + 1e-12:
        return "delay", None
    return "hit", float(delta)


def analyze(out, arrays, files):
    measured = arrays[3][0]
    byname = {p.name: p for p in files}
    counts = Counter()
    with ExitStack() as stack:
        handles = {
            t: stack.enter_context(sf.SoundFile(byname[name.split("/")[-1]]))
            for t, name, _ in needed(arrays)
        }
        if not all(
            f.channels == 6 and f.samplerate == RAW and len(f) == 60 * RAW for f in handles.values()
        ):
            raise ValueError("Unexpected NOAA recordings")
        for i, xs in targets(arrays):
            for shift in (0, -90, -60, -35, 35, 60, 90):
                complete = True
                fits = []
                for role, x in zip(("prior", "A", "B", "reply"), xs):
                    hits = []
                    markers = []
                    fail = Counter()
                    for mark in x.clicks:
                        t = mark / S + shift / 1000
                        stamp = next((k for k in handles if k <= t < k + 60), None)
                        markers.append(
                            (handles[stamp], t - stamp) if stamp is not None else (None, None)
                        )
                        cause, error = (
                            pulse(handles[stamp], t - stamp, measured[x][0])
                            if stamp is not None
                            else ("edge", None)
                        )
                        fail[cause] += 1
                        if cause == "hit":
                            hits.append(error)
                    fits.append(check_curves(out, i, shift, role, markers, measured[x][0]))
                    good = len(hits) >= 3 and 5 * len(hits) >= 3 * x.n
                    complete &= good
                    counts[shift, "clicks"] += x.n
                    counts[shift, "hits"] += len(hits)
                    counts[shift, "calls"] += int(good)
                    out.put(
                        "spare_channels",
                        "case shift_ms role clicks edges weak correlation delay hits median_delta_ms passed",
                        i,
                        shift,
                        role,
                        x.n,
                        fail["edge"],
                        fail["weak"],
                        fail["correlation"],
                        fail["delay"],
                        len(hits),
                        median(hits) if hits else None,
                        good,
                    )
                counts[shift, "trios"] += int(complete)
                delay, ok, stable = zip(*fits)
                prior, a, b, c = delay
                separated = (
                    abs(prior - c) <= 0.3 + 1e-10
                    and min(abs(a - b), abs(a - prior), abs(a - c), abs(b - prior), abs(b - c))
                    >= 1 - 1e-10
                )
                out.put(
                    "spare_trains",
                    "case shift_ms calls stable all separated all_stable_separated",
                    i,
                    shift,
                    sum(ok),
                    sum(stable),
                    all(ok),
                    separated if all(ok) else None,
                    all(stable) and separated,
                )
    for shift in sorted({s for s, k in counts}):
        out.put(
            "spare_totals",
            "shift_ms clicks hits calls_matched four_calls_matched",
            shift,
            *(counts[shift, k] for k in ("clicks", "hits", "calls", "trios")),
        )


GRID = np.arange(-2400, 2401) / 100
SAMPLES = [
    SPAN + np.rint(GRID * HZ / 1000 * distance / 36.56).astype(int) for distance in (40.50, 39.52)
]


def evidence(handle, t):
    sig = signals(handle, t, 0, 0.002)[1] if handle is not None else None
    if sig is None:
        return np.zeros_like(GRID)
    ref, u, v, i = sig
    return np.minimum(
        *(maximum_filter1d(correlation(ref, x, i), 11)[k] for k, x in zip(SAMPLES, (u, v)))
    )


def strongest(curves):
    curve = np.median(curves, axis=0)
    k = int(curve.argmax())
    return (
        float(GRID[k]),
        float(curve[k]),
        float(curve[k] - curve[abs(np.arange(len(curve)) - k) > 50].max()),
    )


def check_curves(out, case, shift, role, markers, expected):
    curves = np.array([evidence(f, t) for f, t in markers])

    def agree(delay, score, gap):
        return score >= 0.5 and gap >= 0.05 and abs(delay - expected) <= 0.25 + 1e-12

    d, r, gap = strongest(curves)
    ok = agree(d, r, gap)
    partial = sum(agree(*strongest(np.delete(curves, i, axis=0))) for i in range(len(curves)))
    stable = ok and partial == len(markers)
    out.put(
        "train_direction",
        "case shift_ms role clicks delta_ms strength lead agreement drops_agree stable",
        case,
        shift,
        role,
        len(curves),
        d - expected,
        r,
        gap,
        ok,
        partial,
        stable,
    )
    return d, ok, stable
