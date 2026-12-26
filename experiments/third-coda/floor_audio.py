"""Independent peak and delay calculation from native recordings. See floor-audio.md."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import combinations
from math import ceil, cos, floor, radians

import numpy as np
import soundfile as sf
from scipy import signal

from floor_activity import inspect
from floor_context import ROLES, episodes, indicators
from records import rows

PAIRS = np.array(list(combinations(range(4), 2)))
UP = 16


@dataclass
class Peaks:
    times: np.ndarray
    directions: np.ndarray
    levels: np.ndarray


def geometry(row):
    """Same signed arms as #2986. Pair ij lag is arrival at j minus arrival at i."""
    corner = int(row["corner"]) - 1
    ends = [i for i in [1, 2, 3] if i != corner] + [0]
    x = np.zeros((4, 3))
    x[ends] = np.diag([float(row[k]) / 100 for k in ("x_cm", "y_cm", "up_cm")])
    assert len(set(ends + [corner])) == 4
    i, j = PAIRS.T
    return (x[i] - x[j]) / 1500


def delays(y, fs, peak, matrix):
    """Time domain convention via a zero-padded cross-spectrum. Units in seconds."""
    half = round(0.003 * fs)
    assert (peak >= half).all() and (peak + half <= y.shape[1]).all()
    seg = y[:, peak[:, None] + np.arange(-half, half)]
    seg = seg * np.hanning(2 * half)
    n = 4 * half
    spec = np.fft.rfft(seg, n=n, axis=-1)
    norm = np.linalg.norm(seg, axis=-1)
    lag = np.empty((len(peak), 6))
    quality = np.ones(len(peak))
    for k, (i, j) in enumerate(PAIRS):
        maxlag = int(np.linalg.norm(matrix[k]) * 1.15 * fs * UP)
        space = np.arange(-maxlag, maxlag + 1)
        # Interpolate this *linear* correlation via the padded DFT.
        cross = np.conjugate(spec[i]) * spec[j]
        cross[:, -1] *= 0.5
        fit = np.fft.irfft(cross, n=n * UP, axis=-1)[:, space] * UP
        where = np.argmax(fit, axis=-1)
        lag[:, k] = space[where] / (fs * UP)
        best = fit[np.arange(len(peak)), where]
        quality = np.minimum(quality, best / np.maximum(norm[i] * norm[j], 1e-30))
    u = lag @ np.linalg.pinv(matrix).T
    resid = np.sqrt(((lag - u @ matrix.T) ** 2).mean(axis=-1))
    length = np.linalg.norm(u, axis=-1)
    ok = (quality >= 0.30) & (np.abs(length - 1) <= 0.20) & (resid <= 50e-6)
    return ok, u / np.maximum(length, 1e-30)[:, None]


def extract(x, fs, matrix, origin=0):
    """No use of label times or directions. Chunk interpolation for bounded memory."""
    assert fs in (8000, 16000) and x.shape[0] == 4
    band = (2100, 6800) if fs == 16000 else (1500, 3400)
    filt = signal.butter(4, band, "bandpass", fs=fs, output="sos")
    y = signal.sosfiltfilt(filt, x, axis=-1)
    w = round(0.00075 * fs)
    energy = np.convolve(np.sum(y * y, axis=0), np.ones(w) / w, mode="same")
    nf = np.array([max(1e-20, np.median(energy[i : i + fs])) for i in range(0, len(energy), fs)])
    pk = signal.find_peaks(
        energy, height=nf[np.arange(len(energy)) // fs] * 10**0.95, distance=round(0.002 * fs)
    )[0]
    pk = pk[(pk >= 0.003 * fs) & (pk + 0.003 * fs <= len(energy))]
    kept, dirs = [], []
    for start in range(0, len(pk), 160):
        values = pk[start : start + 160]
        ok, u = delays(y, fs, values, matrix)
        kept.extend(values[ok])
        dirs.extend(u[ok])
    ids = np.asarray(kept, dtype=int)
    loud = 10 * np.log10(energy[ids] / nf[ids // fs])
    return Peaks(origin + ids / fs, np.array(dirs).reshape(-1, 3), loud)


def sound(paths, info, e):
    rate = int(info["samples_per_s"])
    first = max(0, floor(min(c.t for c in e.calls) - 11))
    last = ceil(max(c.end for c in e.calls) + 11)
    arrays = []
    sizes = []
    for path in sorted(paths):
        assert path.name.split(".")[0] == info["amar"]
        with sf.SoundFile(path) as f:
            assert rate == f.samplerate
            sizes.append(f.frames)
            f.seek(first * rate)
            arrays.append(f.read((last - first) * rate, always_2d=True, dtype="float64").T)
    assert (
        sum(map(len, arrays)) == 4
        and len(set(sizes)) == 1
        and abs(sizes[0] / rate - e.seconds) <= 0.5
    )
    x = np.concatenate(arrays)
    return extract(x, rate, geometry(info), first), first, first + x.shape[1] / rate, rate, sizes[0]


def unit(x):
    return x / np.linalg.norm(x, axis=-1, keepdims=True)


def original(e):
    return unit(np.column_stack([e.raw[k] for k in ("x", "y", "up")]).astype(float))


def match(p, ts, u, ms=2, angle=10):
    """One peak per mark at most. A run's labels are at least 25 ms apart."""
    use = []
    for t, v in zip(ts, u, strict=True):
        ok = (np.abs(p.times - t) <= ms * 0.001) & (p.directions @ v >= cos(radians(angle)))
        ids = np.flatnonzero(ok)
        if len(ids):
            use.append(ids[np.argmin(np.abs(p.times[ids] - t))])
    assert len(use) == len(set(use))
    return len(use)


def neighbors(p, c, center, marks, ori, angle=10, db=9.5):
    """Additional coherent arrivals. Exclude ±8 ms around existing labels of this run."""
    possible = np.flatnonzero(
        (p.levels >= db)
        & (p.directions @ center >= cos(radians(angle)))
        & (p.times >= c.t - 1)
        & (p.times <= c.end + 1)
    )
    keep = []
    for i in possible[np.argsort(-p.levels[possible], kind="stable")]:
        t = p.times[i]
        if np.min(np.abs(t - c.ts)) > 0.008 and all(abs(t - p.times[j]) >= 0.008 for j in keep):
            keep.append(i)
    left = r = inner = known = inner_known = 0
    for i in keep:
        t = p.times[i]
        left += int(t < c.t)
        r += int(t > c.end)
        inside = c.t < t < c.end
        inner += int(inside)
        ok = (np.abs(marks.t - t) <= 0.002) & (ori[marks.ids] @ p.directions[i] >= cos(radians(10)))
        known += int(ok.any())
        inner_known += int(inside and ok.any())
    return left, inner, r, known, inner_known


def check_run(p, c, peers, e, ori, lo, hi):
    vectors = ori[list(c.ids)]
    center = unit(vectors.mean(axis=0))
    n = match(p, c.ts, vectors)
    same = sum((np.abs(p.times - t) <= 0.002).any() for t in c.ts)
    wrong = [
        unit(ori[list(a.ids)].mean(axis=0))
        for a in peers
        if a is not c and a.unit @ c.unit <= cos(radians(20))
    ]
    bad = sum(match(p, c.ts, np.broadcast_to(u, vectors.shape)) for u in wrong)
    nt = ns = 0
    for d in (-10, -5, -2, 2, 5, 10):
        if c.t + d >= lo + 0.005 and c.end + d < hi - 0.005:
            ns += match(p, c.ts + d, vectors)
            nt += c.n
    left, m, r, k, ki = neighbors(p, c, center, e.sample, ori)
    l2, m2, r2, k2, ki2 = neighbors(p, c, center, e.sample, ori, 15, 12)
    return dict(
        marks=c.n,
        timed=same,
        matched=n,
        all_marks=n == c.n,
        most=5 * n >= 4 * c.n,
        onset=match(p, c.ts[:1], vectors[:1]),
        matched3=match(p, c.ts, vectors, ms=3),
        mean=match(p, c.ts, np.broadcast_to(center, vectors.shape)),
        wrong=bad,
        wrong_total=c.n * len(wrong),
        shifted=ns,
        shift_total=nt,
        before=left,
        inside=m,
        after=r,
        both=bool(left and r),
        either=bool(left + r),
        known=k,
        inside_known=ki,
        unknown=left + m + r - k,
        clear=not (left + m + r),
        intact=(left + m + r == 0 and n == c.n),
        extra12=l2 + m2 + r2,
        known12=k2,
        intact12=(l2 + m2 + r2 == 0 and n == c.n),
    )


def analyze(out, paths, s19a, trackfiles, recordings):
    mapping = {
        r["recorder"]: r for r in rows(next(x for x in trackfiles if x.name == "recorders.csv"))
    }
    audio = defaultdict(list)
    for path in recordings:
        audio[path.parent.name, path.name.split(".")[-2]].append(path)
    counts = defaultdict(Counter)
    used = set()
    for e in episodes(paths, s19a):
        if not (e.arm == "near" or e.tracks or (e.symmetric and indicators(e)[1])):
            continue
        used.add(e.key)
        peaks, lo, hi, fs, size = sound(audio[e.key], mapping[e.key[0]], e)
        ori = original(e)
        inspect(out, e, peaks, ori)
        summary = []
        for role, c in zip(ROLES, e.calls, strict=True):
            result = check_run(peaks, c, e.calls, e, ori, lo, hi)
            summary.append(result)
            out.put(
                "floor_sound",
                "deployment recording arm start role rate " + " ".join(result),
                *e.anchor,
                role,
                fs,
                *result.values(),
            )
        cases = {
            k: sum(r[k] for r in summary)
            for k in ["marks", "matched", "all_marks", "either", "clear", "intact", "intact12"]
        }
        out.put(
            "floor_signal",
            "deployment recording arm start rate frames from_s through_s peaks " + " ".join(cases),
            *e.anchor,
            fs,
            size,
            lo,
            hi,
            len(peaks.times),
            *cases.values(),
        )
        for label in ["all", e.arm, e.arm + "_" + str(fs)]:
            v = counts[label]
            v["sequences"] += 1
            v["runs"] += 4
            for key in ["all_marks", "clear", "intact", "intact12"]:
                v[key + "_four"] += int(cases[key] == 4)
            for record in summary:
                v.update(record)
    assert used == set(audio) and len(used) == 26
    for label, v in counts.items():
        out.put("floor_signals", "subset " + " ".join(v), label, *v.values())
