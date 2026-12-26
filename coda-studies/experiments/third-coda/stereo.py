"""S07 stereo directions. Based on @egbred's #914 with independent computation."""

import importlib.util
from collections import Counter
from itertools import pairwise
from statistics import median

import numpy as np
import soundfile as sf
from scipy.signal import butter, sosfiltfilt

from records import HERE, MS, S, rows
from windows import past_form

FS = 120000


def clip_map(tl, paths, path):
    track = sorted((x for x in tl.calls if x.line <= 219), key=lambda x: x.line)
    order = {rec: i for i, rec in enumerate(dict.fromkeys(x.scene[1] for x in track))}
    track.sort(key=lambda x: (order[x.scene[1]], x.who, x.line))
    pairs = dict(zip(track, sorted(paths), strict=True))
    dur = {i: float(r["Duration"]) for i, r in enumerate(rows(path), 2) if i <= 219}
    assert sorted(int(p.stem) for p in paths) == [i for i in range(1204, 1423) if i != 1390]
    spans = {}
    for x, p in pairs.items():
        f = sf.info(p)
        assert (
            f.samplerate == FS and f.channels == 2 and abs(f.frames - (dur[x.line] + 1) * FS) <= 2.5
        )
        spans[x] = (x.t - S // 2, x.t - S // 2 + round(f.frames * S / FS))
    return pairs, spans


def covered_length(spans, lo, hi):
    covered = 0
    for start, stop in sorted(spans):
        covered += max(0, min(stop, hi) - max(lo, start))
        lo = max(lo, stop)
    return covered


def gap(spans, lo, hi):
    return (hi - lo - covered_length(spans, lo, hi)) / S


def checked_lag(x, z, d):
    def compare(i):
        a, b = x[max(0, i) :], z[max(0, -i) :]
        n = min(len(a), len(b))
        return np.abs(a[:n].astype(float) - b[:n]) if n else None

    tests = [(delta, compare(d + delta)) for delta in range(-24, 25)]
    delta, diff = min(((k, v) for k, v in tests if v is not None), key=lambda kv: kv[1].mean())
    return delta, len(diff), float((diff == 0).mean()), int(diff.max())


def delay(win):
    # Evaluate the real trigonometric interpolant only at the tested lags.
    x, y = win.T * np.hanning(120)
    lags = np.arange(-153, 154) / 32
    z = np.fft.rfft(y, 240) * np.fft.rfft(x, 240).conj()
    z[1:] *= 2  # includes Nyquist of the short transform, like #914's zero-padding
    curve = (PHASE @ z).real / (240 * np.linalg.norm(x) * np.linalg.norm(y))
    j = curve.argmax()
    if j in (0, len(lags) - 1) or curve[j] < 0.7:
        return None
    return float(lags[j] * 1e6 / FS)


PHASE = np.exp((2j * np.pi / (32 * 240)) * np.outer(np.arange(-153, 154), np.arange(121)))


def listen(raw, x, others, alternative=False, veto=True):
    sos = butter(
        4, [5000, 35000] if alternative else [2000, 45000], btype="bandpass", fs=FS, output="sos"
    )
    yy = sosfiltfilt(sos, raw, axis=0)
    floor = np.median(abs(yy), axis=0)
    width = 120 if alternative else 240

    def measure(t):
        k = round((t - x.t + S // 2) * FS / S)
        if k < 1440 or k + 1441 > len(raw):
            return None
        if veto and any(t - 3 * MS <= z < t + 3 * MS for z in others):
            return None
        j = k - width + np.abs(yy[k - width : k + width + 1]).sum(axis=1).argmax()
        if np.max(abs(raw[j - 60 : j + 61])) >= 0.999:
            return None
        if np.any(np.max(abs(yy[j - 3 : j + 4]), axis=0) <= 10 * floor):
            return None
        return delay(yy[j - 60 : j + 60])

    return [measure(t) for t in x.clicks]


def center(vals):
    v = [x for x in vals if x is not None]
    if len(v) >= 3:
        return median(v)


def original(table, folder):
    p = HERE.parent / "stereo_caller_label.py"
    spec = importlib.util.spec_from_file_location("stereo_ref", p)
    ref = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ref)
    codas = ref.load_rows(table)
    per = {}
    ref.measure(codas, folder, Counter(), per)
    return per


def analyze(out, paths, table, tags, pools, answers):
    tl = tags["061b"]
    files, spans = clip_map(tl, paths, table)
    earlier = original(table, paths[0].parent)
    subset = set(range(169, 177))
    for role, ws in pools.items():
        for w in ws:
            if w.a not in files or w.b not in files:
                continue
            c = answers[w].c
            nearby = [v for x, v in spans.items() if x.scene[1] == w.a.scene[1]]
            p = past_form(tl, w.a, w.who, 30)
            subset.update(x.line for x in (p, w.a, w.b, c) if x)
            out.put(
                "audio_windows",
                "role kind prior A B C exposure_gap_s history_plus_gap_s",
                role,
                w.kind,
                p.line if p else None,
                w.a.line,
                w.b.line,
                c.line if c else None,
                gap(nearby, w.a.t, w.stop),
                gap(nearby, w.a.t - 30 * S, w.stop + 4 * S),
            )
    if not out.by["audio_windows"]:
        raise ValueError("No matching windows")
    pool = [x for x in tl.calls if 169 <= x.line <= 176]
    for x, y in pairwise(pool):
        if spans[x][1] <= spans[y][0]:
            continue
        a, b = (sf.read(files[z], dtype="int32")[0] for z in (x, y))
        out.put(
            "align",
            "earlier later frame_correction frames exact_fraction worst_diff_int32",
            x.line,
            y.line,
            *checked_lag(a, b, round((y.t - x.t) * FS / S)),
        )
    n = passed = count_ok = delay_ok = 0
    for x, file in files.items():
        raw = sf.read(file, always_2d=True)[0]
        nearby = tl.segment(x.t - tl.longest - 3 * MS, x.end + 3 * MS)
        other = [t for y in nearby if y != x for t in y.clicks]
        vals = listen(raw, x, other)
        v = [d for d in vals if d is not None]
        n += len(v)
        passed += len(v) >= 3
        prev = earlier[x.line]
        count_ok += len(prev) == len(v)
        d, d0 = center(v), center(prev)
        delay_ok += d == d0 or (
            d is not None and d0 is not None and abs(d - d0) <= 1e6 / (FS * 32) + 1e-10
        )
        if x.line not in subset:
            continue
        alt = listen(raw, x, other, True)
        segs = {"all": slice(None)}
        if x.line in (175, 176):
            segs.update(first=slice(None, 5), second=slice(5, None))
        for name, part in segs.items():
            ds = [z for z in vals[part] if z is not None]
            peak = center(ds)
            mad = median(abs(z - peak) for z in ds) if peak is not None else None
            out.put(
                "bearings",
                "line clip section n usable delay_us MAD_us alt_usable alt_delay_us",
                x.line,
                file.stem,
                name,
                len(vals[part]),
                len(ds),
                peak,
                mad,
                sum(y is not None for y in alt[part]),
                center(alt[part]),
            )
        if x.line in (174, 175):
            i = {174: 4, 175: 0}[x.line]
            out.put(
                "collision",
                "line index vetoed unmasked_us alt_us",
                x.line,
                i + 1,
                vals[i] is None,
                listen(raw, x, other, veto=False)[i],
                listen(raw, x, other, True, False)[i],
            )
    out.put(
        "stereo",
        "clips usable_marks usable_calls count_same median_agreement",
        len(files),
        n,
        passed,
        count_ok,
        delay_ok,
    )
