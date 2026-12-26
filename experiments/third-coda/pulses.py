"""Calibration of directional interference and a possible masked mark on S07."""

from dataclasses import dataclass
from itertools import combinations, product
from statistics import median

import numpy as np
import soundfile as sf
from numpy.lib.stride_tricks import sliding_window_view
from scipy.signal import butter, hilbert, sosfiltfilt

from records import MS, S
from reports import avg
from stereo import FS, center, clip_map, listen


@dataclass
class Pulse:
    i: int
    wave: np.ndarray
    periodic: np.ndarray
    clear: bool


def trains(tl, files):
    sos = butter(4, [2000, 45000], btype="bandpass", fs=FS, output="sos")
    for x, path in files.items():
        raw = sf.read(path)[0]
        y = sosfiltfilt(sos, raw, axis=0)
        others = [
            t
            for z in tl.segment(x.t - tl.longest - 12 * MS, x.end + 12 * MS)
            if z != x
            for t in z.clicks
        ]
        ds = listen(raw, x, others)
        if not (x.focal or 169 <= x.line <= 187):
            continue

        def pulse(i):
            t = x.clicks[i]
            k = round((t - x.t + S // 2) * FS / S)
            j = k - 240 + np.abs(y[k - 240 : k + 241]).sum(axis=1).argmax()
            # Envelope periodicity adapted from #2524. Both channels are checked.
            env = abs(hilbert(y[k - 240 : k + 1200], axis=0))
            ac = []
            for e in env.T:
                z = e - np.convolve(e, np.ones(301) / 301, mode="same")
                r = np.correlate(z, z, "full")[len(z) - 1 :]
                ac.append(r[240:540] / r[0])
            return Pulse(
                i + 1, y[j - 360 : j + 360], np.array(ac), all(abs(t - u) > 12 * MS for u in others)
            )

        ok = [pulse(i) for i, d in enumerate(ds) if d is not None]
        target = None
        if x.line == 174:
            assert listen(raw, x, others, veto=False)[4] is not None and ds[4] is None
            target = pulse(4)
        yield x, center(ds), ok, target


def ipi(out, x, label, seq):
    if len(seq) < 3:
        return
    stack = np.array([p.periodic for p in seq])
    coeff = stack.mean(axis=0)
    d, other = (coeff.argmax(axis=1) + 240) / 120
    hold = ((stack.sum(axis=0) - stack)[:, 0, :].argmax(axis=1) + 240) / 120
    stable = np.max(abs(np.r_[other, hold] - d)) <= 0.1 + 1e-12 and coeff.max(axis=1).min() >= 0.1
    out.put(
        "pulses",
        "line part n table_row_ms ch1_ms ch2_ms r1 r2 omit_min_ms omit_max_ms stable",
        x.line,
        label,
        len(seq),
        x.ipi,
        d,
        other,
        *coeff.max(axis=1),
        min(hold),
        max(hold),
        bool(stable),
    )


def cos(a, b):
    v = a.wave[330:450].ravel()
    z = sliding_window_view(b.wave[318:462].ravel(), 240)[::2]
    return np.max((z @ v) / (np.linalg.norm(z, axis=1) * np.linalg.norm(v)))


def compare(out, examples):
    def sections(i):
        marks = examples[i]
        if i in (175, 176):
            return {f"{i}a": [p for p in marks if p.i <= 5], f"{i}b": [p for p in marks if p.i > 5]}
        return {str(i): marks}

    for i, j in [(i, i + 1) for i in range(169, 176)] + [
        (169, 171),
        (170, 172),
        (171, 175),
        (172, 175),
    ]:
        for a, v in sections(i).items():
            for b, w in sections(j).items():
                if min(len(v), len(w)) >= 2:
                    out.put(
                        "waveform",
                        "first second n_first n_second within_first between within_second",
                        a,
                        b,
                        len(v),
                        len(w),
                        median(cos(x, y) for x, y in combinations(v, 2)),
                        median(cos(x, y) for x, y in product(v, w)),
                        median(cos(x, y) for x, y in combinations(w, 2)),
                    )


def rms(wave):
    return float(np.mean(wave[180:420] ** 2) ** 0.5)


def clip(x, shift=0):
    return x.wave[60 - shift : 660 - shift]


def fit(training, channel, subtract):
    if not subtract:
        return np.zeros(17)
    xx = np.vstack([sliding_window_view(clip(p)[:, channel], 17)[172:412] for p in training])
    yy = np.concatenate([clip(p)[180:420, 1 - channel] for p in training])
    gram = xx.T @ xx
    return np.linalg.solve(gram + 0.001 * np.eye(17) * gram.diagonal().mean(), xx.T @ yy)


def stats(ref, training, library, channel, subtract, plant):
    coef = fit(training, channel, subtract)

    def residual(wave):
        return wave[8:-8, 1 - channel] - sliding_window_view(wave[:, channel], 17) @ coef

    # Residual starts at sample 8. Template starts at (300-30)-8.
    def unit(p):
        z = residual(clip(p))[262:382]
        return z / np.linalg.norm(z)

    patterns = np.array([unit(p) for p in library])

    def score(w, omit=-1):
        m = sliding_window_view(residual(w), 120)[142:383] @ patterns.T
        if omit >= 0:
            m[:, omit] = 0
        return float(np.max(abs(m)) / (np.sqrt(120) * rms(w)))

    w = clip(ref)
    samples = {}
    if plant:
        for mult in [0.5, 1, 2]:
            samples[mult] = [
                (score(w + clip(p, lag) * mult, j), rms(clip(p)) * mult / rms(w))
                for j, p in enumerate(library)
                for lag in (-30, -12, 0, 12, 30)
            ]
    return score(w), samples


def conceal(out, controls, audited, library):
    for ch, sub in product((0, 1), (True, False)):
        calibrate = []
        checks = []
        for i, (ref, train) in sorted(controls.items()):
            val, plants = stats(ref, train, library, ch, sub, i % 2 == 1)
            if i % 2 == 0:
                calibrate.append(val)
            else:
                checks.append((val, plants))
        actual, injected = stats(*audited, library, ch, sub, True)
        cut = float(np.quantile(calibrate, 0.95, method="higher")) if calibrate else None
        fp = sum(x > cut for x, _ in checks) if cut is not None else None
        rank = sum(x >= actual for x, _ in checks)
        good = min(len(calibrate), len(checks)) >= 20 and fp / len(checks) <= 0.1
        out.put(
            "concealed",
            "predictor subtract n_cal n_check threshold false_hits target checks_ge_target decision",
            ch + 1,
            sub,
            len(calibrate),
            len(checks),
            cut,
            fp,
            actual,
            rank,
            ("hit" if actual > cut else "miss") if good else "abstain",
        )
        if cut is None:
            continue
        for kind, pool in [("control", [s for x, s in checks]), ("target", [injected])]:
            for mult in [0.5, 1, 2]:
                results = [r for plants in pool for r in plants[mult]]
                out.put(
                    "planted",
                    "predictor subtract carrier scale carriers mixes median_RMS_ratio hits fraction",
                    ch + 1,
                    sub,
                    kind,
                    mult,
                    len(pool),
                    len(results),
                    median(q for z, q in results) if results else None,
                    sum(z > cut for z, q in results),
                    avg(z > cut for z, q in results),
                )


def analyze(out, paths, table, tags):
    tl = tags["061b"]
    files, _ = clip_map(tl, paths, table)
    examples = {}
    controls = {}
    for x, d, ok, target in trains(tl, files):
        if 169 <= x.line <= 187:
            examples[x.line] = ok
            ipi(out, x, "all", ok)
            if x.line in (175, 176):
                ipi(out, x, "first", [p for p in ok if p.i <= 5])
                ipi(out, x, "second", [p for p in ok if p.i > 5])
        clean = [p for p in ok if p.clear]
        if x.line == 174:
            assert target and len(clean) >= 3
            audited = (target, clean)
        if (
            x.focal
            and not 169 <= x.line <= 176
            and len(clean) >= 4
            and d is not None
            and abs(d - 1.04) <= 3
        ):
            controls[x.line] = (clean[0], clean[1:])
    compare(out, examples)
    library = [p for p in examples[175] if 2 <= p.i <= 5]
    assert len(library) == 4
    conceal(out, controls, audited, library)
