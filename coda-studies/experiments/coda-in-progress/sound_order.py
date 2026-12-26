"""Can one sensor sort a held-out pair of marks in an overlap? No audio exported."""

from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import sys
from typing import NamedTuple

import numpy as np
from scipy.signal import butter, resample_poly, sosfiltfilt
import soundfile as sf

from aperture import centers, pulses
from archive import files, sheets
from pending import S, write
from reversal import load, observations
from stereo import bank

PASS = butter(4, [2500, 20500], btype="bandpass", fs=50000, output="sos")
TAPER = np.ones(80)
TAPER[:12], TAPER[-12:] = np.hanning(24).reshape(2, 12)
BINS = slice(13, 113)
WIDTHS = (30, 75)
GUARDS = (0, 9, 12)


class Trial(NamedTuple):
    source: str
    C: int
    k: int
    B: int
    j: int

    # k and j are the actual target ordinals here. k == 0 for single B5.
    @property
    def sensors(self):
        return 6 if self.source.startswith("NOAA") else (1 if self.source == "May" else 2)


def tests(out):
    pacific = []
    for r in load(out / "reversal_sensors.tsv"):
        pacific.append(
            Trial("NOAA", int(r["recipient"]), int(r["k"]) + 1, int(r["cue"]), int(r["j"]))
        )
    yield from pacific
    for b in (430, 431):
        if Trial("NOAA", 429, 2, b, 1) not in pacific:
            yield Trial("NOAA_extra", 429, 2, b, 1)
    for r in load(out / "stereo.tsv"):
        yield Trial(
            r["panel"], int(r["C"]), int(r["k"]) + 1, int(r["B"]), 2 if r["panel"] == "news" else 1
        )
    for r in load(out / "inside_audio.tsv"):
        if r["internal"] == "0":
            yield Trial("interior", int(r["C"]), int(r["k"]) + 1, int(r["B"]), int(r["j"]) + 1)
    for r in load(out / "transfer_cases.tsv"):
        if r["panel"] == "core_wearer":
            yield Trial("May", int(r["C"]), int(r["k"]) + 1, int(r["B"]), 1)
    yield Trial("late", 23, 0, 22, 5)


def separation(pos):
    d = {}
    for tags in pos.values():
        seq = sorted(tags)
        for i, (v, k) in enumerate(seq):
            d[k] = min(
                [abs(v - seq[p][0]) for p in (i - 1, i + 1) if 0 <= p < len(seq)],
                default=float("inf"),
            )
    return d


def recordings(root, out, tests):
    paths = {p.stem: p for p in files(root, "HICEAS")}
    _, runs, settings, _ = observations(root, out)
    pts = centers(out, runs, settings)
    pos = defaultdict(list)
    for (i, j), arr in pts.items():
        for h, t in enumerate(arr):
            pos[runs[i].name, h].append((int(t), (i, j, h)))
    d = separation(pos)
    for (i, j), loc, raw in pulses(paths, runs, pts):
        for h, t in enumerate(loc):
            key = i, j, h
            yield key, d[key] / 500, 500000, raw[:, h], t

    keep = {i for t in tests if t.sensors == 2 for i in (t.C, t.B)}
    seq, waves, _ = bank(root)
    for x in seq:
        pos2 = pos["tag", x.scene[1]]
        for k, t in enumerate(x.marks, 1):
            pos2.append((t, (x.line, k)))
    d = separation(pos)
    for x in seq:
        if x.line not in keep:
            continue
        raw = waves[x.line].astype(float) / 32768
        for k, t in enumerate(x.marks, 1):
            center = round((t - x.start + S // 2) * 120000 / S)
            for h in range(2):
                yield (x.line, k, h), d[x.line, k] * 1000 / S, 120000, raw[:, h], center
    keep = {i for t in tests if t.source == "May" for i in (t.C, t.B)}
    for info, seq, _ in sheets(root, "S04"):
        if not any(x.line in keep for x in seq):
            continue
        raw, fs = sf.read(root / "S04" / (info["name"] + ".flac"))
        assert fs == 60000
        d = separation({"may": [(t, (x.line, k)) for x in seq for k, t in enumerate(x.marks, 1)]})
        for x in seq:
            if x.line not in keep:
                continue
            for k, t in enumerate(x.marks, 1):
                yield (x.line, k, 0), d[x.line, k] * 1000 / S, fs, raw, round(t * fs / S)


def describe(y, radius):
    center = 1000 - radius + np.argmax(abs(y[1000 - radius : 1001 + radius]))
    if not abs(y[center]):
        return None
    samples = y[center - 20 : center + 400] / abs(y[center])
    energy = np.correlate(samples, samples[:80] * TAPER, mode="valid")
    spectrum = abs(np.fft.rfft(samples[8:72] * np.hanning(64), 256)) ** 2
    if energy[0] <= 0 or spectrum.sum() <= 0:
        return None
    return energy[80:340] / energy[0], spectrum[BINS] / spectrum.sum()


def features(root, out, tests):
    meta = {}
    by = {}
    for key, room, fs, raw, at in recordings(root, out, tests):
        assert key not in meta
        if at < fs // 50 or at + fs // 50 > len(raw):
            continue
        clipped = int(max(abs(raw[at - fs // 500 : at + 9 * fs // 1000])) >= 0.999)
        meta[key] = room, clipped
        y = sosfiltfilt(PASS, resample_poly(raw[at - fs // 50 : at + fs // 50], 50000, fs))
        for width in WIDTHS:
            sig = describe(y, width)
            if sig is not None:
                by[width, key] = sig
    return by, meta


def unit(y):
    u = y - y.mean()
    n = np.linalg.norm(u)
    if n == 0:
        raise ValueError("constant vector")
    return u / n


def average(samples):
    raw, tone = np.mean([x for x, _ in samples], axis=0), np.mean([y for _, y in samples], axis=0)
    return raw, unit(np.log(tone + 0.0001))


def loss(target, ref):
    a, b = target
    v, w = ref
    pulse = max(
        float(unit(a[max(0, d) : 260 + min(0, d)]) @ unit(v[max(0, -d) : 260 - max(0, d)]))
        for d in range(-2, 3)
    )
    return np.array([pulse, float(b @ w)])


def evaluate(tests, meta, by, width, guard):
    rows = defaultdict(list)
    for (w, k), sig in by.items():
        room, saturated = meta[k]
        if w == width and (not guard or not saturated and room >= guard):
            rows[k[0], k[2]].append(k)

    @lru_cache(maxsize=2048)
    def vector(keys):
        return average([by[width, x] for x in keys])

    @lru_cache(maxsize=20000)
    def similarity(q, keys):
        return loss(vector((q,)), vector(keys))

    columns = (
        "pulse_C",
        "tone_C",
        "pulse_B",
        "tone_B",
        "C_margin",
        "B_margin",
        "joint",
        "both",
        "pulse_both",
        "tone_both",
        "least",
        "least_joint",
    )
    for test in tests:
        for h in range(test.sensors):
            a = (test.C, test.k, h)
            b = (test.B, test.j, h)
            x = rows[test.C, h]
            y = rows[test.B, h]
            c = tuple(z for z in x if z != a)
            d = tuple(z for z in y if z != b)
            room = [meta.get(key, (None, None)) for key in (a, b)]
            info = dict(
                **test._asdict(),
                width=width,
                guard=guard,
                phone=h,
                nC=len(c),
                nB=len(d),
                room_C=room[0][0],
                room_B=room[1][0],
                clipped_C=room[0][1],
                clipped_B=room[1][1],
            )
            missing = dict.fromkeys(columns, None)
            if (test.k and a not in x) or b not in y:
                yield dict(**info, status="target", **missing)
                continue
            if min(len(c), len(d)) < 2:
                yield dict(**info, status="few", **missing)
                continue

            def compute(drop):
                u = tuple(z for z in c if z != drop)
                v = tuple(z for z in d if z != drop)
                diffs = [similarity(b, v) - similarity(b, u)]
                if test.k:
                    diffs.append(similarity(a, u) - similarity(a, v))
                margins = np.stack(diffs) @ np.array([1 / 0.28, 1 / 0.08])
                return diffs, margins

            try:
                points, w = compute(None)
                loo = [compute(j)[1] for j in c + d]
            except ValueError:
                yield dict(**info, status="flat", **missing)
                continue
            p, q = points[1] if test.k else (None, None)
            yield dict(
                **info,
                status="ok",
                pulse_C=p,
                tone_C=q,
                pulse_B=points[0][0],
                tone_B=points[0][1],
                C_margin=w[1] if test.k else None,
                B_margin=w[0],
                joint=w.sum(),
                both=int(min(w) > 0),
                pulse_both=int(all(i[0] > 0 for i in points)),
                tone_both=int(all(i[1] > 0 for i in points)),
                least=float(np.min(loo)),
                least_joint=float(np.min(np.sum(loo, axis=1))),
            )


def summarize(records):
    by = defaultdict(lambda: defaultdict(list))
    for r in records:
        by[r["source"], r["width"], r["guard"]][r["C"], r["k"], r["B"], r["j"]].append(r)
    for (src, w, g), groups in sorted(by.items()):
        complete = [rows for rows in groups.values() if all(r["status"] == "ok" for r in rows)]

        def every(col):
            return sum(all(z[col] > 0 for z in rows) for rows in complete)

        first = [r[0] for r in groups.values() if r[0]["status"] == "ok"]
        yield dict(
            source=src,
            width=w,
            guard=g,
            total=len(groups),
            first_available=len(first),
            first_agree=sum(r["both"] for r in first),
            complete=len(complete),
            agree=every("both"),
            joint=every("joint"),
            pulse=every("pulse_both"),
            tone=every("tone_both"),
            robust=sum(all(r["least"] > 0 and r["both"] for r in rows) for rows in complete),
            robust_joint=sum(
                all(r["least_joint"] > 0 and r["joint"] > 0 for r in rows) for rows in complete
            ),
        )


def run(root, out):
    trials = list(tests(out))
    assert len(set(trials)) == len(trials)
    by, meta = features(root, out, trials)
    records = [r for width in WIDTHS for g in GUARDS for r in evaluate(trials, meta, by, width, g)]
    write(out, "sound_order", records)
    write(out, "sound_order_counts", summarize(records))
    print(len(trials), "assignment checks", len(records), "sensor comparisons")


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
