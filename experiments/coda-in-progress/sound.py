"""Mono recording checks on the May calls. No audio written."""

import argparse
from collections import Counter
from pathlib import Path
import random
from statistics import median
from typing import NamedTuple

import numpy as np
from scipy.signal import butter, sosfiltfilt, hilbert
import soundfile as sf

from archive import sheets, scene_set
from pending import MS, S, panel, write

FS = 60000
BANDS = {"wide": (2000, 25000), "tight": (5000, 22000)}
TAPER = np.ones(720)
TAPER[:60] = np.hanning(120)[:60]
TAPER[-60:] = TAPER[:60][::-1]
FREQ = np.fft.rfftfreq(1024, 1 / FS)
INDEX = np.floor(FREQ / 1000).astype(int)


class Hit(NamedTuple):
    i: int
    status: str
    amp: float
    spec: np.ndarray | None = None
    acf: np.ndarray | None = None


def coeff(method):
    return butter(4, BANDS[method], btype="bandpass", fs=FS, output="sos")


def sample(t):
    return round(t * FS / S)


def unit(x):
    return x / max(1e-14, float(np.linalg.norm(x)))


def features(snippet):
    p = abs(np.fft.rfft(snippet * TAPER, 1024)) ** 2
    bins = np.bincount(INDEX, weights=p)[2:25]
    log = np.log(bins + max(1e-30, bins.sum() * 1e-10))
    env = np.abs(hilbert(snippet))
    ac = np.fft.irfft(abs(np.fft.rfft(env - env.mean(), 1440)) ** 2)
    return unit(log - log.mean()), ac[120:241] / max(1e-30, ac[0])


def assess(raw, y, j, floor, measure=True):
    amp = abs(y[j])
    if j < 120 or j + 600 > len(y):
        return Hit(j, "edge", amp)
    if amp <= 10 * floor:
        return Hit(j, "weak", amp)
    if np.max(abs(raw[j - 30 : j + 31])) >= 0.999:
        return Hit(j, "clip", amp)
    if not measure:
        return Hit(j, "ok", amp)
    return Hit(j, "ok", amp, *features(y[j - 120 : j + 600]))


def find(raw, y, k, w, floor, measure=False):
    if k < 720 or k + 720 >= len(raw):
        return Hit(k, "edge", 0.0)
    j = k - w + int(abs(y[k - w : k + w + 1]).argmax())
    return assess(raw, y, j, floor, measure)


def template(marks):
    ss = [m.spec for m in marks if m.spec is not None]
    return unit(np.mean(ss, axis=0)) if len(ss) >= 2 else None


def pulse(marks):
    vals = [m.acf for m in marks if m.acf is not None]
    if not vals:
        return None
    return (np.mean(vals, axis=0).argmax() + 120) / 60.0


def margin(mark, a, b):
    if mark and mark.spec is not None and a is not None and b is not None:
        return float(mark.spec @ (a - b))


def window(x, seq):
    # Times exactly on the two boundaries are included.
    d = x.marks[1] - x.start
    base = x.marks[1] * 5
    i = -(-((base + 2 * d) * FS) // (5 * S))
    j = (base + 3 * d) * FS // (5 * S)
    z = np.arange(i, j + 1)
    actual = []
    for c in seq:
        for t in c.marks:
            q = sample(t)
            if i <= q <= j:
                actual.append(q)
            if i - 900 <= q <= j + 900:
                z = z[abs(z - q) > 900]
    return i, j, z, len(actual)


def pick(raw, y, locations, floor):
    if not len(locations):
        return None
    return assess(raw, y, locations[abs(y[locations]).argmax()], floor)


def recover(x, seq, a, b, raw, sos, floor, center, unmodified):
    i, j, z, _ = window(x, seq)
    start, stop = max(0, i - 3000), min(len(raw), j + 3001)
    original = raw[start:stop]
    click = raw[center - 120 : center + 600] * TAPER
    rng = random.Random(25122599 + x.line)
    zset = set(z)
    totals = []
    for scale in (1.0, 0.5, 0.25, 0.1):
        detected = visible = sham = correct = 0
        for _ in range(200):
            t = rng.randint(i, j)
            k = t - start
            data = original.copy()
            data[k - 120 : k + 600] += scale * click
            np.clip(data, -1, 1, out=data)
            v = pick(data, sosfiltfilt(sos, data), z - start, floor)
            visible += int(t in zset)
            if v is not None and v.status == "ok" and abs(v.i - k) <= 120:
                detected += 1
                correct += int((margin(v, a, b) or 0) > 0)
            if unmodified and abs(unmodified.i - t) <= 120 and (margin(unmodified, a, b) or 0) > 0:
                sham += 1
        totals.append(
            dict(
                C=x.line,
                scale=scale,
                n=200,
                visible=visible,
                detected=detected,
                assigned=correct,
                sham=sham if scale == 1.0 else None,
            )
        )
    return totals


def measure_file(seq, raw, method):
    sos = coeff(method)
    y = sosfiltfilt(sos, raw)
    floor = float(np.median(abs(y)))
    w = 120 if method == "wide" else 60
    total = Counter()
    decoys = Counter()
    hits = {}
    for c in seq:
        others = [t for z in seq if c.line != z.line for t in z.marks]
        marks = []
        for t in c.marks:
            k = sample(t)
            gap = min((abs(x - t) for x in others), default=100 * S)
            near = gap <= 15 * MS
            m = find(raw, y, k, w, floor, True)
            total[m.status] += 1
            if gap <= 3 * MS:
                total["near3"] += 1
            if near:
                total["near15"] += 1
                m = m._replace(spec=None, acf=None)
            marks.append(m)
            for d in (-47, -31, 31, 47):
                decoys[find(raw, y, k + 60 * d, w, floor).status] += 1
        hits[c.line] = marks
    stats = dict(
        method=method,
        file=seq[0].tag,
        n=sum(len(c.marks) for c in seq),
        **{k: total[k] for k in ("ok", "weak", "clip", "edge", "near3", "near15")},
        decoy=sum(decoys.values()),
        decoy_ok=decoys["ok"],
        decoy_edge=decoys["edge"],
    )
    return stats, hits, y, floor


def examine(p, hits, seq, raw, y, floor, method):
    k = p.k
    c, b = hits[p.c.line], hits[p.b.line]
    cc, bb = template(c[:k]), template(b[1:])
    nxt = c[k] if k < len(c) else None
    at = (nxt.i - b[0].i) / 60.0 if nxt else None
    record = dict(
        file=p.c.tag,
        method=method,
        C=p.c.line,
        B=p.b.line,
        k=p.k,
        matched=int(bool(p.controls)),
        C_prefix_ok=sum(z.spec is not None for z in c[:k]),
        B_later_ok=sum(z.spec is not None for z in b[1:]),
        C_next=nxt.status if nxt else "absent",
        B1=b[0].status,
        Ck=c[k - 1].status,
        C_margin=margin(nxt, cc, bb),
        B_margin=margin(b[0], bb, cc),
        C_ipi=pulse(c),
        B_ipi=pulse(b),
        peak_wait=at,
        mark_wait=(p.c.marks[k] - p.b.start) / MS if nxt else None,
        assigned=None,
        search_ms=None,
        status=None,
        relative=None,
        preference=None,
    )
    replay = []
    if k == 2:
        i, j, z, m = window(p.c, seq)
        candidate = pick(raw, y, z, floor)
        record.update(
            assigned=m, search_ms=len(z) / 60.0, status=candidate.status if candidate else "masked"
        )
        if candidate:
            record.update(
                relative=candidate.amp / median([v.amp for v in c[:k]]),
                preference=margin(candidate, cc, bb),
            )
        if p.c.line in (70018, 110062) and method == "wide":
            replay = recover(p.c, seq, cc, bb, raw, coeff(method), floor, c[1].i, candidate)
    return record, replay


def run(root, out):
    info, checks, controls = [], [], []
    for sheet, seq, bounds in sheets(root, "S04"):
        name = sheet["name"]
        raw, fs = sf.read(root / "S04" / (name + ".flac"))
        assert fs == FS
        by, mask = scene_set({name: (seq, bounds)}, False)
        eligible = list(panel(by, mask)) if sheet["panel"] == "core" else []
        for method in BANDS:
            stats, hits, y, floor = measure_file(seq, raw, method)
            info.append(stats)
            for p in eligible:
                record, trials = examine(p, hits, seq, raw, y, floor, method)
                checks.append(record)
                controls.extend(trials)
            del y
        print(name, len(eligible), flush=True)
    write(out, "sound_files", info)
    write(out, "sound_checks", checks)
    write(out, "recovery", controls)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
