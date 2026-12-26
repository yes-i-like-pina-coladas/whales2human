"""Leave decisive clicks out of direction estimates and time both crops on one clock."""

import argparse
from collections import Counter
import csv
from fractions import Fraction
from pathlib import Path
from statistics import median
from typing import NamedTuple

import numpy as np

from clock import LATENCIES, lead, extra
from context import pressure, level
from flags import contact
from news import select, history
from pending import MS, S, read, panel, scenes, wear, write
from stereo import bank, FS


class Measurement(NamedTuple):
    sample: int
    reason: str
    lag: float
    changed: bool


def frame(t):
    return round(Fraction(t * FS, S))


def delays(snippet):
    a, b = snippet.T * np.hanning(120)
    den = np.linalg.norm(a) * np.linalg.norm(b)
    if not den:
        return None, False
    spectrum = np.fft.rfft(b, 240) * np.fft.rfft(a, 240).conj()

    def pick():
        v = np.fft.irfft(spectrum, n=7680) * 32 / den
        w = np.r_[v[-153:], v[:154]]
        i = int(w.argmax())
        return i - 153, w[i]

    signal, quality = pick()
    spectrum[-1] *= 0.5
    changed = signal != pick()[0]
    return (signal * 1e6 / (FS * 32) if abs(signal) < 153 and quality >= 0.7 else None), changed


def detect(raw, j, near, early):
    k = j - 1440
    data = raw[k : j + 1200].astype(float)
    if len(data) != 2640:
        raise ValueError("incomplete own crop")
    y = data - data.mean(axis=0)
    z = abs(y).sum(axis=1)
    lo, hi = 1200, 1681
    i = lo + int(z[lo:hi].argmax())
    half = z[i] / 2
    if early:
        left = np.flatnonzero(
            (z[lo:hi] >= half) & (z[lo:hi] > z[lo - 1 : hi - 1]) & (z[lo:hi] >= z[lo + 1 : hi + 1])
        )
        if len(left):
            i = lo + int(left[0])
    sig = y[i - 60 : i + 60]
    lag, changed = delays(sig)
    reason = "ok"
    if near:
        reason = "near"
    elif early and z[240:1200].max() >= half:
        reason = "earlier"
    elif abs(data[i - 60 : i + 60]).max() >= 32767:
        reason = "clip"
    elif np.any(abs(sig).max(axis=0) < 10 * np.median(abs(y), axis=0)):
        reason = "weak"
    elif lag is None:
        reason = "correlation"
    return Measurement(k + i, reason, lag if reason == "ok" else None, changed)


def split(values, h):
    if len(values) < 2 * h or any(q.lag is None for q in values[: 2 * h]):
        return None
    d = median(v.lag for v in values[:h]) - median(v.lag for v in values[h : 2 * h])
    return int(np.sign(d)) if abs(d) > 4 else 0


def assign(c, b, k, j, interior=False):
    c_test, b_test = [k - 1, k], [j - 1, j] if interior else list(range(j + 1))
    checks = [(c[i], 1) for i in c_test if i < len(c)] + [(b[i], -1) for i in b_test if i < len(b)]
    held = [v.reason for v, _ in checks if v.reason != "ok"]
    if len(checks) < len(c_test) + len(b_test):
        held.append("absent")
    c_ref = [v.lag for i, v in enumerate(c) if i not in c_test and v.lag is not None]
    b_ref = [v.lag for i, v in enumerate(b) if i not in b_test and v.lag is not None]
    m = min(len(c_ref), len(b_ref))
    diff = median(c_ref) - median(b_ref) if m else None
    if m < 2:
        held.append("few")
    elif abs(diff) <= 4:
        held.append("close")
    score = None
    if not held:
        score = min(
            s * (abs(v.lag - median(b_ref)) - abs(v.lag - median(c_ref))) for v, s in checks
        )
        if score <= 0:
            held.append("other")
    return dict(
        n_c=len(c_ref),
        n_b=len(b_ref),
        status=",".join(held) or "ok",
        bearing_diff=diff,
        worst_margin=score,
    )


def pairs(by, index):
    for name, pool in (
        ("entry", panel(by, wear())),
        ("k1", panel(by, wear(), ks=(1,))),
        ("news", select(by, wear(), {})),
    ):
        for p in pool:
            if p.c.line in index and p.b.line in index:
                scored = history(p) == "eligible" if name == "news" else bool(p.controls)
                yield name, p, int(scored)


def readout(p, kind, measures, maps, raw, signals):
    b, c = p.b, p.c
    j, k = (1, 1) if kind == "news" else (0, p.k)
    if kind in {"inside", "entire"}:
        j = p.j
    if k >= len(c.marks) or j >= len(b.marks):
        raise ValueError("unmarked endpoint")
    cue = c.start
    before = c.marks[k - 1]
    incoming = b.marks[j]
    later = c.marks[k]
    shift = maps.get((c.line, b.line))

    def common(frame_on_c):
        u = frame_on_c
        v = u - shift
        if not (1440 <= u <= len(raw[c.line]) - 1200 and 1440 <= v <= len(raw[b.line]) - 1200):
            return False
        return np.array_equal(raw[c.line][u - 1440 : u + 1200], raw[b.line][v - 1440 : v + 1200])

    both = (
        shift is not None
        and common(frame(incoming - b.start) + FS // 2 + shift)
        and common(frame(later - cue) + FS // 2)
    )
    info = dict(
        both_cuts=int(both), marked=(later - incoming) / MS, elapsed=(incoming - before) / MS
    )
    delays_now = [(incoming - before, later - incoming)]
    rows = []
    for label, table in measures.items():
        cc, bb = table[c.line], table[b.line]
        r = assign(cc, bb, k, j, kind == "inside")
        elapsed = wait = None
        if shift is not None:
            v = bb[j].sample + shift
            elapsed = (v - cc[k - 1].sample) * 1000 / FS
            wait = (cc[k].sample - v) * 1000 / FS
            delays_now.append((elapsed * MS, wait * MS))
        info.update(
            {label + "_" + d: value for d, value in dict(**r, elapsed=elapsed, wait=wait).items()}
        )
        rows.append(r)
    ok = (
        all(z["status"] == "ok" for z in rows)
        and rows[0]["bearing_diff"] * rows[1]["bearing_diff"] > 0
    )
    info["bearing_ok"] = int(ok)
    info["three_each"] = int(ok and min(min(r["n_c"], r["n_b"]) for r in rows) >= 3)
    info["supported"] = int(ok and both)
    for path in ("direct", "surface"):
        a = b_extra = 0.0
        if path == "surface":
            a = extra(level(signals, c.tag, incoming))
            b_extra = extra(level(signals, c.tag, later))
        # Least favorable margin across the annotation and the raw readings.
        high = max(lead(g, 0)[1] for g, v in delays_now) + a
        low = min(lead(0, v)[0] for g, v in delays_now) - b_extra
        possible = max(lead(0, v)[1] for g, v in delays_now) + a
        info[path + "_after_prior"] = -high
        info[path + "_before_next"] = low
        info[path + "_before_next_max"] = possible
        info[path + "_vetoes"] = ",".join(
            str(r) for r in LATENCIES if info["supported"] and high < 0 and low >= r
        )
    return info


def join(seq, raw, out):
    rows = {x.line: x for x in seq}
    maps = {}
    with open(out / "pcm.tsv") as src:
        for record in csv.DictReader(src, delimiter="\t"):
            a, b = int(record["first"]), int(record["second"])
            shift = frame(rows[b].start - rows[a].start) + int(record["shift"])
            start = max(0, shift)
            n = min(len(raw[a]) - start, len(raw[b]) + shift - start)
            assert np.array_equal(
                raw[a][start : start + n], raw[b][start - shift : start - shift + n]
            )
            maps[a, b] = shift
            maps[b, a] = -shift
    return maps


def run(root, out):
    seq, raw, index = bank(root)
    calls = read(root)[0]
    signals = pressure(root)
    other = contact(calls, 10)[1]
    maps = join(seq, raw, out)
    measures, totals = {}, []
    for label in ("strong", "early"):
        table = {}
        for x in seq:
            table[x.line] = [
                detect(
                    raw[x.line],
                    FS // 2 + frame(t - x.start),
                    j in other.get(x.line, ()),
                    label == "early",
                )
                for j, t in enumerate(x.marks, 1)
            ]
        flat = [v for row in table.values() for v in row]
        counts = Counter(v.reason for v in flat)
        totals.append(
            dict(
                method=label,
                n=len(flat),
                nyquist=sum(v.changed for v in flat),
                **{k: counts[k] for k in ("ok", "near", "earlier", "clip", "weak", "correlation")},
            )
        )
        measures[label] = table
    checks = []
    for h in (2, 3):
        selections = [
            tuple(split(t[x.line], h) for t in measures.values())
            for x in seq
            if len(x.marks) >= 2 * h
        ]
        checks.append(
            dict(
                first=h,
                n=len(selections),
                both=sum(None not in z for z in selections),
                primary=sum(u not in (0, None) for u, v in selections),
                early=sum(v not in (0, None) for u, v in selections),
                alarm=sum(u == v and u not in (0, None) for u, v in selections),
            )
        )
    out_rows = []
    for kind, p, s in pairs(scenes(calls), index):
        out_rows.append(
            dict(
                panel=kind,
                C=p.c.line,
                B=p.b.line,
                scored=s,
                **readout(p, kind, measures, maps, raw, signals),
            )
        )
    write(out, "bearing", out_rows)
    write(out, "bearing_counts", totals)
    write(out, "bearing_controls", checks)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
