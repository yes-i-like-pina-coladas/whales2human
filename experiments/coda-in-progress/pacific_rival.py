"""Sweep a common delay on disjoint triplets, blind to the listed direction."""

from collections import defaultdict
from functools import lru_cache
from fractions import Fraction
from pathlib import Path
import sys
import numpy as np
from scipy.ndimage import maximum_filter1d, uniform_filter1d
from scipy.signal import sosfiltfilt, resample_poly

from archive import files
from pending import write
from pacific import annotate, pairs, cap, inflate
from pacific_sound import BANDS, PHONES, MAIN, ALTERNATE, Peak, evidence, pairs_report, three

GRID = np.arange(-3100, 3101)
EX = (429, 430, 431)


@lru_cache(maxsize=24)
def sweep(w, k, r, span):
    x = [round(z * 100) for z in w.pos]
    scale = Fraction(x[k] - x[r], x[w.f] - x[w.a])
    return np.array([round(int(j) * scale) + span for j in GRID])


def profile(x, ref, center, span):
    v = x[center - 80 - span : center + 80 + span]
    k = np.cumsum(np.r_[0.0, v * v])
    norm = np.sqrt(np.maximum(0, (k[160:] - k[:-160]) * (ref @ ref)))
    cc = np.divide(np.correlate(v, ref, "valid"), norm, out=np.zeros_like(norm), where=norm > 0)
    return np.maximum(cc, 0)


def at(values, loc):
    peak = maximum_filter1d(values, 11, mode="constant", cval=0)
    return np.where((loc >= 0) & (loc < len(peak)), peak[np.clip(loc, 0, len(peak) - 1)], 0)


def strongest(values, idx):
    lo, hi = max(idx - 5, 0), min(idx + 6, len(values))
    if hi <= lo:
        return 0
    return lo + np.argmax(values[lo:hi])


def rank(y, d):
    best = np.argmax(y)
    rival = np.where(abs(GRID - GRID[best]) > 50, y, -1)
    n = np.argmax(rival)
    inside = abs(GRID * 10 - round(d * 1000)) <= 250
    h = np.argmax(np.where(inside, y, -1))
    # Resolve local maxima before greedy non-maximum suppression.
    cand = np.where(
        (y == maximum_filter1d(y, 3)) & (y >= y[h]) & (abs(GRID - GRID[h]) > 50) & (y > 0), y, -1
    )
    others = 0
    while cand.max() > 0:
        q = np.argmax(cand)
        cand[max(q - 50, 0) : q + 51] = -1
        others += 1
    return best, n, h, others


class Search:
    def __init__(self, data):
        self.data = data
        self.curves = {}

    def __call__(self, cut, at_time, w, row, j, phones, shift, band):
        r, a, b = w.setup(phones)
        x = cut[:, [r, a, b]].T
        y = sosfiltfilt(MAIN if band == "main" else ALTERNATE, x, axis=1)
        u, v, t = resample_poly(y, 1, 5, axis=1)
        p = uniform_filter1d(u * u, 30)
        idx = 7750 + int(np.argmax(p[7750:8251]))
        level = p[idx] / max(np.median(p), 1.0e-18)
        ref = u[idx - 80 : idx + 80]
        clip = max(abs(x[0, (idx - 80) * 5 : (idx + 80) * 5])) >= 32767 / 32768
        span = 3400 if phones == "spare" else 120
        left = profile(v, ref, idx, 3400)
        right = profile(t, ref, idx, span)
        m = sweep(w, a, r, 3400)
        n = sweep(w, b, r, span)
        curve = np.minimum(at(left, m), at(right, n))
        best, runner, within, alternatives = rank(curve, row.delay)
        detected = GRID[best] / 100
        h = strongest(left, m[best])
        k = strongest(right, n[best])
        center = at_time + (idx - 8000) / 100
        margin = curve[best] - curve[runner]
        dev = detected - row.delay
        status = "hit"
        if clip:
            status = "clipped"
        elif level < 4:
            status = "level"
        elif curve[best] < 0.5:
            status = "similarity"
        elif margin < 0.05:
            status = "disagreement"
        elif abs(dev) > 0.25 + 1.0e-10:
            status = "direction"
        if shift == 0:
            self.data["sweeps"].append(
                dict(
                    line=row.line,
                    mark=j,
                    set=phones,
                    band=band,
                    status=status,
                    peak=detected,
                    score=curve[best],
                    rival=GRID[runner] / 100,
                    score_rival=curve[runner],
                    margin=margin,
                    within=GRID[within] / 100,
                    strength=curve[within],
                    alternatives=alternatives,
                )
            )
            if row.line in EX:
                self.curves[phones, band, row.line, j] = (curve, detected, status)
        return Peak(
            status,
            level,
            (h - 3400) / 100,
            (k - span) / 100,
            left[h],
            right[k],
            center,
            dev,
            center - detected * w.scale(r, w.a),
        )


def inspect(bank, data):
    for group in PHONES:
        for band in BANDS:
            for role in EX:
                opening, identified, status = bank[group, band, role, 1]
                for voice in EX:
                    pool = [
                        x
                        for (p, b, v, j), x in bank.items()
                        if (p, b, v) == (group, band, voice)
                        and j > 1
                        and x[2] not in ("edge", "clipped", "level")
                    ]
                    valid = [d for y, d, s in pool if s in ("direction", "hit")]
                    center = float(np.median(valid)) if len(valid) >= 3 else None
                    if pool:
                        agg = np.median([y for y, d, s in pool], axis=0)
                        mode = GRID[np.argmax(agg)] / 100
                    else:
                        mode = None

                    def score(ref):
                        if ref is None:
                            return None
                        return float(opening[abs(GRID - round(100 * ref)) <= 10].max())

                    data["references"].append(
                        dict(
                            set=group,
                            band=band,
                            line=role,
                            other=voice,
                            status=status,
                            remaining=len(pool),
                            clear=len(valid),
                            median=center,
                            at_median=score(center),
                            joint=mode,
                            at_joint=score(mode),
                            distance=abs(mode - identified) if mode is not None else None,
                        )
                    )


def margins(fits, passed, data):
    for band in BANDS:
        for label in PHONES:
            rows = all(passed[i, label, 0, band] for i in EX)
            c, a, b, x = [
                fits[i, j, label, 0, band] for i, j in [(429, 1), (430, 1), (431, 1), (429, 2)]
            ]
            if not all(z is not None for z in (c, a, b, x)):
                continue
            gates = all(z.why == "hit" for z in (c, a, b, x))
            ordered = all(np.all(q.times > p.times) for p, q in ((c, a), (a, b), (b, x)))
            last = None
            first = None
            together = None
            if gates and ordered:
                last = min(cap(inflate(t)) for t in (x.times - b.times))
                first = min(cap(inflate(t)) for t in (x.times - a.times))
                together = all(inflate(t) <= 150 for t in b.times - a.times)
            data["bounds"].append(
                dict(
                    set=label,
                    band=band,
                    rows=int(rows),
                    marks=int(gates),
                    ordered=int(ordered) if gates else None,
                    near=int(together) if together is not None else None,
                    first=first,
                    later=last,
                    below_100=100 - last if last is not None else None,
                    excludes_50=int(last < 50) if last is not None else None,
                )
            )


def run(root, out):
    paths = {p.stem: p for p in files(root, "HICEAS")}
    candidates = [p for p in pairs(annotate()[0]) if p.main or p.loud]
    selection = sorted({x for p in candidates for x in (p.c, p.b)})
    data = defaultdict(list)
    search = Search(data)
    fits = evidence(data, paths, selection, sweep=search)
    good = pairs_report(data, fits, candidates, selection)
    three(data, good, fits)
    inspect(search.curves, data)
    margins(fits, good, data)
    for k, v in data.items():
        write(out, "rival_" + k, v)


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
