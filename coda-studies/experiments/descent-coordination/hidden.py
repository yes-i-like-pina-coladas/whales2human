"""Look for waveform peaks near the placements an adversarial correction needs."""

from pathlib import Path
import sys
import numpy as np
from scipy.signal import find_peaks
from field import Audio
from geometry import assemble
from edits import insertions, trial
from acoustics import FS, delay_scores


def clock(c, t):
    return round((t - c.start + 0.5) * FS)


def mask(peaks, known, short):
    rel = peaks[:, None] - np.array(known)
    return ~np.any((rel >= -240) & (rel <= (240 if short else 2400)), axis=1)


def largest(level, k):
    return k - 240 + np.argmax(level[k - 240 : k + 241])


def supported(level, k, cut, known, short):
    j = k - 120 + np.argmax(level[k - 120 : k + 121])
    if level[j] < cut or not mask(np.array([j]), known, short)[0]:
        return None
    return j


def summarize(y, candidates, refpoints):
    level = abs(y).sum(axis=1)
    if not candidates:
        return "none"
    peaks = sorted(candidates, key=lambda k: -level[k])
    distinct = []
    for k in peaks:
        if all(abs(k - p) > 120 for p in distinct):
            distinct.append(k)
    refs = [largest(level, k) for k in refpoints]
    u, q, edge = delay_scores(np.array([y[k - 120 : k + 120] for k in distinct + refs]))
    med = np.median(u[len(distinct) :], axis=0)
    good = (q >= 0.70) & (~edge) & np.all(abs(u - med) <= 4, axis=1)
    return f"{len(distinct)} peaks over 1ms apart, {good[: len(distinct)].sum()} within 4us of both median delays (corr>=.7, no boundary)"


def run(data, p):
    print("S07", p.w.line, p.o.line)
    _, y = data.read(p.w)
    level = abs(y).sum(axis=1)
    known = [clock(p.w, t) for t in p.w.t + p.o.t]
    refs = [[clock(p.w, t) for t in c.t] for c in [p.w, p.o]]
    assert min(known) > 480 and max(known) < len(level) - 480
    peers = [c for c in data.by[p.tag] if c.wearer and c.line != p.w.line]
    for side, source in enumerate([p.w, p.o]):
        label = "wear" if not side else "other"
        queue = []
        for (a, b), gap in insertions(p.w, p.o):
            edited = (a, b)[side]
            if edited.n == source.n:
                continue
            (t,) = set(edited.t) - set(source.t)
            score = trial(p, a, b, peers)
            if score is not None:
                queue.append((clock(p.w, t), score.best))
        points = refs[side]
        amp = [level[largest(level, k)] for k in points]
        threshold = 0.5 * min(amp)
        for short in [False, True]:
            print(
                " ", label, "short exclusion", short, "threshold", round(threshold, 5)
            )
            for wanted in [True, False]:
                picks = [
                    supported(level, k, threshold, known, short)
                    for k, ok in queue
                    if ok == wanted
                ]
                peaks = [z for z in picks if z is not None]
                print(
                    "   helpful",
                    wanted,
                    "positions, above and unmasked",
                    len(picks),
                    len(peaks),
                    summarize(y, set(peaks), points),
                )
            held = []
            for j, k in enumerate(points[1:-1], 1):
                thr = 0.5 * min(amp[:j] + amp[j + 1 :])
                held.append(
                    supported(level, k, thr, [r for r in known if r != k], short)
                    is not None
                )
            print("   recover hidden internal marks", sum(held), "of", len(held))
            if p.w.line == 137 and side == 1:
                last = points[-1]
                end = points[0] + round(FS * 0.6)
                assert end + 120 < len(level)
                start = points[1] + round(0.020 * FS)
                locs = (
                    find_peaks(
                        level[start:end], height=0.5 * min(amp[:2]), distance=120
                    )[0]
                    + start
                )
                unmasked = locs[mask(locs, [r for r in known if r != last], short)]
                print(
                    "   136 after hiding last. threshold, all, unmasked, unmasked within 1 ms",
                    round(0.5 * min(amp[:2]), 5),
                    len(locs),
                    len(unmasked),
                    np.sum(abs(unmasked - last) <= 120),
                    summarize(y, set(unmasked), points[:2]),
                )


def main(root):
    data = Audio(root)
    for p in assemble(data.by, data.st):
        if p.down and p.w.line in data.cs:
            run(data, p)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
