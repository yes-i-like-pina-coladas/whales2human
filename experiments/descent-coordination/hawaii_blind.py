"""S08. Detect array paths before matching any mark to the four chosen windows."""

from dataclasses import replace
from itertools import combinations
from pathlib import Path
import sys
import numpy as np
from scipy.cluster.hierarchy import fclusterdata
from scipy.signal import find_peaks
from hawaii import SETS, inventory, place
from hawaii_audio import segment, channels, estimate, energy, HZ


def detect(y, cfg, limit, db=10, spacing=15):
    """No click list, rhythm, track count, expected long delays or memberships."""
    near, far, factors = cfg
    z = energy(y[:, near], 150)
    peaks = (
        find_peaks(
            z,
            height=np.median(z) * 10 ** (db / 10),
            distance=round(spacing * HZ / 1000),
        )[0]
        + 75
    )
    peaks = peaks[(peaks >= HZ / 4) & (peaks <= len(y) - HZ / 4)]
    candidates = []
    for p in peaks:
        m = estimate(y, p, near, far, factors)[0]
        if (
            np.all(m[:, 1] >= 0.5)
            and np.all(m[:, 2] >= 6)
            and np.ptp(m[:, 0]) <= 0.15
            and np.max(abs(m[:, 0])) <= limit + 0.5
        ):
            candidates.append((p, float(m[:, 0].mean())))
    return len(peaks), candidates


def group(det, origin, cut=0.25):
    if len(det) < 3:
        return []
    delays = np.array([v[1] for v in det])
    samples = np.array([v[0] for v in det], np.int64) + origin
    labels = fclusterdata(
        delays[:, None], t=cut, method="complete", criterion="distance"
    )
    rows = [
        (float(np.median(delays[labels == k])), 2 * samples[labels == k])
        for k in sorted(set(labels))
        if (labels == k).sum() >= 3
    ]
    return sorted(rows, key=lambda pair: pair[0])


def match(x, y, tol=3000):
    i = j = 0
    links = []
    while i < len(x) and j < len(y):
        if abs(x[i] - y[j]) <= tol:
            links.append((i, j))
            i += 1
            j += 1
        elif x[i] < y[j]:
            i += 1
        else:
            j += 1
    return links


def copy_number(x, y, speed=0.0125, error=2000):
    """Max monotone matches, time-varying propagation in either direction.

    Each feasible prefix carries a union of delay intervals. No global
    slope is imposed. Intersect drift-expanded intervals at the next mark.
    """

    def one(a, b):
        states = []
        best = 0
        for i, s in enumerate(a):
            for j, t in enumerate(b):
                lo = max(2000, t - s - error)
                hi = min(2000000, t - s + error)
                if lo > hi:
                    continue
                new = [(1, lo, hi)]
                for ii, jj, sub in states:
                    if i <= ii or j <= jj:
                        continue
                    d = (s - a[ii]) * speed
                    for n, L, H in sub:
                        left, right = max(lo, L - d), min(hi, H + d)
                        if left <= right:
                            new.append((n + 1, left, right))
                states.append((i, j, list(set(new))))
                best = max(best, max(k for k, _, _ in new))
        return best

    return one(x, y), one(y, x)


def copies(calls):
    for a, b in combinations(calls, 2):
        m = copy_number(a.times, b.times)
        print(
            "  ordered matches",
            a.line,
            b.line,
            m,
            "unpaired",
            len(a.times) + len(b.times) - 2 * max(m),
        )


def compare(entries, clusters, wire, verbose=False):
    found = {}
    drift = 2 / float(wire["ratio"])
    if verbose:
        print("  clusters ms, count", [(round(d, 4), len(t)) for d, t in clusters])
        offsets = (-1, 1, -2, 2)
        print(
            "  displaced median matches at -1,+1,-2,+2",
            *[
                sum(
                    abs(d - (c.delay / 1000 + r)) <= 0.15
                    for d, _ in clusters
                    for c in entries
                )
                for r in offsets
            ],
        )
    for c in entries:
        target = c.delay / 1000
        possible = [(d, t) for d, t in clusters if abs(d - target) <= 0.15]
        if not possible:
            if verbose:
                print("  line, no cluster", c.line)
            continue
        d, t = min(possible, key=lambda q: abs(q[0] - target))
        expected = c.times + c.delay * drift
        pairs = match(expected, t)
        k = len(pairs)
        inside = t[(t >= expected[0] - 3000) & (t <= expected[-1] + 3000)]
        if verbose:
            print(
                "  line, hits, lost, extra-inside, total",
                c.line,
                k,
                len(expected) - k,
                len(inside) - k,
                len(t),
            )
        if k >= 3 and 2 * k > len(expected):
            found[c.line] = replace(
                c, start=int(inside[0]), end=int(inside[-1]), times=inside
            )
    return found


def experiment(folder, entries, wire):
    y, origin = segment(folder, entries)
    cfg = channels(wire, False)
    for db, spacing, cuts in [(10, 15, [0.25, 0.15, 0.50]), (8, 5, [0.25])]:
        n, det = detect(y, cfg, float(wire["delay_full_ms"]), db, spacing)
        print(" threshold, separation, peaks, retained", db, spacing, n, len(det))
        for cut in cuts:
            clusters = group(det, origin, cut)
            found = compare(entries, clusters, wire, cut == 0.25)
            print("  width, clusters, supported", cut, len(clusters), list(found))
            if cut == 0.25 and db == 10:
                selected = found
                copies(found.values())
                for a, b in combinations(found.values(), 2):
                    print("  continuous near", a.line, b.line, place(a, b))
    return selected


def main(folder):
    calls, wires = inventory(folder)
    for indices in SETS:
        entries = [calls[i] for i in indices]
        print("SET", indices)
        copies(entries)
        experiment(folder, entries, wires[entries[0].day])


if __name__ == "__main__":
    main(Path(sys.argv[1]))
