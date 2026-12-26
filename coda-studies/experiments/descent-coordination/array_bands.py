"""S08. Independent implementation of the #2940 time check and band sensitivity."""

from pathlib import Path
import sys
import numpy as np
from itertools import combinations
from scipy.signal import butter, correlate
from hawaii import SETS, inventory
from hawaii_audio import segment, channels, energy, HZ
from hawaii_blind import detect, group, compare, copy_number
from hawaii_positions import shift
from audit import interior


def paired(y, k, near, remote, ms):
    half = ms * 250
    span = 15000
    ref = y[k - half : k + half, near]
    other = y[k - half - span : k + half + span, remote]
    num = abs(correlate(other, ref, mode="valid", method="fft"))
    den = np.sqrt(energy(other, len(ref))) * np.linalg.norm(ref)
    j = np.argmax(num / den)
    return 2 * (j - span), num[j] / den[j]


def check(y, origin, entries, wire, width):
    near, remotes, factors = channels(wire, False)

    def vector(e):
        return np.array(factors) * e.delay

    step = 2 / float(wire["ratio"])
    hits = []
    other = 0
    moved = np.zeros(2, dtype=int)
    for c in entries:
        base = np.rint((c.times + c.delay * step) / 2).astype(int) - origin
        for i, offset in enumerate([-15000, 15000, 0]):
            values = np.array(
                [[paired(y, k + offset, near, r, width) for r in remotes] for k in base]
            )
            lag = values[:, :, 0]
            good = (values[:, :, 1] >= 0.50).all(axis=1)
            correct = good & (abs(lag - vector(c)) <= 300).all(axis=1)
            if i < 2:
                moved[i] += sum(correct)
            else:
                hits.append(int(sum(correct)))
                foil = np.any(
                    [
                        (abs(lag - vector(q)) <= 300).all(axis=1)
                        for q in entries
                        if q.line != c.line
                    ],
                    axis=0,
                )
                other += np.sum(good & foil)
    print(
        "  template ms, hits, rival, shifted, passes",
        width,
        hits,
        other,
        moved,
        bool(
            all(k * 5 >= len(e.times) * 4 for e, k in zip(entries, hits))
            and other == 0
            and max(moved) <= 1
        ),
    )


def rank(a, b):
    if b[0] < a[0]:
        a, b = b, a
    start = b[0] - a[0]
    if not 0 < start < 150000:
        return None
    gap = start // 50000
    scores = {}
    for d in range(-49750, 50000, 250):
        if start + d <= 0 or (start + d) // 50000 != gap:
            continue
        moved = [v + d for v in b]
        if min(a[-1], moved[-1]) - moved[0] < 100000 or any(
            abs(u - v) <= 2000 for u in a for v in moved
        ):
            continue
        directional = [
            v for v in (interior(a, moved), interior(moved, a)) if v is not None
        ]
        if directional:
            scores[d] = sum(directional) / len(directional)
    if 0 not in scores or len(scores) < 25:
        return None
    better = sum(x > scores[0] + 1e-10 for x in scores.values())
    return start, better, len(scores), better * 10 < len(scores)


def local(y, origin, entries, wire):
    tracks = {}
    for c in entries:
        sample = np.rint((c.times[:, None] + shift(c, wire)) / 2).astype(int) - origin
        for j in range(6):
            peaks = [
                int(2 * (p - 300 + np.argmax(abs(y[p - 300 : p + 301, j])) + origin))
                for p in sample[:, j]
            ]
            tracks[c.line, j] = peaks
    for a, b in combinations(entries, 2):
        if abs(a.start - b.start) >= 150000:
            continue
        prediction = shift(b, wire) - shift(a, wire)
        print(
            " pair",
            a.line,
            b.line,
            "modeled onset offsets across array ms",
            np.round((b.start - a.start + prediction) / 1000, 4),
        )
        for j in range(6):
            x = tracks[a.line, j]
            v = tracks[b.line, j]

            def win(r):
                return None if r is None else r[-1]

            fixed = rank(x, v)
            edited = [rank(x[:i] + x[i + 1 :], v) for i in range(len(x))] + [
                rank(x, v[:i] + v[i + 1 :]) for i in range(len(v))
            ]
            print(
                "  channel, onset us, better, choices, top, ±2 ms, top and ineligible deletions",
                j,
                fixed,
                [win(rank(x, [t + m for t in v])) for m in (-2000, 2000)],
                sum(win(r) is True for r in edited),
                edited.count(None),
            )


def main(folder):
    calls, wires = inventory(folder)
    for indices in SETS:
        entries = [calls[i] for i in indices]
        print("SET", indices, [len(c.times) for c in entries])
        wire = wires[entries[0].day]
        for freq in [(2000, 18000), (4000, 15000), (2500, 15000)]:
            band = butter(4, freq, fs=HZ, btype="bandpass", output="sos")
            y, origin = segment(folder, entries, band)
            print(" band", freq)
            if freq != (2500, 15000):
                for ms in [2, 1, 4] if freq[0] == 2000 else [2]:
                    check(y, origin, entries, wire, ms)
            n, det = detect(y, channels(wire, False), float(wire["delay_full_ms"]))
            sets = group(det, origin)
            marks = compare(entries, sets, wire)
            print("  continuous total groups, identified", len(sets), sorted(marks))
            if indices == SETS[0]:
                for d, z in sets:
                    if -20 < d < -18:
                        print(
                            "  fourth group",
                            len(z),
                            round(d, 4),
                            "relative span ms",
                            np.round((z[[0, -1]] - entries[0].start) / 1000, 2),
                            "gaps ms",
                            np.diff(z) / 1000,
                        )
                        print(
                            "  neighboring rows <30s and within .25 ms",
                            sum(
                                q.day == entries[0].day
                                and abs(q.start - z[0]) < 30e6
                                and abs(q.delay / 1000 - d) < 0.25
                                for q in calls.values()
                            ),
                        )
                        print(
                            "  ordered max matches",
                            *[copy_number(z, c.times) for c in entries],
                        )
                local(y, origin, entries, wire)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
