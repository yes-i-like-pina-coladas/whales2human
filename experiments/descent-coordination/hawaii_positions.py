"""S08. Change of receiver, mark sensitivity and alternate interpulse readout."""

import sys
from pathlib import Path
from dataclasses import replace
from itertools import combinations
from collections import Counter
import numpy as np
from scipy.signal import hilbert
from scipy.signal.windows import tukey
from hawaii import inventory, SETS, place
from hawaii_audio import energy, HZ, segment, channels
from hawaii_blind import detect, group, compare, match
from records import verify, PARENT, read_csv


def shift(c, wire):
    near = int(wire["pair"].split()[0])
    far = int(wire["far"])
    factor = [
        (k - near) / float(wire["ratio"])
        if k // 3 == near // 3
        else 1 + (k - far) / float(wire["ratio"])
        for k in range(6)
    ]
    return np.rint(c.delay * np.array(factor)).astype(int)


def clicks(c, wire, y, origin):
    expected = c.times[:, None] + shift(c, wire)
    peaks = np.rint(expected / 2).astype(int) - origin
    for i, k in np.ndindex(peaks.shape):
        p = peaks[i, k]
        peaks[i, k] += np.argmax(energy(y[p - 475 : p + 475, k], 150)) - 400
    return expected, 2 * (peaks + origin)


def change(c, t):
    t = np.sort(t)
    return replace(c, times=t, start=int(t[0]), end=int(t[-1]))


def sensitivity(a, b, peaks, known):
    print("PAIR", a.line, b.line, "rank, choices, gain, gap ms, saved")
    print("  table", place(a, b))
    for j, key in enumerate(["model", "peak"]):
        for k in range(6):
            print(
                " ", key, k, place(*[change(c, peaks[c.line][j][:, k]) for c in (a, b)])
            )
    omit = Counter()
    for c in [a, b]:
        old = c.times
        for i in range(len(old)):
            test = change(c, np.delete(old, i))
            omit[place(test, b if c is a else a)[0]] += 1
    print("  leave one out", dict(omit))
    if a.line in known and b.line in known:
        merged = []
        for c in [a, b]:
            baseline = peaks[c.line][0][:, 5]
            measured = known[c.line].times
            used = {j for _, j in match(baseline, measured)}
            extra = [v for j, v in enumerate(measured) if j not in used]
            merged.append(change(c, np.r_[baseline, extra]))
        print("  near hydrophone and detector extras", place(*merged))


def pulses(y, origin, picks, reference, channels_list):
    nfft = 16384
    w = tukey(6000, 0.20)
    hz = np.fft.rfftfreq(nfft, 1 / HZ)
    stats = []
    for j in range(6):
        centers = (picks[:, j] // 2 - origin).astype(int)
        x = y[centers[:, None] + np.arange(-500, 5500), j] * w
        power = abs(np.fft.rfft(x, n=nfft, axis=1)) ** 2
        power[:, (hz < 3000) | (hz > 15000)] = 0
        ac = np.fft.irfft(power, axis=1)[:, :6001]
        stats.append(np.mean(ac / ac[:, :1], axis=0))
    stats = np.stack(stats)

    def score(sub):
        curve = stats[sub].mean(axis=0)
        env = abs(hilbert(np.pad(curve, 1000)))[1000:-1000]
        k = 1000 + np.argmax(env[1000:3251])
        region = curve[k - 50 : k + 51]
        upright = region.max() > -region.min()
        compatible = abs(reference - k / 500) <= 0.10 + 1e-10
        if k > 2375:
            return [k / 500, int(upright), -1.0, 0]
        z = np.arange(2000, 4751, 10)
        z = z[(abs(z - k) > 150) & (abs(z - 2 * k) > 150)]
        best = env[2 * k - 50 : 2 * k + 51].max()
        rank = np.mean(env[z[:, None] + np.arange(-50, 51)].max(axis=1) < best)
        return [
            k / 500,
            int(upright),
            round(float(rank), 4),
            int(compatible and upright and rank > 0.95),
        ]

    return [score(q) for q in (channels_list, [0, 1, 2], [3, 4, 5])]


def main(folder):
    source = PARENT / "who-clicks/codas-voices.csv"
    verify(source, "879389406673e17bd6e079bd2721025f433a3f36cd6bd66ad8345a7f4e9d59dc")
    ref = {int(r["row"]) + 2: r for r in read_csv(source)}
    calls, wires = inventory(folder)
    for indices in SETS:
        entries = [calls[i] for i in indices]
        y, origin = segment(folder, entries)
        wire = wires[entries[0].day]
        near, others, _ = channels(wire, False)
        p = {c.line: clicks(c, wire, y, origin) for c in entries}
        print("line, prior spacing, unused/front/rear [spacing, upright, third, pass]")
        for c in entries:
            r = ref[c.line]
            assert int(r["clicks"]) == len(c.times)
            print(
                c.line,
                r["spacing_ms"],
                pulses(
                    y, origin, p[c.line][1], float(r["spacing_ms"]), [near, *others]
                ),
            )
        if any(abs(a.start - b.start) < 150000 for a, b in combinations(entries, 2)):
            assert near == 5
            n, picked = detect(y, channels(wire, False), float(wire["delay_full_ms"]))
            extra = compare(entries, group(picked, origin), wire)
            for a, b in combinations(entries, 2):
                if abs(a.start - b.start) < 150000:
                    sensitivity(a, b, p, extra)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
