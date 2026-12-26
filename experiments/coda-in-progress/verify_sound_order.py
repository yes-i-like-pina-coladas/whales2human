"""Independent resampling, pulse and spectrum scores, conditional on the same local cuts."""

from collections import defaultdict
from functools import lru_cache
from math import gcd
from pathlib import Path
import sys
import numpy as np
from scipy.signal import butter, firwin, sosfiltfilt
from scipy.signal.windows import hann

from sound_order import recordings, tests
from verify_inside import load


@lru_cache(maxsize=3)
def filt(rate):
    div = gcd(rate, 50000)
    p, q = 50000 // div, rate // div
    return p, q, firwin(q * 20 + 1, 1 / q, window=("kaiser", 5.0)) * p


def convert(cut, rate):
    p, q, h = filt(rate)
    v = np.zeros(len(cut) * p)
    v[::p] = cut
    y = np.convolve(v, h, "same")[::q]
    return sosfiltfilt(butter(4, [0.1, 0.82], "bandpass", output="sos"), y)


def describe(y, r):
    j = max(range(1000 - r, 1001 + r), key=lambda j: abs(y[j]))
    v = y[j - 20 : j + 400]
    window = np.r_[hann(24)[:12], np.ones(56), hann(24)[12:]]
    p = np.fft.fft(v[:80] * window, 1024)
    corr = np.fft.ifft(np.fft.fft(v, 1024) * p.conj()).real
    s = abs(np.fft.fft(y[j - 12 : j + 52] * hann(64), 256)[:129]) ** 2
    return corr[80:340] / corr[0], s[13:113] / s.sum()


def normalized(v):
    x = v - v.mean(-1, keepdims=True)
    return x / np.linalg.norm(x, axis=-1, keepdims=True)


def scores(target, refs):
    pulse, tone = target
    stacks = np.stack([r[0] for r in refs])
    bands = np.stack([r[1] for r in refs])
    # Full reference followed by every possible single deletion, through a weight matrix.
    n = len(refs)
    weights = np.vstack([np.ones(n) / n, (1 - np.eye(n)) / (n - 1)])
    ps = weights @ stacks
    ts = np.log(weights @ bands + 1e-4)
    spectrum = normalized(ts) @ normalized(np.log(tone + 1e-4))
    both = [normalized(ps) @ normalized(pulse)]
    for i in [1, 2]:
        both.extend(
            [
                normalized(ps[:, i:]) @ normalized(pulse[:-i]),
                normalized(ps[:, :-i]) @ normalized(pulse[i:]),
            ]
        )
    return np.stack((np.max(both, axis=0), spectrum), axis=1)


def agreement(x, y):
    # Score a target against its own row or the alternative, including each omission.
    return np.concatenate([x - y[0], x[:1] - y[1:]], axis=0)


def known():
    from sound_order import describe as main

    rng = np.random.default_rng(550012)
    for fs in (500000, 120000, 60000):
        a, b = [], []
        for group, gap, cycles in [(a, 0.003, 6400), (b, 0.004, 12500)]:
            for _ in range(5):
                t = np.arange(-fs // 50, fs // 50) / fs

                def pulse(x):
                    return np.sin(2 * np.pi * cycles * x) * np.exp(-((x / 0.00012) ** 2))

                v = pulse(t) + 0.5 * pulse(t - gap) + rng.normal(size=len(t)) * 0.003
                y = convert(v, fs)
                feat = describe(y, 30)
                for x, z in zip(main(y, 30), feat):
                    np.testing.assert_allclose(x, z, atol=1e-11, rtol=0)
                group.append(feat)
        for group, other in ((a, b), (b, a)):
            for idx, w in enumerate(group):
                diff = agreement(scores(w, group[:idx] + group[idx + 1 :]), scores(w, other))
                assert (diff > 0).all()
    print("Both features prefer the correct train for all 30 known pulses, also under deletions.")


def run(root, out):
    reference = {}
    for key, room, fs, data, t in recordings(root, out, list(tests(out))):
        if t < fs // 50 or len(data) < t + fs // 50:
            continue
        v = data[t - fs // 50 : t + fs // 50]
        y = convert(v, fs)
        sat = np.abs(v[18 * fs // 1000 : 29 * fs // 1000]).max() >= 0.999
        reference[key] = (room, sat, {r: describe(y, r) for r in (30, 75)})
    ids = defaultdict(list)
    for k in sorted(reference):
        ids[k[0], k[2]].append(k)
    total = hits = 0
    for row in load(out / "sound_order.tsv"):
        total += 1
        c, b, k, j, h, w, g = [int(row[a]) for a in ("C", "B", "k", "j", "phone", "width", "guard")]

        def ok(z):
            return z in reference and (g == 0 or reference[z][0] >= g and not reference[z][1])

        def references(i, target):
            return [reference[z][-1][w] for z in ids[i, h] if z[1] != target and ok(z)]

        r = references(c, k)
        s = references(b, j)
        assert [len(r), len(s)] == [int(row["nC"]), int(row["nB"])]
        if (k and not ok((c, k, h))) or not ok((b, j, h)):
            assert row["status"] == "target"
            continue
        if min(len(r), len(s)) < 2:
            assert row["status"] == "few"
            continue
        assert row["status"] == "ok"

        def check(name, x):
            assert abs(float(row[name]) - float(x)) < 6e-8, (name, row[name], x)

        hits += 1
        outcome = []
        for name, i, o in [("B", b, j), ("C", c, k)]:
            if not o:
                continue
            x = reference[i, o, h][-1][w]
            z = agreement(scores(x, r), scores(x, s))
            if name == "B":
                z = -z
            check("pulse_" + name, z[0, 0])
            check("tone_" + name, z[0, 1])
            outcome.append(z[:, 0] / 0.28 + z[:, 1] / 0.08)
            check(name + "_margin", outcome[-1][0])
        v = np.stack(outcome)
        check("both", int(min(v[:, 0]) > 0))
        check("joint", v[:, 0].sum())
        check("least", v[:, 1:].min())
        check("least_joint", v[:, 1:].sum(0).min())
    print(
        f"Checked {total} sensor decisions, including {hits} signed comparisons and all reference omissions."
    )


if __name__ == "__main__":
    known()
    run(*map(Path, sys.argv[1:]))
