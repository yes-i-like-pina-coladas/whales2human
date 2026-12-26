"""Conditional calibration of the long spatial scan with real pulse snippets."""

import sys
from pathlib import Path
import numpy as np
from scipy.ndimage import shift
from scipy.signal.windows import tukey
from field import Audio
from tails import leave_one, alignment, snippets, ANCHOR, FS
from chain import target, long_score, transfer, trace, eligible, segments, MS


def add(x, wave, k, level):
    lo, hi = ANCHOR - MS, ANCHOR + 16 * MS
    pulse = wave[lo:hi] * tukey(hi - lo, 0.08)[:, None]
    y = x.copy()
    y[k - MS : k + 16 * MS] += level * pulse / abs(pulse).sum(axis=1).max()
    return y


def main(root):
    data = Audio(root)
    u, k, off, refs, base = target(data)
    diff = u[3] - leave_one(u, alignment(u), 3)
    level = abs(diff[k]).sum()
    print("planted peak (absolute sum, two channels)", round(level, 6))
    pools = [
        (line, i, a)
        for line in [134, 138]
        for i, a in enumerate(snippets(data, data.cs[line])[0])
    ]
    rng = np.random.default_rng(250326)
    test = []
    obs = []
    for c in eligible(data):
        z, _ = segments(data, c)
        phase = data.st.stage(c.tag, c.start)
        up = alignment(z)
        for i, x in enumerate(z):
            h = transfer(z, i, 8)
            pred = leave_one(z, up, i)
            t = rng.integers(5 * MS, 20 * MS + 1)
            where = ANCHOR + t
            m, num, a = pools[len(test) % len(pools)]
            echo = -x.copy()
            echo[:, 1] = shift(echo[:, 1], -15e-6 * FS, order=3)
            test.append((c.line, phase, m, num))
            alternatives = (
                [x]
                + [add(x, a, where, level * mul) for mul in (1, 0.5, 2)]
                + [add(x, echo, where, level)]
            )
            row = []
            for w in alternatives:
                pos, s = long_score(w, refs, h)
                chain = trace(w - pred, base)[-1]
                row.append(
                    [
                        *s,
                        int(np.ptp(pos) <= 42),
                        int(np.all(abs(pos - where) <= 42)),
                        int(chain),
                    ]
                )
            obs.append(row)
    samples = np.array(obs)
    calls = np.array([v[0] for v in test])
    phases = np.array([v[1] for v in test])
    source = np.array([v[2] for v in test])
    cuts = []
    for i, c in enumerate(calls):
        others = calls != c
        cuts.append(
            np.maximum(
                np.percentile(samples[others, 0, :2], 95, axis=0),
                np.percentile(
                    samples[others & (phases == "descent"), 0, :2], 95, axis=0
                ),
            )
        )
    cuts = np.array(cuts)
    print(
        "n trains, n windows, min and max threshold",
        len(set(calls)),
        len(test),
        cuts.min(axis=0).round(5),
        cuts.max(axis=0).round(5),
    )
    print(
        "arm. maxima agree and exceed both thresholds, also localized, series alone, localized plus series (none ignores location)"
    )
    for i, label in enumerate(["none", "actual-scale", "half", "double", "echo"]):
        q = samples[:, i]
        good = (q[:, :2] > cuts).all(axis=1) & (q[:, 2] == 1)
        local = good & (q[:, 3] == 1) if i else good
        chain = q[:, 4] == 1
        table = np.column_stack([good, local, chain, local & chain])
        for name, keep in [
            ("all", calls > 0),
            ("descent", phases == "descent"),
            ("surface", phases == "surface"),
            ("ascent", phases == "ascent"),
            ("134", source == 134),
            ("138", source == 138),
        ]:
            if name in ["134", "138"] and i in [0, 4]:
                continue
            print(label, name, sum(keep), table[keep].sum(axis=0))
        print(
            "  loud-coda range",
            min(sum(local[calls == c]) for c in set(calls)),
            max(sum(local[calls == c]) for c in set(calls)),
        )
        if 0 < i < 4:
            print(
                "  donor results",
                [int(sum(local[j :: len(pools)])) for j in range(len(pools))],
            )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
