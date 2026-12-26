"""Sensitivity of the PR 2887 short-gap and direction defenses to later pulses."""

from pathlib import Path
import sys
import numpy as np
from records import SEVEN, pairs, roster
from field import Audio
from tails import peak, FS
from onset import exposures
from pulses import period
from fragility import Selection, adversary

TARGETS = {43: 1, 136: 3, 189: 3}


def read_delay(z):
    """Hann-tapered GCC with 32x interpolation (#914)."""
    u, v = (z * np.hanning(len(z))[:, None]).T
    n = 2 * len(u)
    cross = np.conj(np.fft.rfft(u, n)) * np.fft.rfft(v, n)
    grid = np.arange(-int(40e-6 * FS * 32), int(40e-6 * FS * 32) + 1)
    cc = np.fft.irfft(cross, 32 * n)[grid] * 32
    k = np.argmax(cc)
    if k == 0 or k == len(grid) - 1 or cc[k] < 0.70 * np.sqrt((u @ u) * (v @ v)):
        return np.nan
    return grid[k] / 32 / FS * 1e6


def lags(data, w):
    x, y = data.read(w)
    floor = np.median(abs(y), axis=0)
    other = np.array([v for c in data.by[w.tag] if c != w for v in c.t])
    out = np.full(w.n, np.nan)
    for i, t in enumerate(w.t):
        k = data.index(w, t)
        if (
            k - 240 < 1200
            or k + 241 > len(y) - 1200
            or np.any((other >= t - 0.003) & (other < t + 0.003))
        ):
            continue
        p = peak(y, k)
        if np.max(abs(x[p - 60 : p + 61])) >= 0.999 or np.any(
            abs(y[p - 3 : p + 4]).max(axis=0) <= 10 * floor
        ):
            continue
        out[i] = read_delay(y[p - 60 : p + 60])
    return out


def keep(source, c, rule):
    k = np.ones(len(c.t), bool)
    if rule == "raw":
        return k
    if rule == "audio":
        if c.line in TARGETS:
            k[TARGETS[c.line] - 1] = False
        return k
    if c.wearer and rule != "both":
        return k
    threshold = 0.00015 if rule == "tight" else 0.00035
    gap = np.array(c.t)[:, None] - np.array(source.t)
    ip = period(source) * np.arange(1, 6)
    return ~np.any(abs(gap[:, :, None] - ip) <= threshold + 1e-10, axis=(1, 2))


def contrasts(ps, ds, rule, minimum):
    gap = set()
    direct = set()
    removed = 0
    pairs_short = 0
    for s, w, o in ps:
        kw, ko = keep(o, w, rule), keep(w, o, rule)
        removed += sum(~kw) + sum(~ko)
        if min(sum(kw), sum(ko)) < 3:
            pairs_short += 1
            if minimum:
                continue
        lag = abs(np.array(w.t)[kw, None] - np.array(o.t)[None, ko])
        if np.any((lag >= 0.001) & (lag < 0.020)):
            gap.add(o.line)
        if w.line not in ds or o.line not in ds:
            continue
        u, v = ds[w.line][kw], ds[o.line][ko]
        if (
            min(np.isfinite(u).sum(), np.isfinite(v).sum()) >= 3
            and abs(np.nanmedian(u) - np.nanmedian(v)) > 4
        ):
            direct.add(o.line)
    return gap, direct, removed, pairs_short


def lower(denom, n, mass):
    seq = np.r_[0, np.cumsum(sorted(mass))]
    ratios = (n - np.arange(len(seq))) / (denom - seq)
    return float(min(ratios)), int(np.argmin(ratios))


def certify(E, n, mass, reverse):
    vals = sorted(mass, reverse=reverse)
    return next(
        (k for k in range(len(vals) + 1) if lower(E, n, vals[k:])[0] > 1.33), None
    )


def main(root):
    data = Audio(root)
    ss = roster(data.by)
    ps = pairs(ss)
    ds = {c.line: lags(data, c) for w, o in data.candidates() for c in [w, o]}
    masses = {}
    for s in ss:
        exp = exposures(s)["published"].sum(axis=0)
        masses.update({o.line: t for o, t in zip(s.other, exp)})
    selections = [Selection(data.by, tag, data.st) for tag in SEVEN]
    E = sum(masses.values())
    original = None
    seen = {}
    down = set(j for s in selections for j in s.idx)
    print("O, E", len(ps), round(E, 9))
    print(
        "eligible protections, protected descents, minimum O/E, deletion count at minimum,"
    )
    print(
        "additional ideal/arbitrary verifications above 1.33, minimum deletions for date ratio ≤1 by published and block1 (— if unreachable)"
    )
    for rule in ["raw", "audio", "tight", "flag", "both"]:
        for strict in [False] if rule == "raw" else [False, True]:
            gap, direct, masked, short = contrasts(ps, ds, rule, strict)
            if rule == "raw":
                original = gap, direct
                assert len(gap) == 46 and len(direct) == 16 and len(gap | direct) == 55
            print(
                rule,
                "min3",
                strict,
                "marks masked",
                masked,
                "short",
                short,
                "gap",
                len(gap),
                "direction",
                len(direct),
                "lost gaps",
                sorted(original[0] - gap),
                "lost directions",
                sorted(original[1] - direct),
            )
            for name, ids in [("gap", gap), ("union", gap | direct)]:
                ex = [masses[o.line] for s, w, o in ps if o.line not in ids]
                low, k = lower(E, len(ps), ex)
                extra = [certify(E, len(ps), ex, flag) for flag in [False, True]]
                key = frozenset(ids & down)
                if key not in seen:
                    tables = [s.options("column", key) for s in selections]
                    res = [adversary(tables, i, 1) for i in [0, 1]]
                    seen[key] = [x[0] if x is not None else "—" for x in res]
                print(
                    " ", name, len(ids), len(key), round(low, 6), k, *extra, *seen[key]
                )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
