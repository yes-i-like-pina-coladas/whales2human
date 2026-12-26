"""Waveform coverage and interchannel delays on the WhAM stereo tag excerpts."""

import argparse
from collections import Counter
from decimal import Decimal
from itertools import combinations
from pathlib import Path
from statistics import median

import numpy as np
from scipy.signal import butter, sosfiltfilt
import soundfile as sf

from archive import files
from news import select, history
from pending import MS, S, MAIN, MAIN_SHA, read, records, scenes, panel, wear, write

FS = 120000
LAGS = np.arange(-153, 154) / 32
PHASE = np.exp((2j * np.pi / 240) * np.outer(LAGS, np.arange(121)))


def bank(root):
    paths = files(root, "S07")
    seq = [x for x in read(root)[0] if x.line <= 219]
    ids = list(dict.fromkeys(x.scene[1] for x in seq))
    ordered = sorted(seq, key=lambda x: (ids.index(x.scene[1]), x.role, x.line))
    assert [int(f.stem) for f in paths] == [j for j in range(1204, 1423) if j != 1390]
    duration = {
        i: float(Decimal(x["Duration"]))
        for i, x in enumerate(records(root / MAIN, MAIN_SHA), 2)
        if i <= 219
    }
    raw = {}
    index = {}
    for x, path in zip(ordered, paths, strict=True):
        sig, rate = sf.read(path, dtype="int16")
        assert rate == FS and sig.shape[1] == 2 and sf.info(path).subtype == "PCM_16"
        if abs(len(sig) - (duration[x.line] + 1) * FS) > 2.5:
            raise ValueError(f"{path.name} has unexpected length")
        raw[x.line] = sig
        index[x.line] = int(path.stem)
    return seq, raw, index


def tag_overlaps(seq, raw):
    for x, y in combinations(sorted(seq, key=lambda z: z.start), 2):
        if x.scene[1] != y.scene[1]:
            continue
        a, b = raw[x.line], raw[y.line]
        shift = round((y.start - x.start) * FS / S)
        if min(len(a) - shift, len(b)) < 0.05 * FS:
            continue

        def quality(n):
            i, j = max(0, shift + n), max(0, -shift - n)
            size = min(len(a) - i, len(b) - j)
            diff = a[i : i + size].astype(np.int32) - b[j : j + size]
            return float(np.mean(abs(diff))), float(np.mean(diff == 0))

        loss, n, eq = min((v, d, f) for d in range(-24, 25) for v, f in (quality(d),))
        yield dict(
            first=x.line,
            second=y.line,
            shift=n,
            mean_loss=loss,
            identical=eq,
            minus12=quality(n - 12)[1],
            plus12=quality(n + 12)[1],
        )


def lag(y):
    a, b = y.T * np.hanning(120)
    den = np.linalg.norm(a) * np.linalg.norm(b)
    if den <= 0:
        return None
    v = np.fft.rfft(b, 240) * np.fft.rfft(a, 240).conj()
    v[1:] *= 2
    z = (PHASE @ v).real / (240 * den)
    j = int(np.argmax(z))
    return float(LAGS[j] * 1e6 / FS) if 0 < j < len(z) - 1 and z[j] >= 0.7 else None


def measure(raw, x, others, alternative=False, veto=True):
    sos = butter(
        4, [5000, 35000] if alternative else [2000, 45000], fs=FS, btype="bandpass", output="sos"
    )
    y = sosfiltfilt(sos, raw, axis=0)
    floors = np.median(abs(y), axis=0)
    w = 120 if alternative else 240

    def mark(t):
        k = round((t - x.start + S // 2) * FS / S)
        if k < 1440 or k + 1441 > len(raw):
            return "edge", None
        if veto and any(t - 3 * MS <= z < t + 3 * MS for z in others):
            return "near", None
        j = k - w + np.argmax(abs(y[k - w : k + w + 1]).sum(axis=1))
        if np.max(abs(raw[j - 60 : j + 61])) >= 0.999:
            return "clip", None
        if np.any(np.max(abs(y[j - 3 : j + 4]), axis=0) <= 10 * floors):
            return "weak", None
        d = lag(y[j - 60 : j + 60])
        return ("ok", d) if d is not None else ("correlation", None)

    return [mark(t) for t in x.marks]


def center(vals):
    v = [q for _, q in vals if q is not None]
    return median(v) if len(v) >= 3 else None


def inspect(case, kind, measures, index):
    c, b = case.c.line, case.b.line
    k, j = (case.k, 1) if hasattr(case, "k") else (1, 2)
    row = dict(panel=kind, C=c, B=b, C_clip=index[c], B_clip=index[b], k=k)
    signs = []
    available = True
    for m in ("base", "alt", "noveto"):
        a, z = measures[m][c], measures[m][b]
        u, v = center(a), center(z)
        sep = u - v if None not in (u, v) else None
        row.update(
            {
                m + "_diff_us": sep,
                m + "_C_prior": a[k - 1][0],
                m + "_C_next": a[k][0] if k < len(a) else "missing",
                m + "_B_cue": z[j - 1][0] if len(z) >= j else "missing",
            }
        )
        if m != "noveto":
            signs.append(0 if sep is None or abs(sep) <= 4 else int(np.sign(sep)))
            available &= all(row[m + "_" + name] == "ok" for name in ("C_prior", "C_next", "B_cue"))
    row["separate"] = int(abs(sum(signs)) == 2)
    row["supported"] = int(row["separate"] and available)
    return row


def run(root, out):
    seq, raw, index = bank(root)
    overlap = list(tag_overlaps(seq, raw))
    write(out, "pcm", overlap)
    print(
        "PCM",
        len(overlap),
        sum(x["identical"] >= 0.99 for x in overlap),
        max(max(x["minus12"], x["plus12"]) for x in overlap),
    )
    calls, _ = read(root)
    by = scenes(calls)
    measures, totals = {}, []
    for name in ("base", "alt", "noveto"):
        store = {}
        stats = Counter()
        for x in seq:
            other = {t for z in calls if z.tag == x.tag and z.line != x.line for t in z.marks}
            v = measure(
                raw[x.line].astype(float) / 32768, x, other, name == "alt", name != "noveto"
            )
            store[x.line] = v
            stats.update(k for k, _ in v)
        measures[name] = store
        totals.append(
            dict(
                method=name,
                rows=len(seq),
                usable=sum(center(v) is not None for v in store.values()),
                **{k: stats[k] for k in ("ok", "edge", "near", "clip", "weak", "correlation")},
            )
        )
    write(out, "stereo_counts", totals)
    pairs = []
    for name, cases in [
        ("entry", panel(by, wear())),
        ("k1", panel(by, wear(), ks=(1,))),
        ("news", select(by, wear(), {})),
    ]:
        for o in cases:
            if o.c.line in index and o.b.line in index:
                scored = bool(o.controls) if name != "news" else history(o) == "eligible"
                pairs.append(dict(scored=int(scored), **inspect(o, name, measures, index)))
    write(out, "stereo", pairs)
    print(totals)
    print(Counter((z["panel"], z["scored"], z["supported"]) for z in pairs))


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
