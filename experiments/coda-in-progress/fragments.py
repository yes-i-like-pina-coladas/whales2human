"""Upper bounds on distinct, loud two-click fragments in the May recordings."""

from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import random

import numpy as np
import soundfile as sf

from archive import sheets, scene_set
from clock import lead
from pending import MS, panel, write
from sound import TAPER, FS

# Exact integer third-nanoseconds. A sample is exactly 50,000 of these.
M, P = 3000000, 50000
RANGES = {
    "long": (300 * M, 600 * M, 240 * M),
    "middle": (100 * M, 600 * M, 350 * M),
    "broad": (30 * M, 700 * M, 350 * M),
}
LEVELS = (0.01, 0.03, 0.10, 0.30, 0.50)
MASKS = {"any": [(0, 0)], "both5": [(5, 5)], "both15": [(15, 15)], "one15": [(0, 15), (15, 0)]}


def tick(t):
    assert not t % 10000000
    return (t // 10000000) * 3


def ceil_sample(t):
    return -(-t // P)


def upper(kind, d):
    return (2 * d) // 5 if kind == "long" else 350 * M


def nearby(x, marks):
    i = np.searchsorted(marks, x)
    low = np.where(i > 0, x - marks[i - 1], 10**18)
    high = np.where(i < len(marks), marks[i.clip(max=len(marks) - 1)] - x, 10**18)
    return np.minimum(low, high)


def geometry(t, kind):
    low, high, cap = RANGES[kind]
    b = np.arange(ceil_sample(t - cap - 2 * M), (t - 33 * M) // P + 1, dtype=np.int64)
    x = t - b * P
    v, w = np.maximum(35 * M, x - 2 * M), np.minimum(cap, x + 2 * M)
    assert np.all(v <= w)
    a = ceil_sample(t - w - high - 2 * M)
    d = np.maximum(low, (5 * v + 1) // 2) if kind == "long" else low
    z = (t - v - d + 2 * M) // P
    assert np.all(a <= z)
    return a, z, b


def range_maximum(values, left, right):
    # For each interval, two overlapping subintervals of the largest
    # fitting dyadic length cover the whole interval.
    out = np.zeros(len(left))
    length = right - left + 1
    k = 1
    while k <= length.max():
        j = (k <= length) & (length < 2 * k)
        out[j] = np.maximum(values[left[j]], values[right[j] + 1 - k])
        values = np.maximum(values[k:], values[:-k])
        k *= 2
    return out


def sweep(raw, t, kind, marks):
    a, z, b = geometry(t, kind)
    start, stop = int(a.min()), int(b.max()) + 1
    a, z, b = a - start, z - start, b - start
    assert start >= 0 and stop <= len(raw)
    amplitude = np.abs(raw[start:stop])
    dist = nearby(np.arange(start, stop) * P, marks)
    active = {
        0: amplitude,
        5: np.where(dist > 5 * M, amplitude, 0),
        15: np.where(dist > 15 * M, amplitude, 0),
    }
    first = {m: range_maximum(sig, a, z) for m, sig in active.items()}
    for mask, options in MASKS.items():
        best, i, j = 0.0, None, None
        for u, v in options:
            possible = np.minimum(first[u], active[v][b])
            k = int(possible.argmax())
            weaker = float(possible[k])
            if weaker == 0:
                continue
            # Earlier q1 at the winning weaker level, even when q1 is stronger.
            q1 = int(a[k] + np.argmax(active[u][a[k] : z[k] + 1] >= weaker) + start)
            q2 = int(b[k] + start)
            if weaker > best or (weaker == best and (q2, q1) < (j, i)):
                best, i, j = weaker, q1, q2
        yield dict(mask=mask, peak=best, sample1=i, sample2=j)


def samples(x):
    return ceil_sample(x - 2 * M), (x + 2 * M) // P + 1


def peak(raw, x):
    i, j = samples(x)
    return int(i + np.abs(raw[i:j]).argmax())


def measured(raw, x, marks):
    i, j = samples(x)
    amp = np.abs(raw[i:j])
    ok = nearby(np.arange(i, j) * P, marks) > 15 * M
    return amp.max(), amp[ok].max(initial=0.0)


def placed(raw, x, source, marks):
    center = round(x / P)
    i, j = samples(x)
    orig = raw[i:j]
    j0 = 120 + i - center
    signal = np.abs(np.clip(orig + source[j0 : j0 + j - i], -1.0, 1.0))
    sham = np.abs(orig)
    free = nearby(np.arange(i, j) * P, marks) > 15 * M
    return [int(np.any(y >= 0.10)) for y in [signal, signal[free], sham, sham[free]]]


def plant(raw, t, line, sources, kind, marks):
    if not sources:
        return dict(n=0, any=0, both15=0, sham=0, sham15=0)
    rng = random.Random(25122601 + line)
    counts = np.zeros(4, dtype=int)
    for _ in range(100):
        d, q1, q2 = rng.choice(sources)
        u = rng.randint(35 * 60, upper(kind, d) // P) * P
        left = placed(raw, t - u - d, q1, marks)
        right = placed(raw, t - u, q2, marks)
        counts += np.minimum(left, right)
    return dict(n=100, any=counts[0], both15=counts[1], sham=counts[2], sham15=counts[3])


def openings(raw, seq, kind):
    low, high, _ = RANGES[kind]
    for c in seq:
        if len(c.marks) < 2 or c.focal is None:
            continue
        a, b = map(tick, c.marks[:2])
        d = b - a
        if not low <= d <= high:
            continue
        ok = a >= 2 * M and b + 2 * M <= len(raw) * P
        value = min(abs(raw[peak(raw, t)]) for t in (a, b)) if ok else None
        source = None
        if a >= 12 * M and b + 12 * M <= len(raw) * P and c.focal:
            x, y = peak(raw, a), peak(raw, b)
            source = (d, raw[x - 120 : x + 600] * TAPER, raw[y - 120 : y + 600] * TAPER)
        yield c, a, b, value, source


def short(raw, p):
    c, b = p.c, p.b
    q1, q2 = map(tick, c.marks[:2])
    d = q2 - q1
    i, j = -(-(5 * (q2 - 2 * M) + 2 * d) // (5 * P)), (5 * (q2 + 2 * M) + 3 * d) // (5 * P)
    assert i >= 0 and j < len(raw)
    value = np.abs(raw[i : j + 1]).max()
    base = min(abs(raw[peak(raw, t)]) for t in (q1, q2))
    t3 = c.marks[2] if len(c.marks) >= 3 else None
    lo, hi = lead(b.start, t3) if t3 else (None, None)
    return dict(
        file=c.tag,
        C=c.line,
        B=b.line,
        matched=int(bool(p.controls)),
        D=d / M,
        u=p.u / MS,
        weaker=base,
        short_peak=value,
        ratio=value / base,
        C3_peak=abs(raw[peak(raw, tick(t3))]) if t3 else None,
        C3_after_C2=(t3 - c.marks[1]) / MS if t3 else None,
        direct_lo=lo,
        direct_hi=hi,
    )


def threshold(records, field):
    usable = [x[field] for x in records if x[field] is not None]
    summary = dict(tested=len(usable), incomplete=len(records) - len(usable))
    for value in LEVELS:
        summary[f"above_{int(100 * value):02d}"] = sum(x >= value for x in usable)
    return summary


def collect(root):
    ceilings, calibration, known, plants, diagnostic = [], [], [], [], []
    counts = Counter()
    for info, seq, limits in sheets(root, "S04"):
        cohort, file = info["panel"], info["name"]
        if cohort not in {"core", "disputed"}:
            continue
        raw, fs = sf.read(root / "S04" / (file + ".flac"))
        assert fs == FS
        onsets = [z for z in seq if z.focal is False]
        eligible = [z for z in onsets if 1100 * M <= tick(z.start) <= len(raw) * P - 400 * M]
        counts[cohort, "files"] += 1
        counts[cohort, "onsets"] += len(onsets)
        counts[cohort, "eligible"] += len(eligible)
        marks = np.array(sorted(tick(t) for z in seq for t in z.marks), dtype=np.int64)
        if cohort == "core":
            by, masks = scene_set({file: (seq, limits)}, False)
            diagnostic.extend(short(raw, p) for p in panel(by, masks) if p.k == 2)
        for kind in RANGES:
            specs = dict(cohort=cohort, tag=file.split("_")[0], file=file, kind=kind)
            prefix = list(openings(raw, seq, kind))
            templates = [s for _, _, _, _, s in prefix if s]
            for c, a, b, val, _ in prefix:
                calibration.append(
                    dict(**specs, C=c.line, role="wearer" if c.focal else "other", peak=val)
                )
                if val is None or not c.focal:
                    continue
                for z in eligible:
                    if 35 * M <= tick(z.start) - b <= upper(kind, b - a):
                        m = np.array(
                            sorted(
                                tick(t)
                                for x in seq
                                for h, t in enumerate(x.marks)
                                if x.line != c.line or h >= 2
                            )
                        )
                        right = min(measured(raw, x, m)[1] for x in (a, b))
                        known.append(dict(**specs, B=z.line, C=c.line, peak=val, hidden=right))
            for z in eligible:
                t = tick(z.start)
                for label in sweep(raw, t, kind, marks):
                    ceilings.append(dict(**specs, B=z.line, **label))
                plants.append(
                    dict(
                        **specs,
                        B=z.line,
                        donors=len(templates),
                        **plant(raw, t, z.line, templates, kind, marks),
                    )
                )
    print(counts)
    return ceilings, calibration, known, plants, diagnostic


def summaries(ceilings, calibration, known):
    for cohort in ("core", "disputed"):
        for kind in RANGES:
            for label, records, key in [
                *((s, [r for r in ceilings if r["mask"] == s], "peak") for s in MASKS),
                *(
                    (s, [r for r in calibration if r["role"] == s], "peak")
                    for s in ("wearer", "other")
                ),
                ("overlap", known, "peak"),
                ("hidden", known, "hidden"),
            ]:
                block = [r for r in records if r["kind"] == kind and r["cohort"] == cohort]
                yield dict(
                    cohort=cohort,
                    kind=kind,
                    check=label,
                    tags=len({r["tag"] for r in block}),
                    files=len({r["file"] for r in block}),
                    **threshold(block, key),
                )


def run(root, out):
    ceilings, calibration, known, plants, diagnostic = collect(root)
    write(out, "fragment_limits", ceilings)
    write(out, "fragment_openings", calibration)
    write(out, "fragment_known", known)
    write(out, "fragment_plants", plants)
    write(out, "fragment_summary", summaries(ceilings, calibration, known))
    write(out, "fragment_short", diagnostic)


if __name__ == "__main__":
    cmd = ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
