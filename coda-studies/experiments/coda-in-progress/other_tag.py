"""Audit an unmatched exchange with two tags and the limits of worksheet coverage."""

import argparse
from collections import Counter
from pathlib import Path
from statistics import median

import numpy as np
from scipy.ndimage import maximum_filter1d
from scipy.signal import firwin, oaconvolve
import soundfile as sf

from archive import sheets
from clock import lead
from fragments import M, P, tick
from pending import MS, S, write
from unlisted import distances

FIR = firwin(121, (5000, 22000), pass_zero=False, window="hamming", fs=60000)
TARGETS = (10014, 10015)
LINKS = {"sw140a_Coda_15": ("sw140b_Coda_19", 1190), "sw140a_Coda_16": ("sw140b_Coda_21", -18280)}


def gaps(x):
    return [(v - u) / MS for u, v in zip(x.marks, x.marks[1:])]


def offset(a, b, base):
    targets = [x for x in a if x.line in TARGETS]
    select = [
        y
        for y in b
        if len(y.marks) >= 4
        and not any(abs(abs(y.start - x.start) - abs(base) * MS) <= 30 * MS for x in targets)
    ]
    vals = []
    for lag in (abs(base), -abs(base)):
        matches = [
            (y.start - x.start) / MS
            for x in a
            if x.line not in TARGETS and len(x.marks) >= 4
            for y in select
            if abs(y.start - x.start - lag * MS) <= 30 * MS
            and all(abs(u - v) <= 4 for u, v in zip(gaps(x)[:2], gaps(y)[:2]))
        ]
        vals.append(matches)
    best = max(vals, key=len)
    return dict(
        pos=len(vals[0]),
        neg=len(vals[1]),
        used_fallback=int(len(best) < 3),
        offset=median(best) if len(best) >= 3 else base,
    )


def connect(a, b, off, shift):
    matches = [
        (x, y)
        for x in a
        for y in b
        if min(len(x.marks), len(y.marks)) >= 2
        and abs((y.start - x.start) / MS + shift - off) <= 15
        and abs((y.marks[1] - y.start) - (x.marks[1] - x.start)) <= 2 * MS
    ]
    c1, c2 = Counter(x.line for x, y in matches), Counter(y.line for x, y in matches)
    return [(x, y) for x, y in matches if c1[x.line] == c2[y.line] == 1], c1, c2


def measure(row, j, raw, seq):
    if j >= len(row.marks):
        return None
    t = row.marks[j]
    q = round(t * 60000 / S)
    if q < 180 or q + 180 >= len(raw):
        return None
    part = raw[q - 120 : q + 121]
    z = abs(part - part.mean())
    if not z.max():
        return None
    x = int(z.argmax())
    h = int(np.flatnonzero(z >= 0.3 * z.max())[0])
    return dict(
        mark=t / MS,
        peak=(q + x - 120) / 60,
        crossing=(q + h - 120) / 60,
        amplitude=abs(part).max(),
        clip=int(abs(raw[q - 180 : q + 181]).max() >= 0.999),
        other=int(any(abs(v - t) <= 6 * MS for c in seq if c.line != row.line for v in c.marks)),
    )


def projected(at, raw, y, floor, marks):
    def lookup(center):
        a, b = int(np.ceil((center - 15) * 60)), int(np.floor((center + 15) * 60))
        if a < 0 or b >= len(y):
            return None
        return int(a + abs(y[a : b + 1]).argmax())

    j = lookup(at)
    if j is None or j < 120 or j + 120 >= len(y):
        return dict(
            peak_ms=None,
            offset_ms=None,
            bline=None,
            order=None,
            error_ms=None,
            raw=None,
            ratio=None,
            windows=0,
            rank=None,
        )
    decoy = [lookup(at + u) for u in (-200, -120, -80, -40, 40, 80, 120, 200)]
    other = [q for q in decoy if q is not None]
    z, c, k = min(marks, key=lambda x: (abs(x[0] - j / 60), x[0]))
    return dict(
        peak_ms=j / 60,
        offset_ms=j / 60 - at,
        bline=c,
        order=k,
        error_ms=j / 60 - z,
        raw=abs(raw[j - 120 : j + 121]).max(),
        ratio=abs(y[j]) / floor,
        windows=len(other) + 1,
        rank=1 + sum(abs(y[q]) >= abs(y[j]) for q in other),
    )


def link_eval(name, a, other, b, raw, far, off, window, log):
    known = {}
    for shift in (0, -500, 500, -1000, 1000, -2000, 2000, -5000, 5000):
        pairs, n, m = connect(a, b, off["offset"], shift)
        log["offset_check"].append(
            dict(
                a=name,
                b=other,
                **off,
                shift=shift,
                a_rows=len(a),
                b_rows=len(b),
                alternatives=sum(n.values()),
                unique=len(pairs),
                ambiguous_a=sum(x > 1 for x in n.values()),
                ambiguous_b=sum(x > 1 for x in m.values()),
            )
        )
        if shift:
            continue
        known = {x.line: y for x, y in pairs}
        for x in a:
            z = known.get(x.line)
            log["offset_links"].append(
                dict(
                    a=name,
                    A=x.line,
                    alternatives=n[x.line],
                    B=z.line if z else None,
                    focal_a=x.focal,
                    focal_b=z.focal if z else None,
                )
            )
        for x, z in pairs:
            row = dict(a=name, A=x.line, B=z.line)
            gaps_by = []
            for j in range(3):
                left, right = measure(x, j, raw, a), measure(z, j, far, b)
                if left is None or right is None:
                    break
                offsets = {k: right[k] - left[k] for k in ("mark", "peak", "crossing")}
                log["offset_marks"].append(
                    dict(
                        **row,
                        click=j + 1,
                        **{k + "_offset_ms": v for k, v in offsets.items()},
                        **{"a_" + k: left[k] for k in ("amplitude", "clip", "other")},
                        **{"b_" + k: right[k] for k in ("amplitude", "clip", "other")},
                    )
                )
                gaps_by.append(offsets)
            if len(gaps_by) == 3:
                u, v, w = gaps_by
                log["offset_errors"].append(dict(**row, **{k: w[k] - (u[k] + v[k]) / 2 for k in w}))
    events = []
    for x in a:
        if x.line not in TARGETS:
            continue
        companion = known.get(x.line)
        for j, t in enumerate(x.marks[:3]):
            pick = projected(t / MS + off["offset"], *window)
            log["projected"].append(dict(A=x.line, click=j + 1, **pick))
            if (x.line, j) in ((10014, 2), (10015, 0)):
                events.append(
                    (
                        x.line,
                        measure(x, j, raw, a),
                        measure(companion, j, far, b) if companion else None,
                        pick,
                    )
                )
    if events:
        (c, ca, cb, cp), (d, da, db, dp) = sorted(events)
        for source, u, v, keys in [
            ("a", ca, da, ("mark", "peak", "crossing")),
            ("b", cb, db, ("mark", "peak", "crossing")),
            ("projection", cp, dp, ("peak_ms",)),
        ]:
            if u and v:
                for k in keys:
                    if u[k] is None or v[k] is None:
                        continue
                    wait = u[k] - v[k]
                    low = lead(0, (wait - 7) * MS)[0]
                    high = lead(0, (wait + 7) * MS)[1]
                    log["second_view"].append(
                        dict(
                            C=c,
                            B=d,
                            side=source,
                            method=k,
                            wait=wait,
                            extra_pulse_lo=low,
                            extra_pulse_hi=high,
                        )
                    )


def omitted(raw, seq, window, specs, log):
    y = abs(oaconvolve(raw, FIR, mode="same"))
    band = maximum_filter1d(y, 481, mode="constant")
    marks = np.array(sorted(tick(x) for r in seq for x in r.marks))
    for label in ("30", "10_band"):
        q = np.flatnonzero(abs(raw) >= int(label[:2]) / 100)
        if label == "10_band":
            q = q[band[q] >= 0.10]
        q = q[abs(distances(q, marks)) > 50 * M]
        chunks = np.split(q, np.flatnonzero(np.diff(q) > 1200) + 1) if len(q) else []
        times = np.array([int(z[abs(raw[z]).argmax()]) for z in chunks], dtype=np.int64)
        rel = distances(times, marks)
        before = int((times * P < marks[0]).sum())
        after = int((times * P > marks[-1]).sum())
        count = 0
        for index, (z, i, delta) in enumerate(zip(chunks, times, rel, strict=True)):
            dt = abs(times - i)
            if np.any((26 * 60 <= dt) & (dt <= 704 * 60)):
                count += 1
                log["clusters"].append(
                    dict(
                        **specs,
                        level=label,
                        cluster=index + 1,
                        sample=i,
                        span_ms=(z[-1] - z[0]) / 60,
                        raw=abs(raw[i]),
                        band=band[i],
                        ratio=band[i] / abs(raw[i]),
                        nearest_ms=(i * P - delta) / M,
                        lag_ms=delta / M,
                    )
                )
                if window:
                    record = projected(i / 60 + specs["offset"], *window)
                    log["cluster_links"].append(
                        dict(file=specs["file"], level=label, cluster=index + 1, **record)
                    )
        log["coverage"].append(
            dict(
                **specs,
                level=label,
                clusters=len(times),
                before=before,
                in_span=len(times) - before - after,
                after=after,
                paired=count,
            )
        )


def analyze(root, tab, name, log):
    cohort, seq = tab[name]
    if cohort not in ("core", "disputed"):
        return
    raw, fs = sf.read(root / "S04" / (name + ".flac"))
    assert fs == 60000
    spec = dict(file=name, cohort=cohort, offset=None)
    window = None
    if name in LINKS:
        other, base = LINKS[name]
        b = tab[other][1]
        far, fs = sf.read(root / "S04" / (other + ".flac"))
        assert fs == 60000
        band = oaconvolve(far, FIR, mode="same")
        window = (
            far,
            band,
            np.median(abs(band)),
            [(x / MS, row.line, i + 1) for row in b for i, x in enumerate(row.marks)],
        )
        off = offset(seq, b, base)
        spec["offset"] = off["offset"]
        link_eval(name, seq, other, b, raw, far, off, window, log)
    omitted(raw, seq, window, spec, log)


def run(root, out):
    log = {
        key: []
        for key in (
            "offset_check",
            "offset_links",
            "offset_marks",
            "offset_errors",
            "second_view",
            "projected",
            "coverage",
            "clusters",
            "cluster_links",
        )
    }
    tab = {s["name"]: (s["panel"], seq) for s, seq, _ in sheets(root, "S04")}
    for name in tab:
        analyze(root, tab, name, log)
    for name, rows in log.items():
        write(out, name, rows)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
