"""Whole-file existence bounds. No cue, forecast or listed incoming row required."""

import argparse
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.ndimage import maximum_filter1d
from scipy.signal import firwin, oaconvolve
import soundfile as sf

from archive import sheets
from fragments import M, P, openings, tick
from pending import write
from verify_fragments import match


def distances(q, marks):
    if not len(marks):
        return np.full(len(q), 10**18, dtype=np.int64)
    k = np.searchsorted(marks, q * P)
    left = q * P - marks[(k - 1).clip(min=0)]
    right = q * P - marks[k.clip(max=len(marks) - 1)]
    return np.where(abs(left) <= abs(right), left, right)


def possible(q, first, window):
    # For every q2, count whether any allowed q1 precedes it.
    a, b = window
    return np.searchsorted(first, q - a, side="right") > np.searchsorted(first, q - b)


def check(q, dist, window):
    table = {}
    anypair = possible(q, q, window)
    table["q2_samples"] = int(anypair.sum())
    for m in (5, 15, 25, 50):
        include = dist > m * M
        mask = possible(q, q[include], window)
        table[f"both{m}"] = int(np.sum(mask & include))
        if m != 5:
            table[f"one{m}"] = int(np.sum(mask | (include & anypair)))
    table["single_max_ms"] = dist.max() / M if len(q) else None
    return table


def joint(q, signed, window):
    d = np.abs(signed)
    a, b = window
    # Compute the largest available previous distance in each admissible range.
    # A deque retains the best still-eligible first sample.
    from collections import deque

    queue = deque()
    best, j, left = -1, None, 0
    for i, second in enumerate(q):
        while left < i and q[left] <= second - a:
            while queue and d[queue[-1]] <= d[left]:
                queue.pop()
            queue.append(left)
            left += 1
        while queue and q[queue[0]] < second - b:
            queue.popleft()
        if queue:
            value = min(d[i], d[queue[0]])
            if value > best:
                best, j = value, i
    out = dict(joint_ms=None, q1=None, q2=None, lag1=None, lag2=None)
    higher = q[d > best]
    assert not np.any(possible(higher, higher, window))
    if j is not None:
        i = np.flatnonzero((q >= q[j] - b) & (q <= q[j] - a) & (d >= best))[0]
        assert np.any(possible(q[d >= best], q[d >= best], window))
        out.update(
            joint_ms=best / M, q1=int(q[i]), q2=int(q[j]), lag1=signed[i] / M, lag2=signed[j] / M
        )
    return out


def audit_starts(ts, q, signed, mask_min, lo, hi):
    mask = abs(signed) > mask_min * M
    hits = q[mask]
    away = q[mask & ((signed < lo * M) | (signed > hi * M))]
    for b, t in ts.items():

        def cut(x):
            return x[np.searchsorted(x, t // P - 66000) : np.searchsorted(x, t // P + 1)]

        keep, exclude = cut(hits), cut(away)

        def eligible(x, y):
            return int(match(t * 20, "broad", x, y) is not None)

        if eligible(keep, keep):
            yield dict(
                B=b,
                one_outside=max(eligible(keep, exclude), eligible(exclude, keep)),
                both_outside=eligible(exclude, exclude),
            )


def calibration(seq, openings_list, ts, q):
    for c, a, b, _, _ in openings_list:
        if not c.focal:
            continue
        hidden = np.array(
            sorted(
                tick(x) for v in seq for j, x in enumerate(v.marks) if v.line != c.line or j >= 2
            )
        )
        points = [q[abs(q * P - t) <= 2 * M] for t in (a, b)]
        clearance = [abs(distances(z, hidden)) for z in points]
        row = dict(C=c.line, overlaps=sum(35 * M <= t - b <= 350 * M for t in ts.values()))
        for mask in (-1, 5, 15, 25, 50):
            seen = [bool(np.any(d > mask * M)) for d in clearance]
            if mask < 0:
                row["raw"] = int(all(seen))
            else:
                row[f"both{mask}"] = int(all(seen))
                if mask > 5:
                    row[f"one{mask}"] = int(row["raw"] and any(seen))
        yield row


def run(root, out):
    info, examples, cal = [], [], []
    fir = firwin(121, (5000, 22000), pass_zero=False, window="hamming", fs=60000)
    for sheet, seq, _ in sheets(root, "S04"):
        cohort, name = sheet["panel"], sheet["name"]
        if cohort not in ("core", "disputed"):
            continue
        raw, fs = sf.read(root / "S04" / (name + ".flac"))
        assert fs == 60000
        band = maximum_filter1d(abs(oaconvolve(raw, fir, mode="same")), 481, mode="constant")
        ts = {
            r.line: tick(r.start)
            for r in seq
            if r.focal is False and 1100 * M <= tick(r.start) <= len(raw) * P - 400 * M
        }
        marks = np.array(sorted(tick(x) for r in seq for x in r.marks))
        known = list(openings(raw, seq, "broad"))
        for level in ("30", "50", "10", "10_band"):
            specs = dict(cohort=cohort, file=name, level=level)
            q = np.flatnonzero(abs(raw) >= int(level[:2]) / 100)
            if level == "10_band":
                q = q[band[q] >= 0.10]
            signed = distances(q, marks)
            cal.extend(dict(**specs, **row) for row in calibration(seq, known, ts, q))
            if level in ("30", "10_band"):
                args = (5, 5, 8) if level == "30" else (15, 12, 18)
                examples.extend(dict(**specs, **row) for row in audit_starts(ts, q, signed, *args))
            buckets = Counter()
            for u, v in [(5, 8), (8, 12), (12, 18), (18, 25), (25, 50)]:
                buckets[f"late{v}"] = int(np.sum((signed > u * M) & (signed <= v * M)))
            buckets["later"] = int((signed > 50 * M).sum())
            buckets["early"] = int((signed < -5 * M).sum())
            assert sum(buckets.values()) == np.sum(abs(signed) > 5 * M)
            for label, window in [("broad", (26 * 60, 704 * 60)), ("middle", (96 * 60, 604 * 60))]:
                info.append(
                    dict(
                        **specs,
                        kind=label,
                        samples=len(q),
                        **buckets,
                        **check(q, abs(signed), window),
                        **joint(q, signed, window),
                    )
                )
        del raw, band
    write(out, "no_cue", info)
    write(out, "no_cue_starts", examples)
    write(out, "no_cue_known", cal)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
