"""Assess click-band levels at every position that could support an unlisted pair."""

import argparse
from collections import defaultdict
import csv
from pathlib import Path

import numpy as np
from scipy.signal import firwin, oaconvolve
import soundfile as sf

from archive import sheets
from fragments import M, P, nearby, openings, samples, tick
from pending import write
from sound import BANDS, FS
from verify_fragments import match


def envelope(y, q):
    return float(np.abs(y[q - 240 : q + 241]).max())


def filtered_limit(t, y, sites):
    # At raw threshold crossings, test successively higher filtered levels.
    value = np.array([envelope(y, int(q)) for q in sites])
    levels = sorted(set(value))
    start, end = -1, len(levels)
    while end - start > 1:
        mid = (start + end) // 2
        keep = sites[value >= levels[mid]]
        if match(t * 20, "broad", keep, keep):
            start = mid
        else:
            end = mid
    return levels[start] if start >= 0 else 0.0


def run(root, out):
    inputs = defaultdict(list)
    with open(out / "fragment_limits.tsv") as src:
        for r in csv.DictReader(src, delimiter="\t"):
            if r["kind"] == "broad" and r["mask"] in ("both5", "both15"):
                inputs[r["file"]].append(r)
    examples = []
    summary = defaultdict(list)
    for info, seq, _ in sheets(root, "S04"):
        cohort, name = info["panel"], info["name"]
        if cohort not in ("core", "disputed"):
            continue
        rows = inputs.pop(name, [])
        raw, fs = sf.read(root / "S04" / (name + ".flac"))
        assert fs == FS
        marks = np.array(sorted(tick(x) for r in seq for x in r.marks))
        ts = {
            r.line: tick(r.start)
            for r in seq
            if r.focal is False and 1100 * M <= tick(r.start) <= len(raw) * P - 400 * M
        }
        assert len(rows) == len(ts) * 2
        known = list(openings(raw, seq, "broad"))
        for band, limits in BANDS.items():
            fir = firwin(121, limits, pass_zero=False, window="hamming", fs=FS)
            y = oaconvolve(raw, fir, mode="same")
            for cutoff in (0.10, 0.30):
                for r in rows:
                    t = ts[int(r["B"])]
                    mask = r["mask"]
                    stat = summary[cohort, band, cutoff, mask]
                    if float(r["peak"]) < cutoff:
                        stat.append(None)
                        continue
                    a, h = int(r["sample1"]), int(r["sample2"])
                    i, j = t // P - 66000, t // P
                    sites = np.flatnonzero(abs(raw[i:j]) >= cutoff) + i
                    sites = sites[nearby(sites * P, marks) > (15 if mask == "both15" else 5) * M]
                    assert a in sites and h in sites
                    best = filtered_limit(t, y, sites)
                    stat.append(best)
                    q1, q2 = (marks[np.argmin(abs(marks - x * P))] for x in (a, h))
                    examples.append(
                        dict(
                            cohort=cohort,
                            file=name,
                            B=r["B"],
                            mask=mask,
                            raw=cutoff,
                            band=band,
                            first_ms=(a * P - q1) / M,
                            second_ms=(h * P - q2) / M,
                            first_peak=envelope(y, a),
                            second_peak=envelope(y, h),
                            best=best,
                        )
                    )
                for c, a, b, val, _ in known:
                    score = None
                    if val is not None and val >= cutoff:
                        score = min(abs(y[slice(*samples(x))]).max() for x in (a, b))
                    summary[cohort, band, cutoff, "wearer" if c.focal else "other"].append(score)
                    if c.focal:
                        for t in ts.values():
                            if 35 * M <= t - b <= 350 * M:
                                summary[cohort, band, cutoff, "overlap"].append(score)
            del y
    assert not inputs
    write(out, "filtered_examples", examples)
    rows = []
    for (cohort, band, cutoff, status), seq in sorted(summary.items()):
        ok = [x for x in seq if x is not None]
        rows.append(
            dict(
                cohort=cohort,
                band=band,
                raw=cutoff,
                check=status,
                n=len(seq),
                at_raw=len(ok),
                at_01=sum(x >= 0.01 for x in ok),
                at_03=sum(x >= 0.03 for x in ok),
                at_10=sum(x >= 0.10 for x in ok),
                max_filtered=max(ok, default=None),
            )
        )
    write(out, "filtered_summary", rows)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("results", type=Path)
    args = cmd.parse_args()
    run(args.data, args.results)
