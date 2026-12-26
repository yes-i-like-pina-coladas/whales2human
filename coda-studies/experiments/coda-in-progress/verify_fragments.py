"""Threshold-first, first-peak-first check of fragment bounds with a separate XLS reader."""

import argparse
import csv
from decimal import Decimal
from pathlib import Path

import numpy as np
import soundfile
import xlrd

A = 10**6  # millionths of a sample
MS = 60 * A
WIDTH = 2 * MS


def match(t, kind, first, second):
    # Given an earlier peak q and y = t-q, feasible t-C2 = h satisfies
    # y-2-Dmax <= h <= y+2-Dmin, and 7 h <= 2(y+2) on long openings.
    if len(first) == 0 or len(second) == 0:
        return None
    d, D = {"long": (300, 600), "middle": (100, 600), "broad": (30, 700)}[kind]
    y = t - first * A
    lo = np.maximum(35 * MS, y - WIDTH - D * MS)
    hi = np.minimum(350 * MS, y + WIDTH - d * MS)
    if kind == "long":
        hi = np.minimum(np.minimum(hi, 240 * MS), 2 * (y + WIDTH) // 7)
    j = np.searchsorted(second * A, t - hi - WIDTH)
    valid = np.flatnonzero(
        (lo <= hi) & (j < len(second)) & (second[j.clip(max=len(second) - 1)] * A <= t - lo + WIDTH)
    )
    if len(valid):
        # q2 lower endpoints are monotone in q1.
        i = valid[0]
        return int(second[j[i]]), int(first[i])


def check(b, r, t, start, y, active):
    if r["sample1"]:
        i, j = int(r["sample1"]), int(r["sample2"])
        level = min(y[i - start], y[j - start])
        assert abs(level - float(r["peak"])) < 5.01e-9
    else:
        level = 0.0
    options = {
        "any": [(0, 0)],
        "both15": [(15, 15)],
        "both5": [(5, 5)],
        "one15": [(0, 15), (15, 0)],
    }
    for equality in [True, False]:
        chosen = y >= level if equality else y > level
        candidates = {m: np.flatnonzero(chosen & active[m]) + start for m in active}
        ok = [match(t, r["kind"], candidates[x], candidates[z]) for x, z in options[r["mask"]]]
        best = min((pair for pair in ok if pair), default=None)
        if equality and level > 0:
            assert best == (j, i), (b, r, best)
        elif not equality:
            assert best is None, (b, r, best)


def run(root, results):
    with open(results / "fragment_limits.tsv") as src:
        items = {}
        for r in csv.DictReader(src, delimiter="\t"):
            key = (int(r["B"]), r["kind"], r["mask"])
            assert key not in items
            items[key] = r
    count, files, total = 0, 0, len(items)
    for k, path in enumerate(sorted((root / "S04").glob("*.xls")), 1):
        if path.stem in ("sw140b_Coda_19", "sw140b_Coda_21", "sw140b_Coda_26"):
            continue
        book = xlrd.open_workbook(str(path)).sheet_by_index(0)
        data = [book.row_values(i) for i in range(1, book.nrows)]
        if any(r[1] not in (0, 1) for r in data):
            continue
        seq = {
            k * 10000 + i: [int(round(Decimal(str(v)) * 10**9)) * 60 for v in x[4:] if v != ""]
            for i, x in enumerate(data, 2)
        }
        raw, fs = soundfile.read(path.with_suffix(".flac"))
        assert fs == 60000
        files += 1
        for line, row in zip(seq, data, strict=True):
            t = seq[line][0]
            if row[1] or t < 1100 * MS or t + 400 * MS > len(raw) * A:
                continue
            count += 1
            start, stop = t // A - 66000, t // A + 1
            y = abs(raw[start:stop])
            active = {m: np.ones(len(y), dtype=bool) for m in (0, 5, 15)}
            for times in seq.values():
                for x in times:
                    for m in (5, 15):
                        a, z = (x - m * MS + A - 1) // A, (x + m * MS) // A
                        if z >= start and a < stop:
                            active[m][max(a - start, 0) : z + 1 - start] = False
            for kind in ("long", "middle", "broad"):
                for mask in ("any", "both5", "both15", "one15"):
                    r = items.pop((line, kind, mask))
                    assert r["file"] == path.stem
                    check(line, r, t, start, y, active)
    assert not items
    print(files, "files,", count, "onsets,", total, "maxima and tie locations verified")


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("results", type=Path)
    args = cmd.parse_args()
    run(args.data, args.results)
