"""Recheck the direct and surface challenges for each unthinned pair and both starter directions."""

import csv
import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import ceil, floor
from pathlib import Path

import numpy as np
from scipy.io import loadmat

import fixed
import records


def alternatives(tape, x, trim):
    slots = []
    for t in x.clicks:
        disputed = trim and any(
            abs(t - q) <= 10 * records.MS for r in tape.calls if r.line != x.line for q in r.clicks
        )
        slots.append((t, None) if disputed else (t,))
    return [s for cols in product(*slots) if len(s := tuple(v for v in cols if v is not None)) >= 3]


def cap(lag, sound, ear, body):
    us = F(ear - sound + 15 * records.MS, records.S)
    u = lag + max(us / F("1.0001"), us / F("0.9999"))
    if u < 0:
        return 1000 * (u + F(body, 1435))
    return 1000 * (1465 * u + body) / 1435


def verify(root):
    sources = records.inputs(root, {"S06", "S19A"})
    tags = records.timelines(sources["S19A"][0])
    mask = records.wear_times()
    roster = fixed.choose(tags, mask)
    with (Path(__file__).parent / "pair-path.txt").open() as f:
        h1, h2, *lines = csv.reader(f, delimiter="\t")
    report = Counter(tuple(r) for r in lines)
    assert len(roster) == 117

    def verifyrow(kind, *row):
        k = (kind, *(f"{float(v):.6f}" if isinstance(v, F) else str(v) for v in row))
        if report[k] != 1 or len(k) != len(h1 if kind == "PAIR" else h2):
            raise AssertionError(k)
        del report[k]

    sensors = {}
    for path in sources["S06"]:
        z = loadmat(path, variable_names=["fs", "p"], squeeze_me=True)
        sensors[path.name[5:9]] = (F(z["fs"]), z["p"])
    tables = defaultdict(list)
    n = 0
    for w in roster:
        tape = tags[w.tag]
        c = fixed.label(tape, mask, w).c
        post = int(c is not None and c.t > w.b.t)
        fs, z = sensors[w.tag]
        for trim in [0, 1]:
            aa = alternatives(tape, w.a, trim)
            bb = alternatives(tape, w.b, trim)
            n += len(aa) * len(bb)
            for h in (0, 1, 10, 30, 60):
                lag = F(0)
                if h:
                    start = w.a.t // records.S - 2 - h
                    stop = ceil(F(max(w.a.end, w.b.end), records.S)) + 2 + h
                    i, j = floor(start * fs), ceil(stop * fs)
                    ok = (
                        w.tag != "091a"
                        and mask[w.tag][0] <= start * records.S
                        and stop * records.S < mask[w.tag][1]
                        and 0 <= i <= j < len(z)
                    )
                    if ok and np.all(np.isfinite(z[i : j + 1])):
                        m = F(float(np.max(z[i : j + 1]))) + F(144, 25)
                        lag = 2 * max(F(0), m) / 1435
                    else:
                        lag = None
                for d in [0, 20, 30]:
                    scores = None
                    if lag is not None:
                        scores = [
                            max(cap(lag, x[k], y[0], d) for x, y in product(xs, ys))
                            for xs, ys in [(aa, bb), (bb, aa)]
                            for k in (0, 1, -1)
                        ]
                    if d == 20:
                        verifyrow(
                            "PAIR",
                            w.kind,
                            w.tag,
                            w.a.line,
                            w.b.line,
                            post,
                            trim,
                            h,
                            *([lag * 1000, *scores] if scores is not None else ["NA"] * 7),
                        )
                    tables[w.kind, d, trim, h].append(
                        (w.tag, post, None if scores is None else max(scores[1], scores[4]))
                    )
    for key, rows in tables.items():
        valid = [s for s in rows if s[2] is not None]
        stats = []
        for subset in [valid, [r for r in valid if r[1]]]:
            stats.append(len(subset))
            if subset is valid:
                stats.append(len(rows) - len(valid))
            stats.append(len(set(t for t, _, _ in subset)))
            stats += [sum(v < lim for _, _, v in subset) for lim in (0, 100)]
        verifyrow("COUNT", *key, *stats)
    assert not report and len(lines) == 1260
    print(
        len(roster),
        "pair windows,",
        n,
        "retained pairs including repetitions,",
        len(lines),
        "rows verified.",
    )


if __name__ == "__main__":
    verify(Path(sys.argv[1]))
