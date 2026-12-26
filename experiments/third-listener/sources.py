"""Other simultaneous views and sensitivity to within-click pulse separations."""

import sys
import csv
from collections import Counter
from itertools import combinations
from pathlib import Path
import numpy as np
from social import build, read, conflicts, sensors, S, F
from common import fmt


def ipis(root):
    d = {}
    with (root / "S19A" / F).open(encoding="utf-8-sig", newline="") as f:
        for i, r in enumerate(csv.DictReader(f), 2):
            values = [float(r["IPI" + str(k)] or "nan") for k in range(1, 5)]
            use = [x for x in values if 1 <= x <= 10]
            if len(use) >= 3:
                d[i] = np.median(use)
    return d


def check(rows, wear, values, bad, tracks):
    lookup = {c.i: (c, g) for g in wear.values() for c in g}
    tally = Counter()
    for r in rows:
        a, seq = lookup[r.a]
        tag = a.tag
        assert lookup[r.b][0].tag == tag
        prior = [
            c
            for c in seq
            if c.focal == "1.0"
            and c.good
            and c.i not in bad
            and 0 <= c.t
            and c.end < tracks[tag][-1] * S
            and 0 < a.t - c.t <= 30 * S
        ]
        ov = r.j[0]
        tally[ov, "all"] += 1
        if r.a in values and r.b in values:
            tally[ov, "two measurable"] += 1
            if abs(values[r.a] - values[r.b]) > 0.3:
                tally[ov, "two separated"] += 1
        if not prior:
            continue
        tally[ov, "ref"] += 1
        ids = [r.a, r.b, prior[-1].i]
        if all(i in values for i in ids):
            tally[ov, "triple"] += 1
            m = min(abs(values[i] - values[j]) for i, j in combinations(ids, 2))
            for cutoff in (0.15, 0.30):
                tally[ov, cutoff] += int(m > cutoff + 1e-10)
    print("IPI counts", dict(tally))


def show(rows, role=False):
    for tag in sorted(set(r.tag for r in rows)):
        data = [r for r in rows if r.tag == tag]
        print(
            tag,
            "separate,overlap count and outcome sum",
            [
                (
                    sum(r.j[0] == ov for r in data),
                    fmt(sum(r.y for r in data if r.j[0] == ov)),
                )
                for ov in (0, 1)
            ],
        )
    if role:
        print("total C turn counts", Counter((r.j[0], r.y) for r in rows))


if __name__ == "__main__":
    root = Path(sys.argv[1])
    role = read(root, 0)
    wear = read(root, 2)
    bad = conflicts(wear)
    values = ipis(root)
    tracks = sensors(root)
    print("original")
    check(build(wear, tracks), wear, values, bad, tracks)
    for tags in ("106b 114a 119b 078c 090a 091b 100b".split(), ["078b"]):
        print("alternate", tags)
        other = sensors(root / "secondary", tags)
        show(build(role, tags=tags), True)
        rows = build(wear, other, tags=tags)
        show(rows)
        check(rows, wear, values, bad, other)
