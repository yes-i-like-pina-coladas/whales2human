"""Independent exhaustive lost-mark enumeration for the weight bound."""

import csv
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np

import fixed
import records
import windows
from records import MS, S
from verify_first import GRID, shared


def recalculate(root):
    tags = records.timelines(records.inputs(root, {"S19A"})["S19A"][0])
    wear = records.wear_times()
    rows = []
    for w in windows.first_windows(fixed.choose(tags, wear), "stagger"):
        c = fixed.label(tags[w.tag], wear, w).c
        if w.kind == "near" and c and c.t > w.b.t:
            rows.append((w.a, w.b, c))
    flat = {x.line: x for seq in rows for x in seq}
    for r in (2, 10):
        contested = sorted(
            (x.line, j + 1)
            for x in flat.values()
            for j in range(x.n)
            if shared(tags[x.tag], x, j, r)
        )
        counts = Counter()
        for mask in range(1 << len(contested)):
            removed = {key for i, key in enumerate(contested) if (mask >> i) & 1}
            columns = []
            edited = []
            used = []
            for triple in rows:
                openings = []
                for x in triple:
                    keep = [i for i in range(1, x.n + 1) if (x.line, i) not in removed]
                    if len(keep) < 3:
                        raise ValueError("short")
                    i, j = keep[:2]
                    if i != 1 or j != 2:
                        edited.append(f"{x.line}.{i}.{j}")
                    openings.append((x.clicks[i - 1], x.clicks[j - 1]))
                (a, u), (b, v), (c, z) = openings
                if z - c > 200 * MS and (c + 185 * MS - max(u, v)) * 1450 > 30 * S:
                    used.append(triple[0].line)
                    columns.append((u - a, v - b, z - c))
            counts[",".join(edited) or "-", tuple(used), tuple(columns)] += 1
        for (changes, used, cases), n in counts.items():
            yield r, changes, n, used, cases


def verify(root, path):
    with open(path) as src:
        head, *rows = csv.reader(src, delimiter="\t")
    trials = Counter()
    for r, changes, n, used, cases in recalculate(root):
        trials[r] += n
        (record,) = [x for x in rows if x[:2] == [str(r), changes]]
        rows.remove(record)
        if record[2:5] != [str(n), ",".join(map(str, used)), str(len(used))]:
            raise AssertionError(record)
        v = Fraction(record[5])
        if not 0 <= v <= 1:
            raise AssertionError(v)
        grid = np.linspace(0, 1, GRID + 1)
        vals = np.zeros_like(grid)
        approximate = 0
        total = Fraction(0)
        for a, b, y in cases:
            vals += np.abs(y / MS - np.maximum(200, (a / MS - b / MS) * grid + b / MS))
            approximate += abs(a - b) / MS
            total += abs(y - max(200 * MS, b + v * (a - b)))
        vals /= len(cases)
        best = float(total / len(cases) / MS)
        if not -1e-8 <= min(vals) - best <= approximate / (2 * GRID * len(cases)) + 1e-8:
            raise AssertionError("dense check")
        expected = (vals[0], best, vals[0] - best, min(vals[0], vals[-1]) - best)
        if not np.allclose(list(map(float, record[6:])), expected, rtol=0, atol=0.00000051):
            raise AssertionError((expected, record))
    if rows:
        raise AssertionError("extra entries")
    print(
        "Weight limits verified with", trials[2], "and", trials[10], "independent deletion subsets."
    )


if __name__ == "__main__":
    verify(Path(sys.argv[1]), Path(__file__).parent / "first-checks" / "limits.txt")
