"""Verify the first-gap weight bound under uncertain marks of the near response rows.

Uses a superset of the advertised assignment choices, conditional on their
invariant roster. See weight-limits.md and credit-results.md.
"""

import csv
import sys
from collections import Counter
from itertools import product
from math import prod
from pathlib import Path

import credit
import first_interval as f
from first_weight import optimize


def choices(x, shared):
    """First and second retained locations and multiplicity, original indices."""
    n = sum((x.line, j + 1) in shared for j in range(x.n))
    if not x.complete or x.n - n < 3:
        raise ValueError(f"review minimum length for {x.line}")
    possibilities = Counter()
    for bits in product((False, True), repeat=n):
        opt = iter(bits)
        kept = [j for j in range(1, x.n + 1) if (x.line, j) not in shared or next(opt)]
        possibilities[tuple(kept[:2])] += 1
    return possibilities


def check_selection(path):
    totals = Counter()
    counts = Counter()
    with path.open() as src:
        head, *rows = csv.reader(src, delimiter="\t")
    for row in rows:
        k = tuple(row[1:3])
        if row[0] == "TOTAL":
            if int(row[4]):
                raise ValueError("unsupported assignments")
            totals[k] += int(row[3])
        elif row[0] == "CELL":
            if int(row[head.index("common_rows_changed")]):
                raise ValueError("the common roster is not fixed")
            counts[k] += int(row[-1])
    if counts != totals or len(totals) != 5:
        raise ValueError("incomplete joint check")


def run(data, wear):
    panel = list(credit.Q.panel(data.values(), wear, "stagger", True))
    source = [(a, b, c) for arm, a, b, c, k in panel if arm == "near" and c and c.start > b.start]
    rows = {r.line: r for seq in source for r in seq}

    def matrices(radius):
        marks = {z for group in credit.components(data, radius) for z in group}
        by_row = {k: choices(r, marks) for k, r in rows.items()}
        for entry in product(*(out.items() for out in by_row.values())):
            ix = {k: seq for k, (seq, n) in zip(rows, entry)}
            weight = prod(n for seq, n in entry)
            changed = [f"{k}.{i}.{j}" for k, (i, j) in ix.items() if (i, j) != (1, 2)]
            selected = []
            triples = []
            for a, b, c in source:
                (a1, a2), (b1, b2), (c1, c2) = [
                    [r.times[j - 1] for j in ix[r.line]] for r in (a, b, c)
                ]
                if not a1 < b1 < c1:
                    raise ValueError("revised onset order")
                if c2 - c1 > 200 and f.available(a2, b2, c1, 200, 0):
                    selected.append(a.line)
                    triples.append((a2 - a1, b2 - b1, c2 - c1))
            yield ",".join(changed) or "-", weight, selected, triples

    f.show(
        "ms",
        "new_first_second",
        "subsets",
        "A_lines",
        "n",
        "fraction_A",
        "B_error",
        "best",
        "gain_B",
        "gain_both",
    )
    for r in (2, 10):
        for changed, n, keep, table in matrices(r):
            w, best, gain_a, gain_b, _, _ = optimize(table, 200)
            f.show(
                r,
                changed,
                n,
                ",".join(map(str, keep)),
                len(keep),
                w,
                *(f"{float(z):.6f}" for z in (best + gain_b, best, gain_b, min(gain_a, gain_b))),
            )


if __name__ == "__main__":
    check_selection(Path(__file__).parent / "credit-checks/joint.txt")
    run(*credit.read(*map(Path, sys.argv[1:])))
