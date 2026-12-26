"""Verify opening.txt by enumerating every retained subset on integer times."""

import csv
import sys
from dataclasses import replace
from fractions import Fraction
from itertools import product
from pathlib import Path

from delivery import SPEED, lead
from records import MS, S, inputs, timelines


def check(root):
    path = inputs(root, {"S19A"})["S19A"][0]
    tape = timelines(path)["061b"]
    found = 0
    with (Path(__file__).parent / "credit-checks/opening.txt").open() as src:
        head, *rows = csv.reader(src, delimiter="\t")
    if len(head) != 14 or [r[0] for r in rows] != ["421", "558", "962"]:
        raise AssertionError("case list")
    for row in rows:
        first = int(row[0])
        abc = [tape.calls[tape.pos[first + i]] for i in range(3)]
        optional = [
            (x.line, t)
            for x in abc
            for t in x.clicks
            if any(x.line != q.line and abs(t - u) <= 10 * MS for q in tape.calls for u in q.clicks)
        ]
        vals = []
        for bits in product((False, True), repeat=len(optional)):
            remove = {k for k, chosen in zip(optional, bits) if chosen}
            a, b, c = [
                replace(x, clicks=tuple(t for t in x.clicks if (x.line, t) not in remove))
                for x in abc
            ]
            if min(len(x.clicks) for x in (a, b, c)) < 3 or not (a.t < b.t < c.t):
                raise AssertionError("order or coverage")
            z = replace(c, clicks=c.clicks[1:])
            onset = lead(a, b, c, "starts", 20)[0]
            a_end = -lead(a, a, c, "ends", 20)[1]
            b_end = -lead(b, b, c, "ends", 20)[1]
            b_next = -lead(b, b, z, "ends", 20)[1]
            limit = min(onset, a_end, b_end)
            vals.append(
                (
                    Fraction(a.t - abc[0].t, MS),
                    Fraction(b.t - abc[0].t, MS),
                    Fraction(c.t - abc[0].t, MS),
                    Fraction(c.t - abc[0].t, MS),
                    *(Fraction(m, MS * SPEED) for m in (onset, a_end, b_end, b_next)),
                    20 + Fraction(limit, S),
                )
            )
        case = [str(t.line) for t in abc] + [str(len(optional)), str(len(vals))]
        for i, col in enumerate(zip(*vals)):
            if i < 2 and len(set(col)) != 1:
                raise AssertionError("starter onset varies")
            case.append(f"{float(max(col) if i == 3 else min(col)):.6f}")
        if case != row:
            raise AssertionError((row, case))
        found += len(vals)
    print(
        "Verified both onset and ending margins for", found, "retained subsets on three examples."
    )


if __name__ == "__main__":
    check(Path(sys.argv[1]))
