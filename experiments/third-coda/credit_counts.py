"""Verify the finite counting argument in credit-results.md (no raw inputs).

This is a compact explanation of the assignment frequencies. It assumes
the indicated line effects, which verify_credit.py checks from the source.
"""

import csv
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path


def tally(radius, mode):
    # For each ordinary group remove C's mark (1), remove the other (0)
    # or leave both as listed (2, mixed only). Counts are never weights of belief.
    options = (0, 1, 2) if mode == "mixed" else (0, 1)
    # Component 558: C keeps its click once if it wins or the group is
    # untouched. C loses it if either mark of the other train wins.
    repeated = {"normal": (0,), "extended": (0, 1, 1), "mixed": (0, 0, 1, 1)}[mode]
    # The seven additional ordinary groups at 10 ms leave these outcomes alone.
    extra = {2: 1, 10: 2**7}[radius]
    if radius == 10 and mode == "mixed":
        raise ValueError("the 10 ms mixed regime was not tested")
    # Four other ordinary groups can only change C's count on an early
    # entry. Each has exactly one choice where C loses a click.
    keep_early = (len(options) - 1) ** 4
    early = ((False, keep_early), (True, len(options) ** 4 - keep_early))
    tab = Counter()
    for c423, c580, c754a, c754b, c826, c832 in product(options, repeat=6):
        # C retains 754.3, loses 754.5 and 755 loses its opening.
        added = c754a == 0 and c754b == 1
        w = (c580 == 1) + (c826 == 1)
        s = w + (c832 == 1)
        for c560 in repeated:
            n = c560 + (c754a == 1 or c754b == 1)
            gaps = (
                Fraction(1 + w, 5),
                Fraction(s - n, 7),
                Fraction(1, 2) - Fraction(3 - w, 5),
                Fraction(4 - n, 5) - Fraction(6 - s, 7),
            )
            diff = tuple(f"{float(100 * x):.6f}" for x in gaps)
            timing = ("110" if c423 == 1 else "111", "111", "111")
            for early_change, ways in early:
                flags = (int(added), int(added or w > 0), 0, int(n + s > 0 or early_change))
                tab[diff + tuple(map(str, flags)) + timing] += ways * extra
    return tab


def check(path):
    with open(path, newline="") as src:
        cells = list(csv.reader(src, delimiter="\t"))[1:]
    expected = []
    for r in (2, 10):
        for mode in ("normal", "extended", "mixed") if r == 2 else ("normal", "extended"):
            counts = tally(r, mode)
            expected.append(
                ["TOTAL", str(r), mode, str(sum(counts.values())), "0", str(len(counts))]
            )
            for keys, n in counts.items():
                expected.append(["CELL", str(r), mode, *keys, str(n)])
    if sorted(cells) != sorted(expected):
        raise AssertionError("counting argument differs from direct enumeration")
    print("All", len(expected), "totals and cells agree with the counting argument.")


if __name__ == "__main__":
    check(Path(__file__).parent / "credit-checks" / "joint.txt")
