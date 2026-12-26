"""Conservative margins between A and B's starts, C's opening and both endings.

Run python3 -S opening.py CODAS_CSV DEPLOYMENTS_CSV. See opening-plan.md.
The only case-specific choices are the previously identified three exchanges.
"""

import sys
from decimal import Decimal as D
from pathlib import Path

import credit

COLUMNS = (
    "A",
    "B",
    "C",
    "contested",
    "subsets",
    "A_start_ms",
    "B_start_ms",
    "C_start_lo_ms",
    "C_start_hi_ms",
    "past_openings_ms",
    "until_A_end_ms",
    "until_B_end_ms",
    "from_second_until_B_end_ms",
    "radius_limit_m",
)
METRES_PER_MS = D("1.45")


def bound(data, optional, line):
    calls = [data[i] for i in range(line, line + 3)]
    cut = [[v for j, v in enumerate(t.times, 1) if (t.line, j) not in optional] for t in calls]
    if not all(c.complete for c in calls) or min(map(len, cut)) < 3:
        raise ValueError("insufficient fixed marks")
    x, y, z = calls
    a, b, c = cut
    if (a[0], b[0]) != (x.start, y.start):
        raise ValueError("variable onset in A or B")
    if not a[0] < b[0] < z.start:
        raise ValueError("order not guaranteed")
    # Independent mark removals. Each earliest opening is the original.
    # Latest first and second are the first two mandatory marks.
    # Earliest last is the last mandatory mark.
    changes = sum(t.n - len(fixed) for t, fixed in zip(calls, cut))
    lead = z.start - max(a[0], b[0]) - 15
    end_a = a[-1] - c[0] - 15
    end_b = b[-1] - c[0] - 15
    second_end_b = b[-1] - c[1] - 15
    # Incoming path may be shorter or longer than the path to the tag.
    # C's source-to-tag transit is nonnegative, at most 10 m of travel.
    limit = min(lead * METRES_PER_MS - 10, end_a * METRES_PER_MS, end_b * METRES_PER_MS)
    return (
        line,
        line + 1,
        line + 2,
        changes,
        2**changes,
        D(0),
        y.start - x.start,
        z.start - x.start,
        c[0] - x.start,
        lead - 30 / METRES_PER_MS,
        end_a - 20 / METRES_PER_MS,
        end_b - 20 / METRES_PER_MS,
        second_end_b - 20 / METRES_PER_MS,
        limit,
    )


def report(codas, deployments):
    data, _ = credit.read(codas, deployments)
    optional = {mark for group in credit.components(data, 10) for mark in group}
    print(*COLUMNS, sep="\t")
    for line in (421, 558, 962):
        row = bound(data, optional, line)
        print(*row[:5], *(f"{v:.6f}" for v in row[5:]), sep="\t")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    report(*map(Path, sys.argv[1:]))
