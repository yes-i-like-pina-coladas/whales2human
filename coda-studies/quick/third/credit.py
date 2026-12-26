"""Assign a single possible double-mark to one row, then reselect windows.
Standard library plus quick.py. See credit-plan.md for scope and exclusions.
"""

import argparse
import runpy
from collections import Counter, defaultdict
from copy import copy
from decimal import Decimal as D
from fractions import Fraction
from itertools import pairwise
from pathlib import Path
from types import SimpleNamespace

Q = SimpleNamespace(**runpy.run_path(str(Path(__file__).with_name("quick.py"))))
TRIPLES = (421, 558, 582, 962, 1166, 1169)


def read(codas, deployments):
    data = {i: Q.parse(i, r) for i, r in enumerate(Q.read(codas, Q.LABELS), 2)}
    wear = {
        r["tag"][-4:]: tuple(D(r[k]) * 1000 for k in ("on_whale_s", "off_whale_s"))
        for r in Q.read(deployments, Q.WEAR)
    }
    return data, wear


def components(data, radius):
    marks = sorted(
        (r.tag, t, r.line, i)
        for r in data.values()
        if r.tag in Q.PRIMARY
        for i, t in enumerate(r.times, 1)
    )
    edges = defaultdict(set)
    for pos, (tag, t, line, i) in enumerate(marks):
        for j in range(pos - 1, -1, -1):
            t2, u, k, m = marks[j]
            if t2 != tag or t - u > radius:
                break
            if line == k:
                continue
            if radius == 1:
                a, b = data[line], data[k]
                if (
                    not a.scene[0]
                    or a.scene[0] != b.scene[0]
                    or {a.wearer, b.wearer} != {False, True}
                ):
                    continue
            edges[line, i].add((k, m))
            edges[k, m].add((line, i))
    while edges:
        seed, neighbors = edges.popitem()
        group = {seed}
        todo = list(neighbors)
        while todo:
            v = todo.pop()
            if v not in group:
                group.add(v)
                todo.extend(edges.pop(v))
        yield tuple(sorted(group))


def award(data, group, winner):
    remove = defaultdict(set)
    for line, i in group:
        if (line, i) != winner:
            remove[line].add(i)
    answer = data.copy()
    for line, index in remove.items():
        row = copy(data[line])
        if not row.complete or row.n - len(index) < 3:
            return None
        row.times = [t for j, t in enumerate(row.times, 1) if j not in index]
        row.start, row.end = row.times[0], row.times[-1]
        row.n = len(row.times)
        row.gaps = [b - a for a, b in pairwise(row.times)]
        row.form = None
        answer[line] = row
    return answer


def panel(data, wear, common):
    rows = Q.panel(data.values(), wear, "stagger", common)
    return tuple(
        (
            arm,
            a.line,
            b.line,
            c.line if c else None,
            c.n if c else None,
            bool(c and c.start > b.start),
        )
        for arm, a, b, c, k in rows
    )


def measures(rows):
    counts = []
    for arm in ("near", "stagger"):
        group = [r for r in rows if r[0] == arm]
        counts.extend(
            (
                len(group),
                sum(r[3] is None for r in group),
                sum(r[3] is not None and not r[5] for r in group),
                sum(r[5] for r in group),
                sum(r[5] and r[4] == 5 for r in group),
            )
        )
    gap = (
        Fraction(counts[4], counts[3]) - Fraction(counts[9], counts[8])
        if counts[3] * counts[8]
        else None
    )
    return tuple(counts), gap


def chronology(data, wear, line):
    a, b, c = (data[line + j] for j in range(3))
    tape = sorted([r for r in data.values() if r.tag == a.tag], key=lambda r: (r.start, r.line))
    found = next(
        (
            x
            for x in Q.eligible(tape, wear[a.tag], True)
            if x[1].line == a.line and x[2].line == b.line
        ),
        None,
    )
    arm = found[3] if found else "out"
    if found and Q.first_c(tape, wear[a.tag][1], a, found[0], True) != c:
        arm = "other_C"
    overlap = b.start < c.start < min(a.end, b.end)
    # No time for BOTH endings if even the largest possible lead is nonpositive.
    too_late = [(t - max(a.end, b.end) + 15) * 1450 + 20000 <= 0 for t in c.times[:2]]
    return arm, overlap, c.n, *too_late


def text(x):
    if x is None:
        return "NA"
    if isinstance(x, bool):
        return str(int(x))
    if isinstance(x, Fraction):
        return f"{100 * float(x):.6f}"
    return str(x)


def pieces(data, wear):
    base = [panel(data, wear, common) for common in (False, True)]
    targets = {line for rows in base for _, a, b, c, _, _ in rows if c for line in (a, b, c)}
    triples = {i + j: i for i in TRIPLES for j in range(3)}
    targets.update(triples)
    for radius in (1, 2, 10):
        for group in sorted(components(data, radius)):
            lines = [line for line, i in group]
            if not set(lines) & targets:
                continue
            times = [data[line].times[i - 1] for line, i in group]
            case = "standard"
            if max(times) - min(times) > radius:
                case = "wide"
            elif len(set(lines)) < len(lines):
                case = "repeated_row"
            tests = sorted({triples[line] for line in lines if line in triples})
            yield radius, case, group, tests


def report(codas, deployments):
    data, wear = read(codas, deployments)
    base = [panel(data, wear, c) for c in (False, True)]
    outcomes = {}

    def evaluate(group, winner, tests):
        key = tuple(v for v in group if v != winner)
        if key not in outcomes:
            changed = award(data, group, winner)
            outcomes[key] = (
                ([panel(changed, wear, c) for c in (False, True)], changed) if changed else None
            )
        if not outcomes[key]:
            return
        panels, changed = outcomes[key]
        return panels, {i: chronology(changed, wear, i) for i in tests}

    def show(*vals):
        print(*map(text, vals), sep="\t")

    def locator(k):
        return ".".join(map(str, k))

    def stats(clock, vals):
        counts, gap = measures(vals)

        def same(table):
            return [r[:4] + r[5:] for r in table]

        return (*counts, gap, same(vals) == same(base[clock]), vals == base[clock])

    show(
        "PANEL",
        "radius_ms",
        "scope",
        "group",
        "winner",
        "clock",
        "near_n",
        "missing",
        "early",
        "post",
        "five",
        "stagger_n",
        "missing_s",
        "early_s",
        "post_s",
        "five_s",
        "difference_pp",
        "same_rows",
        "same_rows_counts",
    )
    show(
        "TRIO",
        "radius_ms",
        "scope",
        "group",
        "winner",
        "A",
        "arm",
        "triple",
        "nC",
        "veto1",
        "veto2",
    )
    for clock, name in enumerate(("wait", "common")):
        show("PANEL", 0, "listed", "-", "-", name, *stats(clock, base[clock]))
    for line in TRIPLES:
        show("TRIO", 0, "listed", "-", "-", line, *chronology(data, wear, line))
    inventory = Counter()
    values = defaultdict(list)
    for radius, case, group, tests in pieces(data, wear):
        label = ",".join(map(locator, group))
        inventory[radius, case, "components"] += 1
        if case == "wide":
            show("UNRESOLVED", radius, case, label)
            continue
        for winner in group:
            variant = evaluate(group, winner, tests)
            if variant is None:
                inventory[radius, case, "unsupported"] += 1
                show("UNSUPPORTED", radius, case, label, locator(winner))
                continue
            inventory[radius, case, "awards"] += 1
            panels, chron = variant
            for clock, name in enumerate(("wait", "common")):
                new = stats(clock, panels[clock])
                show("PANEL", radius, case, label, locator(winner), name, *new)
                values[radius, case, clock].append(new)
            for i, limits in chron.items():
                show("TRIO", radius, case, label, locator(winner), i, *limits)
    for keys, n in sorted(inventory.items()):
        show("TOTAL", *keys, n)
    show(
        "RANGE",
        "radius_ms",
        "scope",
        "clock",
        "awards",
        "min_pp",
        "max_pp",
        "changes_rows",
        "changes_rows_or_counts",
    )
    for (r, case, clock), vals in sorted(values.items()):
        gaps = [x[-3] for x in vals] + [measures(base[clock])[1]]
        bounds = (min(gaps), max(gaps)) if None not in gaps else (None, None)
        show(
            "RANGE",
            r,
            case,
            ["wait", "common"][clock],
            len(vals),
            *bounds,
            sum(not x[-2] for x in vals),
            sum(not x[-1] for x in vals),
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("codas", type=Path)
    p.add_argument("deployments", type=Path)
    args = p.parse_args()
    report(args.codas, args.deployments)
