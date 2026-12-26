"""Independent check of every single and simultaneous retained-mark assignment.

Uses the main integer tick parser and main selection, independently of quick.py
and the Decimal methods in credit.py and joint_credit.py.
"""

import csv
import sys
from collections import Counter, defaultdict
from dataclasses import replace
from fractions import Fraction
from itertools import pairwise, product
from pathlib import Path

import fixed
import records
import windows
from delivery import lead, state

PRIMARY = records.PRIMARY
TRIPLES = [421, 558, 582, 962, 1166, 1169]


def original(root):
    path = records.inputs(root, {"S19A"})["S19A"][0]
    tags = records.timelines(path)
    return {t: tags[t] for t in PRIMARY}, records.wear_times()


def sets(tape, targets, r):
    # Union-find on integer ticks, using entire columns of each other local row.
    parents = {}

    def find(a):
        if a not in parents:
            parents[a] = a
        while a != parents[a]:
            a = parents[a]
        return a

    for a in tape.calls:
        for b in tape.segment(a.t, a.end + r * records.MS):
            if (a.t, a.line) >= (b.t, b.line):
                continue
            if r == 1 and (
                not a.scene[1]
                or a.scene[1] != b.scene[1]
                or a.focal is None
                or b.focal is None
                or a.focal == b.focal
            ):
                continue
            for i, t in enumerate(a.clicks, 1):
                for j, u in enumerate(b.clicks, 1):
                    if abs(t - u) <= r * records.MS:
                        x = find((a.line, i))
                        y = find((b.line, j))
                        parents[x] = y
    by_group = defaultdict(list)
    for k in parents:
        by_group[find(k)].append(k)
    output = []
    for group in by_group.values():
        if not any(j in targets for j, k in group):
            continue
        ticks = [tape.calls[tape.pos[j]].clicks[k - 1] for j, k in group]
        if max(ticks) - min(ticks) > r * records.MS:
            raise ValueError("unresolved component")
        repeated = len({j for j, k in group}) < len(group)
        output.append((repeated, tuple(sorted(group))))
    return sorted(output)


def reassigned(tape, losses):
    updated = list(tape.calls)
    deletions = defaultdict(set)
    for line, j in losses:
        deletions[line].add(j)
    for line, omit in deletions.items():
        i = tape.pos[line]
        row = updated[i]
        times = tuple(t for j, t in enumerate(row.clicks, 1) if j not in omit)
        if not row.full or len(times) < 3:
            return
        updated[i] = replace(
            row, n=len(times), clicks=times, gaps=tuple(v - u for u, v in pairwise(times)), ipi=None
        )
    return records.Timeline(updated)


def observe(tag, tape, wear):
    def entry(w, c):
        return (
            w.kind,
            w.a.line,
            w.b.line,
            c.line if c else None,
            bool(c and c.t > w.b.t),
            c.n if c else None,
        )

    all_rows = {tag: tape}
    trial = windows.opportunities(all_rows, wear, "wearer", roster=[tag])[0]
    after = windows.first_windows(trial, "stagger")
    left = tuple(entry(w, windows.read_answer(tape, wear, w).c) for w in after)
    every = fixed.choose(all_rows, wear, [tag])
    early = windows.first_windows(every, "stagger")
    right = tuple(entry(w, fixed.label(tape, wear, w).c) for w in early)
    flags = {}
    for w in every:
        a, b = w.a, w.b
        if a.line not in TRIPLES or b.line != a.line + 1:
            continue
        c = fixed.label(tape, wear, w).c
        if not c or c.line != a.line + 2:
            continue
        overlap = b.t < c.t < min(a.end, b.end)
        too_late = []
        for j in (0, 1):
            start = replace(c, clicks=c.clicks[j:])
            too_late.append(int(state(lead(a, b, start, "ends", 20), 0) == "no"))
        flags[a.line] = (w.kind, int(overlap), c.n, *too_late)
    return (left, right), tuple(sorted(flags.items()))


def reduce_panel(rows):
    counts = []
    ratios = []
    for key in ["near", "stagger"]:
        all_cases = [r for r in rows if r[0] == key]
        post = [r for r in all_cases if r[4]]
        five = sum(r[5] == 5 for r in post)
        counts.extend(
            [
                len(all_cases),
                sum(r[3] is None for r in all_cases),
                sum(r[3] is not None and not r[4] for r in all_cases),
                len(post),
                five,
            ]
        )
        ratios.append(Fraction(five, len(post)))
    return counts, float(100 * (ratios[0] - ratios[1]))


def pool(components):
    # Input maps tags to the two panels and a tuple of active triple flags.
    rows = tuple(tuple(r for tag in PRIMARY for r in components[tag][0][i]) for i in range(2))
    flags = dict(components["061b"][1])
    return rows, flags


def change(ref, new):
    first = [r[:5] for r in ref] != [r[:5] for r in new]
    return int(first), int(ref != new)


def key(group):
    return ",".join(f"{line}.{j}" for line, j in group)


def verify_singles(groups, base, edit, path):
    expected = set()
    with open(path) as f:
        for row in csv.reader(f, delimiter="\t"):
            if row[0] in ("PANEL", "TRIO") and row[1] != "radius_ms":
                expected.add(tuple(row))
    listed = pool(base)[0]
    all_day = defaultdict(list)
    attempts = 0

    def output(*vals):
        record = tuple(str(v) for v in vals)
        if record not in expected:
            raise AssertionError(record)
        expected.remove(record)

    def score(sub, r, kind, grp, win, affected):
        rows, flags = pool(sub)
        for i, k in enumerate(("wait", "common")):
            counts, diff = reduce_panel(rows[i])
            changed, counts_changed = change(listed[i], rows[i])
            output(
                "PANEL",
                r,
                kind,
                grp,
                win,
                k,
                *counts,
                f"{diff:.6f}",
                1 - changed,
                1 - counts_changed,
            )
            if r == 2 and kind == "standard":
                all_day[k].append(reduce_panel(sub["061b"][0][i])[1])
        for a in affected:
            output("TRIO", r, kind, grp, win, a, *flags[a])

    score(base, 0, "listed", "-", "-", TRIPLES)
    for (r, tag), tests in groups.items():
        for repeated, g in tests:
            affected = {a for a in TRIPLES if any(a <= lno <= a + 2 for lno, j in g)}
            for win in g:
                sub = dict(base)
                sub[tag] = edit(tag, [v for v in g if v != win])
                score(
                    sub, r, "repeated_row" if repeated else "standard", key(g), key([win]), affected
                )
                attempts += 1
    if expected:
        raise AssertionError(next(iter(expected)))
    print(
        "Verified",
        attempts,
        "single alternatives on both clocks, original panels and triple timing.",
    )
    for name, values in all_day.items():
        print(
            f"2 March single edits, 2 ms standard, {name}: {min(values):.6f} to {max(values):.6f} points"
        )


def combinations_for_table(tag, groups, mode, edit):
    # Enumerate each regime separately using masks of removed marks. Reuse by tag.
    options = []
    for bad, g in groups:
        losses = [tuple(k for k in g if k != keep) for keep in g]
        if mode == "mixed":
            losses.append(())
        if mode == "normal" and bad:
            losses = [()]
        options.append(losses)
    return Counter(
        edit(tag, tuple(x for group in chosen for x in group)) for chosen in product(*options)
    )


def solve(tables, original):
    listed = pool(original)[0]
    result = Counter()
    unsupported = 0
    for combination in product(*(tables[tag].items() for tag in PRIMARY)):
        sub = {}
        n = 1
        for tag, (val, ways) in zip(PRIMARY, combination):
            sub[tag] = val
            n *= ways
        if None in sub.values():
            unsupported += n
            continue
        rows, flags = pool(sub)
        gaps = [f"{reduce_panel(s)[1]:.6f}" for s in (*rows, *sub["061b"][0])]
        changed = [str(v) for a, b in zip(listed, rows) for v in change(a, b)]
        vetoes = []
        for line in (421, 558, 962):
            if line not in flags or flags[line][0] != "near":
                vetoes.append("xxx")
            else:
                arm, trio, nc, no1, no2 = flags[line]
                vetoes.append(f"{trio}{no1}{no2}")
        result[tuple(gaps + changed + vetoes)] += n
    return unsupported, result


def reconstruct(root, folder):
    tags, wear = original(root)
    cache = {}

    def edit(tag, lost):
        changes = (tag, tuple(sorted(lost)))
        if changes not in cache:
            tl = reassigned(tags[tag], lost)
            cache[changes] = observe(tag, tl, wear) if tl else None
        return cache[changes]

    base = {t: edit(t, []) for t in PRIMARY}
    panels, flags = pool(base)
    if set(flags) != set(TRIPLES):
        raise AssertionError(flags)
    targets = {x for seq in panels for _, a, b, c, ok, n in seq if c for x in (a, b, c)}
    targets.update(a + j for a in TRIPLES for j in range(3))
    groups = {(r, t): sets(tags[t], targets, r) for t in PRIMARY for r in [1, 2, 10]}
    if any(groups[1, t] != groups[2, t] for t in PRIMARY):
        raise AssertionError("different at 1 and 2 ms")
    verify_singles(groups, base, edit, folder / "single.txt")
    lines = set()
    for r in (2, 10):
        for m in ["normal", "extended", "mixed"] if r == 2 else ["normal", "extended"]:
            tables = {t: combinations_for_table(t, groups[r, t], m, edit) for t in PRIMARY}
            failures, tab = solve(tables, base)
            count = sum(tab.values())
            lines.add(("TOTAL", str(r), m, str(count), str(failures), str(len(tab))))
            for vals, n in tab.items():
                lines.add(("CELL", str(r), m, *vals, str(n)))
            print(
                r,
                m,
                count,
                "assignments supported,",
                failures,
                "unsupported,",
                len(tab),
                "cells",
                flush=True,
            )
    return lines


def check(lines, file):
    with open(file) as f:
        rows = list(csv.reader(f, delimiter="\t"))[1:]
    if len(rows) != len(lines) or set(map(tuple, rows)) != lines:
        raise AssertionError("joint credit cells differ")
    print("All simultaneous assignment frequencies verified.")


if __name__ == "__main__":
    folder = Path(__file__).parent / "credit-checks"
    check(reconstruct(Path(sys.argv[1]), folder), folder / "joint.txt")
