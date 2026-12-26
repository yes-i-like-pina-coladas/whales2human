"""Enumerate retained clicks coherently within each tag, then pool with exact weights.
See joint-credit.md. Uses the Decimal selection in quick.py via credit.py.
"""

import argparse
import multiprocessing
from collections import Counter
from itertools import product
from math import prod
from pathlib import Path

import credit

NEAR_TRIPLES = (421, 558, 962)
Q = credit.Q


def analyze_tag(data, wear):
    # Recover all common-clock opportunities once, including the three before thinning.
    tag = next(iter(data.values())).tag
    tape = sorted(data.values(), key=lambda c: (c.start, c.line))
    wait = credit.panel(data, wear, False)
    common = []
    triples = {}
    limit = -1
    for cut, a, b, arm in Q.eligible(tape, wear[tag], True):
        if arm == "offset" or (cut <= limit and a.line not in NEAR_TRIPLES):
            continue
        c = Q.first_c(tape, wear[tag][1], a, cut, True)
        if (
            a.line in NEAR_TRIPLES
            and c
            and b.line == a.line + 1
            and c.line == a.line + 2
            and arm == "near"
        ):
            # Use integers on the right so that the threshold is tested without rounding.
            veto = [(t - max(a.end, b.end) + 15) * 1450 <= -20000 for t in c.times[:2]]
            triples[a.line] = (int(b.start < c.start < min(a.end, b.end)), *map(int, veto))
        if cut <= limit:
            continue
        limit = cut + 10000
        common.append(
            (
                arm,
                a.line,
                b.line,
                c.line if c else None,
                c.n if c else None,
                bool(c and c.start > b.start),
            )
        )
    states = (
        tuple("".join(map(str, triples.get(i, ("x", "x", "x")))) for i in NEAR_TRIPLES)
        if tag == "061b"
        else ()
    )
    return wait, tuple(common), states


def edits(groups, include_mixed):
    """Emit the set of losses once and label all applicable scenarios."""
    choices = []
    for repeated, g in groups:
        choices.append([None, *g] if repeated or include_mixed else list(g))
    for owners in product(*choices):
        standard = all(chosen is not None for chosen, (bad, g) in zip(owners, groups) if not bad)
        repeated_listed = all(chosen is None for chosen, (bad, g) in zip(owners, groups) if bad)
        exclusive = all(chosen is not None for chosen in owners)
        modes = tuple(
            k
            for k, yes in (
                ("normal", standard and repeated_listed),
                ("extended", exclusive),
                ("mixed", include_mixed),
            )
            if yes
        )
        if modes:
            remove = tuple(
                mark
                for chosen, (bad, g) in zip(owners, groups)
                if chosen is not None
                for mark in g
                if mark != chosen
            )
            yield modes, remove


def batch(task):
    sub, wear, choices = task
    totals = Counter()
    for modes, remove in choices:
        new = credit.award(sub, remove, None)
        val = analyze_tag(new, wear) if new else None
        for mode in modes:
            totals[mode, val] += 1
    return totals


def groups_by_tag(data, wear):
    by_key = {1: [], 2: [], 10: []}
    for r, case, group, _ in credit.pieces(data, wear):
        if case == "wide":
            raise ValueError("review an unresolved component")
        by_key[r].append((case == "repeated_row", group))
    if by_key[1] != by_key[2]:
        raise ValueError("1 and 2 ms groups differ")
    return {
        r: {
            tag: [(bad, g) for bad, g in by_key[r] if data[g[0][0]].tag == tag] for tag in Q.PRIMARY
        }
        for r in [2, 10]
    }


def outcomes(data, wear, selection, radius, processes):
    """Outputs on each tag are independent of edits to other tags by construction."""
    for tag in Q.PRIMARY:
        sub = {i: c for i, c in data.items() if c.tag == tag}
        groups = selection[tag]
        jobs = list(edits(groups, radius == 2))
        jobs = [(sub, wear, jobs[i : i + 100]) for i in range(0, len(jobs), 100)]
        outputs = Counter()
        for result in processes.imap_unordered(batch, jobs) if len(jobs) > 1 else map(batch, jobs):
            outputs.update(result)
        for mode in ["normal", "extended", "mixed"] if radius == 2 else ["normal", "extended"]:
            subcounts = Counter({k: v for (m, k), v in outputs.items() if mode == m})
            expected = prod(
                (
                    len(g) + 1
                    if mode == "mixed"
                    else (1 if mode == "normal" and repeated else len(g))
                )
                for repeated, g in groups
            )
            if sum(subcounts.values()) != expected:
                raise AssertionError((tag, mode, expected))
            yield mode, tag, subcounts


def merge(parts):
    return tuple(tuple(row for tag in parts for row in tag[i]) for i in range(3))


def counts(baseline, scenario, day):
    changes = []
    for base, new in zip(baseline[:2], scenario[:2]):

        def common_rows(s):
            return tuple(z[:4] + z[5:] for z in s)

        changes.append(int(common_rows(base) != common_rows(new)))
        changes.append(int(base != new))
    a, b, c, d = map(credit.measures, [*scenario[:2], *day[:2]])
    return tuple(x[1] for x in (a, b, c, d)), tuple(changes), scenario[2]


def combine(data, wear, tag_results):
    """Rows are exact joint frequencies, never probabilistic weights."""
    original = {
        tag: analyze_tag({i: z for i, z in data.items() if z.tag == tag}, wear) for tag in Q.PRIMARY
    }
    base = merge(original.values())
    output = Counter()
    for entries in product(*(tag_results[t].items() for t in Q.PRIMARY)):
        items = [x[0] for x in entries]
        weight = prod(x[1] for x in entries)
        if None in items:
            output[None] += weight
        else:
            output[counts(base, merge(items), items[Q.PRIMARY.index("061b")])] += weight
    if sum(output.values()) != prod(sum(s.values()) for s in tag_results.values()):
        raise AssertionError("multiplicities")
    return output


def show(*items):
    print(*map(credit.text, items), sep="\t", flush=True)


def report(codas, deployments, workers):
    data, wear = credit.read(codas, deployments)
    groups = groups_by_tag(data, wear)
    show(
        "CELL",
        "ms",
        "scenario",
        "pool_wait_pp",
        "pool_common_pp",
        "061_wait_pp",
        "061_common_pp",
        "wait_rows_changed",
        "wait_rows_or_counts",
        "common_rows_changed",
        "common_rows_or_counts",
        *NEAR_TRIPLES,
        "assignments",
    )
    with multiprocessing.Pool(workers) as pool:
        for r, tag_groups in groups.items():
            totals = {}
            for name, tag, ct in outcomes(data, wear, tag_groups, r, pool):
                totals.setdefault(name, {})[tag] = ct
            for name, tables in totals.items():
                frequencies = combine(data, wear, tables)
                unsupported = frequencies.pop(None, 0)
                show("TOTAL", r, name, sum(frequencies.values()), unsupported, len(frequencies))
                for values, n in sorted(frequencies.items()):
                    gaps, changes, triples = values
                    show("CELL", r, name, *gaps, *changes, *triples, n)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("codas", type=Path)
    p.add_argument("deployments", type=Path)
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    if args.workers < 1:
        p.error("positive count needed")
    report(args.codas, args.deployments, args.workers)
