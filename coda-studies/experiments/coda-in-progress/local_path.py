"""Independent match scan and conditional test of constant local propagation delay."""

import argparse
from collections import defaultdict
from itertools import combinations, product
from pathlib import Path
from statistics import median

from coincidence import questions, contains, SHIFTS
from flags import second
from pending import MS, S, TAGS, read, scenes, wear, write

ERRORS = (0.25, 0.5, 0.9, 1, 2, 5)


def separation(d, e, speed=1450, ppm=100):
    scales = 1 - ppm / 1e6, 1 + ppm / 1e6
    ratios = (speed - 15) / (speed + 15), (speed + 15) / (speed - 15)
    bounds = [d / MS / x + offset for x in scales for offset in (-2 * e, 2 * e)]
    spread = [v * r for v in bounds for r in ratios]
    return (min(bounds), max(bounds)), (min(spread), max(spread))


def need(d_a, d_b, e, speed=1450, ppm=100):
    (lo, hi), (a, b) = separation(d_a, e, speed, ppm)
    _, (c, d) = separation(d_b, e, speed, ppm)
    return max(0.0, lo - d, c - hi), int(b < c or d < a)


def local(w, x, y):
    # First use the cue relative to C's next click, then all within and cross-row pairs.
    p = list(zip(w.c.marks, x.marks, strict=True))
    q = list(zip(w.b.marks, y.marks, strict=True))
    cross = [(a - c, b - d) for (a, b), (c, d) in product(p, q)]
    within = [(a - c, b - d) for row in (p, q) for (a, b), (c, d) in combinations(row, 2)]
    dc = p[w.k][0] - q[w.j][0]
    db = p[w.k][1] - q[w.j][1]
    speeds = [(1450, 100)]
    if w.c.line == 2180 and w.j == 0:
        speeds.extend(
            [(v, s) for v, s in product((1400, 1450, 1500), (100, 1000)) if (v, s) != (1450, 100)]
        )
    for speed, ppm in speeds:
        for e in ERRORS:
            stats = dict(speed=speed, ppm=ppm, eps=e)
            for name, seq in [("cue", [(dc, db)]), ("cross", cross), ("within", within)]:
                values = [need(a, b, e, speed, ppm) for a, b in seq]
                t = max(z for z, _ in values)
                stats[name + "_ms"] = t
                stats[name + "_m"] = t * speed / 1000
                stats[name + "_motion_fail"] = max(q for _, q in values)
            yield stats


def offsets(x, targets, omit):
    """Anchor a search on the first retained ordinal and recompute each residual."""
    indices = [k for k in range(len(x.marks)) if k not in omit]
    if len(indices) < 2:
        return
    for y in targets[len(x.marks)]:
        anchor = indices[0]
        u = y.marks[anchor] - x.marks[anchor]
        z = [y.marks[j] - x.marks[j] - u for j in indices]
        # All recorded steps here are even ticks. Use small centered offsets.
        if max(z) - min(z) > 10 * MS:
            continue
        z.sort()
        mu = z[len(z) // 2] + z[(len(z) - 1) // 2]
        if max(mu - 2 * z[0], 2 * z[-1] - mu) > 10 * MS:
            continue
        delta = u * 2 + mu
        error = [(2 * (y.marks[j] - x.marks[j]) - delta) / (2 * MS) for j in omit]
        yield y, delta, error, max(abs(2 * d - mu) / (2 * MS) for d in z)


def scan(root):
    calls = read(root)[0]
    masks = wear()
    links = second(root)
    table = defaultdict(lambda: defaultdict(list))
    known = defaultdict(lambda: defaultdict(dict))
    for x in calls:
        if x.tag not in TAGS:
            if x.tag not in masks:
                continue
            lwr, upr = masks[x.tag]
            if lwr <= x.start and x.marks[-1] <= upr:
                table[x.tag][len(x.marks)].append(x)
            for i in links.get(x.line, ()):
                y = calls[i - 2]
                if y.tag in TAGS:
                    known[y.tag][x.tag][i, x.line] = x.start - y.start
    for name, w in questions(scenes(calls), masks):
        if not contains(w, masks):
            continue
        for other, refs in known[w.c.tag].items():
            times = sorted(d for (i, _), d in refs.items() if i != w.c.line and i != w.b.line)
            if len(times) < 3:
                continue
            center = times[(len(times) - 1) // 2] + times[len(times) // 2]
            bs = list(offsets(w.b, table[other], (w.j,)))
            for n, omit in [(2, (w.k,)), (3, (w.k, w.k - 1))]:
                cs = list(offsets(w.c, table[other], omit))
                matches = defaultdict(list)
                for (x, a, ea, ca), (y, b, eb, cb) in product(cs, bs):
                    if x == y or x.scene != y.scene:
                        continue
                    for shift in SHIFTS:
                        if (
                            max(abs(a - center - 2 * shift * S), abs(b - center - 2 * shift * S))
                            <= S
                        ):
                            matches[shift].append((x, y, ea, eb, ca, cb))
                for shift in SHIFTS:
                    yield name, w, other, n, shift, matches[shift], refs


def run(root, out):
    summary = defaultdict(list)
    unique, travel = [], []
    for name, w, other, n, shift, choices, refs in scan(root):
        score = None
        if len(choices) == 1:
            x, y, a, b, ca, cb = choices[0]
            score = max(map(abs, a + b))
            ids = dict(
                panel=name,
                tag=w.c.tag,
                C=w.c.line,
                k=w.k,
                B=w.b.line,
                cue=w.j + 1,
                other=other,
                other_C=x.line,
                other_B=y.line,
            )
            unique.append(
                dict(
                    **ids,
                    hold=n,
                    shift=shift,
                    C_error=a[0],
                    prior_error=a[1] if n == 3 else None,
                    B_error=b[0],
                    worst=score,
                    C_ref_max=ca,
                    B_ref_max=cb,
                    C_role=x.role,
                    B_role=y.role,
                    map_C=int((w.c.line, x.line) in refs),
                    map_B=int((w.b.line, y.line) in refs),
                )
            )
            if n == 2 and shift == 0:
                travel.extend(dict(**ids, **r) for r in local(w, x, y))
        summary[name, n, shift].append((len(choices), score))
    counts = []
    for (name, n, shift), group in sorted(summary.items()):
        z = [err for count, err in group if count == 1]
        counts.append(
            dict(
                panel=name,
                hold=n,
                shift=shift,
                n=len(group),
                hits=len(z),
                multiple=sum(k > 1 for k, _ in group),
                **{"at_" + str(t): sum(x <= t for x in z) for t in (5, 2, 1, 0.5)},
                median=median(z) if z else None,
            )
        )
    write(out, "held_links", unique)
    write(out, "held_checks", counts)
    write(out, "local_path", travel)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
