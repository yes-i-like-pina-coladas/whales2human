"""An exclusion bound valid for a continuum of hypothetical response latencies."""

import argparse
from math import inf
from pathlib import Path

from clock import bounds, qualifying
from context import pressure, flag_table
from pending import GROUP, read, scenes, panel, wear, write

WIDTHS = (80, 100, 150, 200, inf)
RANGES = ((0, 200), (50, 150))


def at(rows, r, right=False):
    """Minimum feasible upper endpoint per group, conditional on crossing threshold."""
    selected = {}
    for group, line, lo, hi in rows:
        if lo > r or (not right and lo == r):
            selected[group] = min(selected.get(group, (inf, None)), (hi, line))
    return sorted(selected.values())


def sweep(rows, a, b):
    # At l the row still counts. Just after l it leaves; any h=r+D then counts.
    knots = [(a, False)] + [(r, True) for r in sorted({lo for _, _, lo, _ in rows if a <= lo < b})]
    for j, (r, right) in enumerate(knots):
        nxt = knots[j + 1][0] if j + 1 < len(knots) else b
        yield r, right, nxt, at(rows, r, right)


def evaluate(path, subset, rows, a, b):
    label = dict(path=path, subset=subset, start_ms=a, end_ms=b)
    summary = []
    curve = []
    for mode in ("common", "individual"):
        limits = [0] * 3
        counts = [inf] * len(WIDTHS)
        steps = sweep(rows, a, b) if mode == "common" else [(a, False, b, at(rows, b))]
        for r, right, nxt, seq in steps:
            for j in range(3):
                limit = seq[j][0] - r if len(seq) > j else inf
                limits[j] = max(limits[j], limit)
            for i, d in enumerate(WIDTHS):
                n = sum(h < r + d or (right and h == r + d) for h, line in seq)
                counts[i] = min(counts[i], n)
            if mode == "common":
                curve.append(
                    dict(
                        **label,
                        from_ms=r,
                        left_open=int(right),
                        to_ms=nxt,
                        C=seq[0][1] if seq else None,
                        h_ms=seq[0][0] if seq else None,
                        groups=len(seq),
                    )
                )
        summary.append(
            dict(
                **label,
                threshold=mode,
                **{"bound_" + str(j + 1): v for j, v in enumerate(limits)},
                **{"min_" + (str(d) if d != inf else "stop"): n for d, n in zip(WIDTHS, counts)},
            )
        )
    return summary, curve


def compute(tag, rows):
    totals, curves = [], []
    for name, pred in (
        ("all", lambda c, i: True),
        ("joint", lambda c, i: c),
        ("ipi", lambda c, i: i),
        ("both", lambda c, i: c and i),
    ):
        keep = [(group, line, lo, hi) for group, line, lo, hi, c, i in rows if pred(c, i)]
        for a, b in RANGES:
            s, v = evaluate(tag, name, keep, a, b)
            totals.extend(s)
            curves.extend(v)
    return totals, curves


def run(root, out):
    calls, broken = read(root)
    flags, ipi, _ = flag_table(root, calls, broken)
    pairs = [p for p in panel(scenes(calls), wear()) if p.controls]
    summaries, curves = [], []
    for name, tracks in (("direct", None), ("surface", pressure(root))):
        rows = []
        for p in pairs:
            _, before, lo, hi = bounds(p, tracks)
            if before is not None and before < 0 and lo is not None:
                rows.append((GROUP[p.c.tag], p.c.line, lo, hi, *qualifying(p, flags, ipi)))
        s, v = compute(name, rows)
        summaries.extend(s)
        curves.extend(v)
    write(out, "continuum", summaries)
    write(out, "pieces", curves)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
