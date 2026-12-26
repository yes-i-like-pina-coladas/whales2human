"""Change spectra in all roles they play in shifted scenes. See spectra-plan.md."""

import argparse
from collections import Counter
import concurrent.futures as cf
from functools import partial
from pathlib import Path
from statistics import mean

import numpy as np

from pending import MS, MAIN, MAIN_SHA, panel, read, records, scenes, wear, wait, write
from replay import shift_world
from spectra import compare, dbs, linked

TILTS = (0, 1, 3, 6)


def apply(band, targets, level):
    if not level:
        return band
    new = band.copy()
    for i, j in targets:
        row = band[i].copy()
        row[j] = tuple(v + level * (1 if k >= 4 else -1) for k, v in enumerate(row[j]))
        new[i] = row
    return new


def shifted(i, by, masks, band):
    rows = list(panel(shift_world(by, i) if i >= 0 else by, masks))
    targets = {
        (p.c.line, p.k + 1)
        for p in rows
        if p.k + 1 in band.get(p.c.line, {}) and wait(p.c, p.k, p.u) >= 136 * MS
    }
    assert len({i for i, _ in targets}) == len(targets)
    scores = []
    for level in TILTS:
        ans, sets = compare(rows, apply(band, targets, level))
        main = ans["across"]
        exposed = sum((p.c.line, p.k + 1) in targets for p, _, _ in sets)
        carried = sum(
            (x.line, j) in targets
            for p, others, _ in sets
            for x in others
            for j in (p.k - 1, p.k, p.k + 1)
        )
        scores.append(
            (
                main["cases"],
                main["groups"],
                len(targets),
                exposed,
                carried,
                main["mean"],
                ans["before"]["mean"],
                main["verdict"],
            )
        )
    return scores


def report(rows, ref):
    for level, worlds, obs in zip(TILTS, zip(*rows), ref, strict=True):
        counts = Counter(r[-1] for r in worlds)
        result = dict(
            tilt=level,
            worlds=len(worlds),
            leads=counts["lead"],
            fails=counts["fails"],
            unsupported=counts["unsupported"],
            unclear=counts["inconclusive"],
        )
        for j, key in enumerate(
            ("cases", "groups", "possible_edits", "in_scored_C", "in_controls")
        ):
            result[key] = mean(r[j] for r in worlds)
        for j, key in [(5, "step"), (6, "preceding")]:
            values = np.array([r[j] for r in worlds if r[j] is not None])
            low, mid, high = np.quantile(values, [0.025, 0.5, 0.975])
            tail = (1 + int(np.sum(abs(values - mid) >= abs(obs[j] - mid)))) / (len(values) + 1)
            for tag, v in zip(
                ("unshifted", "lo", "median", "hi", "n", "tail"),
                (obs[j], low, mid, high, len(values), tail),
                strict=True,
            ):
                result[f"{key}_{tag}"] = v
        yield result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--worlds", type=int, default=999)
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    calls, broken = read(args.data)
    rows = dict(enumerate(records(args.data / MAIN, MAIN_SHA), 2))
    band = linked(calls, broken, rows, dbs(args.data))[0]
    worker = partial(shifted, by=scenes(calls), masks=wear(), band=band)
    ref = worker(-1)
    with cf.ProcessPoolExecutor(args.workers) as pool:
        rows = list(pool.map(worker, range(args.worlds), chunksize=15))
    write(args.out, "spectrum_shifts", report(rows, ref))


if __name__ == "__main__":
    main()
