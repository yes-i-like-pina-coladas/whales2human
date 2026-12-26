"""Stereo checks for cues intervening after both trains are under way."""

import argparse
from itertools import combinations
from pathlib import Path
import numpy as np

from context import pressure
from direction import join, readout
from inside import Window, flow, Library
from inside_score import losses
from news import U
from pending import GROUP, read, scenes, wear, write
from prior_bearing import audit, earlier, classify, combine
from stereo import bank, FS

ERRORS = (0, 1, 2, 4, 8)


def trajectory(points, e):
    together, separate = 0.0, 0.0
    for (a, x, i), (b, y, j) in combinations(points, 2):
        excess = max(0.0, abs(x - y) - 2 * e)
        rate = 0.0 if excess == 0 else excess * FS / abs(b - a) if a != b else float("inf")
        together = max(together, rate)
        if i == j:
            separate = max(separate, rate)
    return together, separate


def scale(points):
    t = sorted(x for x, _, _ in points)
    return t[-1] - t[0], min(y - x for x, y in zip(t, t[1:]))


def controls(table):
    sets = []
    for i, seq in table.items():
        for j in range(len(seq) - 3):
            times = [(v.sample, v.lag, i) for v in seq[j : j + 4] if v.lag is not None]
            if len(times) == 4:
                sets.append((i, scale(times), [trajectory(times, e)[0] for e in ERRORS]))
    return sets


def readings(w, shift, table, six):
    def positions(x, k, start):
        return [
            (v.sample + start, v.lag, x.line) for v in table[x.line][0 if six else k - 1 : k + 1]
        ]

    return positions(w.c, w.k, 0), positions(w.b, w.j, shift)


def template(w, seq, tables, six):
    details = {}
    decisions = []
    for label, table in tables.items():
        c, b = readings(w, 0, table, six)
        t = min(w.c.start, w.b.start)
        h, g = ([x[2] for x in earlier(y, t, seq, table)] for y in (w.c, w.b))
        status, diff, margin = classify([v[1] for v in c], [v[1] for v in b], h, g)
        decisions.append((status, diff, margin))
        details.update(
            {
                label + "_" + k: v
                for k, v in dict(gap=diff, margin=margin, prior_c=len(h), prior_b=len(g)).items()
            }
        )
    return dict(prior=combine(*decisions), **details)


def rates(w, shift, table, library, six):
    c, b = readings(w, shift, table, six)
    data = c + b
    if any(v is None for _, v, _ in data):
        return
    span, tight = scale(data)
    for j, e in enumerate(ERRORS):
        one, two = trajectory(data, e)
        for close in (False, True):
            subset = [
                z[j]
                for i, (time, small), z in library
                if i not in (w.c.line, w.b.line)
                and (
                    not close
                    or (
                        time <= 2 * span
                        and span <= 2 * time
                        and small <= 2 * tight
                        and tight <= 2 * small
                    )
                )
            ]
            yield dict(
                error=e,
                span_ms=span * 1000 / FS,
                min_ms=tight * 1000 / FS,
                one=one,
                two=two,
                matched=int(close),
                windows=len(subset),
                at_least=sum(z >= one for z in subset),
                q95=float(np.quantile(subset, 0.95)) if subset else None,
                maximum=max(subset, default=None),
            )


def run(root, out):
    seq, raw, index = bank(root)
    calls = read(root)[0]
    by = scenes(calls)
    masks = wear()
    windows = [w for w in flow(by, masks) if isinstance(w, Window)]
    scores = Library(by, masks, windows, GROUP).score(
        [w for w in windows if w.c.line in index and w.b.line in index], GROUP
    )
    signals = pressure(root)
    maps = join(seq, raw, out)
    marks = sorted((t, x.line, k) for x in calls if x.tag == "061b" for k, t in enumerate(x.marks))
    details, speeds, external = [], [], []
    for internal in (False, True):
        tables = audit(seq, raw, marks, internal)
        libraries = {k: controls(v) for k, v in tables.items()}
        for case in scores:
            w = case.w
            idn = dict(C=w.c.line, k=w.k, B=w.b.line, j=w.j, internal=int(internal))
            now = readout(w, "inside", tables, maps, raw, signals)
            future = readout(w, "entire", tables, maps, raw, signals)
            m, n, *_ = losses(case.v)
            details.append(dict(**idn, gain=(m - n) / U, **now, full_prefix=future["supported"]))
            for six in [False, True] if w.c.line == 23 else [False]:
                opt = dict(**idn, marks=6 if six else 4)
                external.append(dict(**opt, **template(w, seq, tables, six)))
                if not now["both_cuts"]:
                    continue
                shift = maps[w.c.line, w.b.line]
                for label, table in tables.items():
                    speeds.extend(
                        dict(**opt, method=label, **row)
                        for row in rates(w, shift, table, libraries[label], six)
                    )
    write(out, "inside_audio", details)
    write(out, "inside_prior", external)
    write(out, "inside_rates", speeds)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
