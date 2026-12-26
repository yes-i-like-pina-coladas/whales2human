"""Same roster, one reflection and all admitted groups of deletions. See pair-path-plan.md."""

import sys
from collections import defaultdict
from decimal import Decimal as D
from math import ceil, floor
from pathlib import Path

import numpy as np
from scipy.io import loadmat

import causal_path
import credit
import paths061 as water
import records


def intervals(x, optional, trim):
    """Latest retained first and earliest retained second and last. Different worlds allowed."""
    times = x.times
    if len(times) < 3:
        raise ValueError("short train")
    fixed = [t for j, t in enumerate(times, 1) if not trim or (x.line, j) not in optional]
    first = min([times[-3], *fixed])
    last = max([times[2], *fixed])
    return first, times[0], times[1], last


def echo_limit(window, p, wear, h):
    if not h:
        return D(0)
    _, a, b, _ = window
    if a.tag == "091a":
        return
    f, z = p[a.tag]
    lo = floor(a.start / 1000) - 2 - h
    hi = ceil(max(a.end, b.end) / 1000) + 2 + h
    if not water.covered(a.tag, (lo, hi), wear):
        return
    start, stop = floor(lo * f), ceil(hi * f)
    if start < 0 or stop >= len(z):
        return
    y = z[start : stop + 1]
    if not np.all(np.isfinite(y)):
        return
    return 2 * max(D(0), D(float(y.max())) + water.DEPTH_ERROR) / water.EFFECTIVE


def compute(a, b, optional, trim, echo, d):
    x = intervals(a, optional, trim)
    y = intervals(b, optional, trim)
    return [
        causal_path.cap(reply[0], stim, d, echo)
        for caller, reply in [(x, y), (y, x)]
        for stim in caller[1:]
    ]


def summary(arm, d, trim, h, group):
    active = [(tag, post, vals) for tag, post, vals in group if vals is not None]
    row = [len(active), len(group) - len(active), len({x[0] for x in active})]
    for post in (False, True):
        sub = [(tag, x) for tag, yes, x in active if yes or not post]
        if post:
            row.extend((len(sub), len({tag for tag, x in sub})))
        for limit in (0, 100):
            row.append(sum(max(vals[1], vals[4]) < limit for _, vals in sub))
    water.put("COUNT", arm, d, trim, h, *row)


def report(root):
    paths = records.inputs(root, {"S19A", "S06"})
    data, wear = credit.read(paths["S19A"][0], records.DEPLOY)
    p = {}
    for path in paths["S06"]:
        d = loadmat(path, variable_names=["p", "fs"])
        f = d["fs"].item()
        if f not in {10, 12.5}:
            raise ValueError("sampling rate")
        p[path.name[5:9]] = f, d["p"].astype(float).flatten()
    optional = {u for group in credit.components(data, 10) for u in group}
    groups = defaultdict(list)
    print(
        "PAIR arm tag A B Cafter trim guard echo_ms A1_B1 A2_B1 Aend_B1 B1_A1 B2_A1 Bend_A1".replace(
            " ", "\t"
        )
    )
    print(
        "COUNT arm d trim guard usable abstain dates neither neither100 post post_dates post_neither post_neither100".replace(
            " ", "\t"
        )
    )
    for w in causal_path.pool(data, wear):
        arm, a, b, c = w
        post = int(bool(c and c.start > b.start))
        for h in (0, 1, 10, 30, 60):
            echo = echo_limit(w, p, wear, h)
            for trim in (0, 1):
                for d in (0, 20, 30):
                    scores = None if echo is None else compute(a, b, optional, trim, echo, d)
                    groups[arm, d, trim, h].append((a.tag, post, scores))
                    if d == 20:
                        water.put(
                            "PAIR",
                            arm,
                            a.tag,
                            a.line,
                            b.line,
                            post,
                            trim,
                            h,
                            *([echo, *scores] if scores is not None else ["NA"] * 7),
                        )
    for key in sorted(groups):
        summary(*key, groups[key])


if __name__ == "__main__":
    report(Path(sys.argv[1]))
