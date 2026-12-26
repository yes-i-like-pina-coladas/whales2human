"""Independent check of the conditional assignment and every illustrative coordinate.

Uses CSV line locators, decimal clocks, a separate depth extraction and a linear
program in seconds with free emission times and second-tag offset. No study imports.
"""

import csv
import hashlib
import math
import sys
from decimal import Decimal as D
from pathlib import Path
from statistics import median

import numpy as np
from scipy.io import loadmat
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
ANCHORS = {
    ("S01", "2171"): ((2205, 2206, 2210), (2493, 2494, 2498)),
    ("S01", "2182"): ((2216, 2217, 2219), (2504, 2505, 2507)),
    ("S19A", "2182"): ((2182, 2183, 2185), (2469, 2470, 2472)),
}


def load(path, delimiter="\t"):
    with open(path, encoding="utf-8-sig", newline="") as src:
        return list(csv.DictReader(src, delimiter=delimiter))


def verified(root):
    paths = {}
    for r in load(HERE / "inputs.tsv"):
        key = r["path"].split("/")[0]
        if key not in ("S01", "S19A") and not r["path"].endswith(
            ("090aprh10.mat", "090cprh10.mat", "090bprh10.mat")
        ):
            continue
        p = root / r["path"]
        with p.open("rb") as f:
            assert hashlib.file_digest(f, "sha256").hexdigest() == r["sha256"]
        paths[key if key in ("S01", "S19A") else p.name[5:9]] = p
    return paths


def slack(a, b, x, extent, eps=0.005):
    """Maximize distance inside |sX-sY| <= .150 subject to four observations."""
    #    X   Y   C   b clock   Xb  Cb  Ca  Ya   e1  e2 e3 e4   elapsed correction
    # The last variable is the slack. Supply both triangle inequalities.
    X, Y, C, K, Xb, Cb, Ca, Ya, e1, e2, e3, e4, J, L = np.eye(14)
    system = np.stack([X + K + Xb + e1 + J, C + K + Cb + e2, C + Ca + e3, Y + Ya + e4])
    times = np.array([float(b[x] - b[2]), 0, float(a[2] - a[0]), float(a[1 - x] - a[0])])
    bounds = (
        [(None, None)] * 4
        + [(0, 10 / 1450), (0, None), (0, 10 / 1450), (extent / 1550, None)]
        + [(-eps, eps)] * 4
        + [(-0.005, 0.005), (None, None)]
    )
    res = linprog(
        -L,
        A_ub=np.stack([X - Y + L, Y - X + L]),
        b_ub=[0.15, 0.15],
        A_eq=system,
        b_eq=times,
        bounds=bounds,
        method="highs",
    )
    assert res.success and np.max(np.abs(system @ res.x - times)) < 1e-8
    return -res.fun


def times(row):
    t = [D(row["TsTo"])]
    for j in range(1, int(float(row["nClicks"]))):
        t.append(t[-1] + D(row[f"ICI{j}"]))
    return t


def check(root, folder):
    paths = verified(root)
    src = {k: load(paths[k], ",") for k in ("S01", "S19A")}
    pressure = {}
    for tag in ("090a", "090b", "090c"):
        r = loadmat(paths[tag], variable_names=["p", "fs"])
        assert r["fs"].item() == 10
        pressure[tag] = r["p"].astype(float).flatten()

    matched = {}
    for key, lines in ANCHORS.items():
        matched[key] = tuple([times(src[key[0]][i - 2]) for i in triple] for triple in lines)
    count = 0
    for row in load(folder / "wearer_bound.tsv"):
        if (row["mode"], row["half_s"]) != ("first", "10"):
            continue
        q, r = matched[row["source"], row["line"]]
        a = [t[0] for t in q]
        b = [t[0] for t in r]
        x = int(row["b_sender"] == "B")
        extremes = []
        for tag, offset, fn in [("090a", 0, max), ("090c", -4789, min)]:
            center = (a[0] + offset) * 10
            ix = np.arange(math.floor(center) - 105, math.ceil(center) + 106)
            mask = (ix > float(center) - 101) & (ix < float(center) + 101)
            extremes.append(D(str(fn(pressure[tag][ix[mask]]))))
        depth = max(D(0), extremes[1] - extremes[0] - 20)
        # Reconstruct the four observations without the timing counter's code.
        loss = (b[x] + a[2] - b[2] - a[1 - x]) + depth / 1550 - D(20) / 1450 - D(".025")
        assert abs(float(loss) * 1000 - float(row["lower_ms"])) < 1e-6
        got = slack(a, b, x, float(depth))
        assert abs(got - (0.15 - max(0.0, float(loss)))) < 1e-8
        assert (got <= 0) == (row["excludes"] == "1")
        count += 1
    assert count == 6

    n = 0
    worst = 0.0
    for r in load(folder / "joint_locations.tsv"):
        qs, rs = matched[r["source"], r["line"]]
        a = [float(x[0] - qs[0][0]) for x in qs]
        delays = [list(map(lambda x, y: float(y - x), q, t)) for q, t in zip(qs, rs, strict=True)]
        b = [t + (d[0] if r["mode"] == "first" else median(d)) for t, d in zip(a, delays)]

        def summarize(tag, t):
            at = math.floor(t * 10)
            v = pressure[tag][at - 9 : at + 1]
            return max(0.0, float(np.mean(v) if r["depth"] == "mean" else np.median(v)))

        z = summarize("090b", rs[0][0]) - summarize("090a", qs[0][0])
        for i, k in enumerate("ABC"):
            x, y, t = [float(r[k + "_" + s]) for s in ("x", "y", "time")]
            v = float(r["speed"])
            left = t + math.hypot(x, y) / v
            right = t + math.hypot(float(r["H_m"]) - x, y, z) / v + float(r["offset_s"])
            worst = max(worst, abs(left - a[i]), abs(right - b[i]))
        g = float(r["B_time"]) - float(r["A_time"])
        expected = {
            "together": 0,
            "earlier": -0.25,
            "later": 0.25,
            "stagger": float(qs[0][-1] - qs[0][0]) + 0.25,
        }
        assert abs(g - expected[r["version"]]) < 1.01e-6
        n += 1
    assert n > 0 and worst < 1.1e-6
    print(
        f"Verified {count} pressure and clock bounds against linear programs, {n} geometries, "
        f"worst arrival error after rounding {worst * 1e6:.3f} microseconds."
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check(Path(sys.argv[1]), Path(sys.argv[2]) if len(sys.argv) > 2 else HERE / "results")
