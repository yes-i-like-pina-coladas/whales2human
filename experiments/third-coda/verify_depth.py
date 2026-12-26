"""Independent, two-start support check. No return row is used. See depth-gap.md."""

import hashlib
import sys
from csv import DictReader
from decimal import Decimal
from math import ceil, floor
from pathlib import Path

import numpy as np
from scipy.io import loadmat
from scipy.optimize import linprog

HERE = Path(__file__).parent
KEYS = {
    "S01": {
        "2171": {"090a": [2205, 2206], "090b": [2493, 2494]},
        "2182": {"090a": [2216, 2217], "090b": [2504, 2505]},
    },
    "S19A": {"2182": {"090a": [2182, 2183], "090b": [2469, 2470]}},
}


def read(root):
    times = {}
    pressure = {}
    with open(HERE / "inputs.tsv") as src:
        for r in DictReader(src, delimiter="\t"):
            kind = r["path"].split("/")[0]
            filename = root / r["path"]
            if kind not in KEYS and not filename.name.startswith("sw15_090"):
                continue
            with open(filename, "rb") as f:
                assert hashlib.file_digest(f, "sha256").hexdigest() == r["sha256"]
            if kind in KEYS:
                wanted = {
                    i for example in KEYS[kind].values() for pair in example.values() for i in pair
                }
                with open(filename, encoding="utf-8-sig") as f:
                    for i, row in enumerate(DictReader(f), 2):
                        if i in wanted:
                            times[kind, i] = (row["REC"][2:6], Decimal(row["TsTo"]))
            else:
                data = loadmat(filename, variable_names=["p", "fs"])
                assert data["fs"].item() == 10
                pressure[filename.name[5:9]] = data["p"].astype(float).flatten()
    return times, pressure


def check_lp(local, remote, lower):
    """Can the two emissions both reproduce the arrivals and meet the 150 ms rule?"""
    # Two source times in the same recorder clock, two travel times,
    # independent mark errors, one signed drift in elapsed time, margin.
    tx, ty, txd, tyd, ex, ey, j, m = np.eye(8)
    free = (None, None)
    res = linprog(
        -m,
        A_eq=np.array([tx + txd + ex, ty + tyd + ey + j]),
        b_eq=[local, remote],
        A_ub=np.stack([m + tx - ty, m + ty - tx]),
        b_ub=[0.15, 0.15],
        bounds=[free, free, (0, 10 / 1450), (lower / 1550, None)] + [(-0.005, 0.005)] * 3 + [free],
        method="highs",
    )
    assert res.success
    return -res.fun


def run(root, folder):
    times, p = read(root)
    with open(folder / "depth_gap.tsv") as f:
        reports = {
            (r["source"], r["line"], r["tag"], int(r["half_s"])): r
            for r in DictReader(f, delimiter="\t")
            if r["timing"] == "first"
        }
    total = 0
    for table, entries in KEYS.items():
        for label, both in entries.items():
            for tag, (i, j) in both.items():
                for g in (10, 30, 60, 120, 300, 600):
                    k = reports[table, label, tag, g]
                    assert times[table, i][0] == tag == times[table, j][0]
                    t = times[table, i][1]
                    gap = times[table, j][1] - t
                    offset = {"090a": 4789, "090b": 3340}[tag]
                    shallow = max(p[tag][floor((t - g) * 10) : ceil((t + g) * 10) + 1])
                    z = t - offset
                    deep = min(p["090c"][floor((z - g) * 10) : ceil((z + g) * 10) + 1])
                    assert (
                        abs(float(k["shallow_max"]) - shallow) < 1e-6
                        and abs(float(k["deep_min"]) - deep) < 1e-6
                    )
                    lower = max(Decimal(0), Decimal(str(deep)) - Decimal(str(shallow)) - 20)
                    for local, remote, name in [(0, gap, "A_local_ms"), (gap, 0, "B_local_ms")]:
                        got = check_lp(float(local), float(remote), float(lower))
                        margin = Decimal(".15") - Decimal(k[name]) / 1000
                        assert abs(got - min(0.15, float(margin))) < 1e-8
                        total += 1
    assert total == 72
    print(f"Verified {total} two-start bounds against linear programs without C's return.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    run(Path(sys.argv[1]), Path(sys.argv[2]) if len(sys.argv) > 2 else HERE / "results")
