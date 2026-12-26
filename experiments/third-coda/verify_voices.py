"""Independent check of every published six-coda trajectory. No study imports.

Solve for moving-receiver arrival times from emitted clicks. Check separation
between sampled positions with a conservative speed margin. Run with asserts.
"""

import csv
import hashlib
import math
import sys
from decimal import Decimal
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.io import loadmat
from scipy.optimize import brentq, linprog

HERE = Path(__file__).resolve().parent
LABELS = {
    "three": "CVUVVC",
    "two_b": "CVCVCC",
    "merge_A": "CVCVVC",
    "merge_B": "CVVCVC",
    "distant_A": "CVUVVC",
    "distant_B": "CVUVVC",
    "one": "CCCCCC",
}


def table(path, sep="\t"):
    with open(path, newline="", encoding="utf-8-sig") as src:
        return list(csv.DictReader(src, delimiter=sep))


def archive(root):
    tracks = {}
    for entry in table(HERE / "inputs.tsv"):
        path = root / entry["path"]
        if entry["path"].startswith("S19A/"):
            tag = None
        elif path.name in ("sw15_090aprh10.mat", "sw15_090bprh10.mat"):
            tag = path.name[8]
        else:
            continue
        with path.open("rb") as f:
            if hashlib.file_digest(f, "sha256").hexdigest() != entry["sha256"]:
                raise ValueError(f"{path.name} differs")
        if tag is None:
            rows = table(path, ",")
        else:
            mat = loadmat(path, variable_names=("p", "fs"))
            assert mat["fs"].item() == 10
            tracks[tag] = np.maximum(0, mat["p"].astype(float).flatten())

    def marks(line):
        r = rows[line - 2]
        assert int(float(r["nClicks"])) == 5
        a = [Decimal(r["TsTo"])]
        for j in range(1, 5):
            a.append(a[-1] + Decimal(r[f"ICI{j}"]))
        return a

    return np.array([[marks(i + j) for j in range(6)] for i in [2180, 2467]], float), tracks


def pressure(track, t):
    j = math.floor(10 * t)
    return float(np.interp(10 * t - j, [0, 1], track[j : j + 2]))


def flight(source, emit, tag, track, k, v):
    # Find when the wavefront and moving receiver coincide. Relative clock
    # affects the pressure lookup on b even before measuring the travel time.
    def difference(delay):
        z = pressure(track, emit + delay + k)
        return delay * v - math.dist((tag, 0, z), source)

    return emit + k + brentq(difference, 0.0, 1.0, xtol=1e-14)


def trajectories(points, marks, depths, k, L):
    lo, hi = min(t for t, _, _ in points), max(marks[0].ravel().max(), marks[1].ravel().max() - k)
    tracks = {}
    speeds = {}
    # Include the partial sample intervals.
    for role, base in [("a", 0), ("b", k)]:
        track = depths[role]
        seg = track[math.floor((lo + base) * 10) : math.ceil((hi + base) * 10) + 1]
        speeds[role] = float(np.max(np.abs(np.diff(seg)))) * 10
        assert speeds[role] < 5
    grid = np.linspace(lo, hi, math.ceil((hi - lo) * 1000) + 1)
    tracks["a"] = np.zeros((len(grid), 2))
    tracks["b"] = tracks["a"] + [50, 0]
    for role in sorted({p[1] for p in points}):
        rows = sorted((t, p) for t, g, p in points if g == role)
        t = np.array([i for i, p in rows])
        xy = np.array([p[:2] for i, p in rows])
        assert np.min(np.diff(t)) > 0
        speed = np.max(np.linalg.norm(np.diff(xy, axis=0), axis=1) / np.diff(t))
        speeds[role] = math.hypot(speed, speeds["a"] if role == "C" else 0.0)
        tracks[role] = np.stack([np.interp(grid, t, x) for x in xy.T], axis=-1)
    assert np.linalg.norm(tracks["C"], axis=1).max() < L + 0.000002
    # Every intervening separation is at worst 10 m/s * 0.001 s smaller.
    lower = (
        min(
            np.linalg.norm(tracks[i] - tracks[j], axis=1).min()
            for i, j in combinations(tracks, 2)
            if {i, j} != {"C", "a"}
        )
        - 0.01
    )
    return max(speeds.values()), lower


def check_paths(marks, depths, folder, subset, local):
    delays = marks[1] - marks[0]
    if subset == "onset":
        ds = delays[:, :1]
    elif subset == "balanced":
        ds = (delays.max(axis=1, keepdims=True) + delays.min(axis=1, keepdims=True)) / 2
    else:
        ds = np.full((6, 1), -1449.6689)
    instant = (marks[0, 0, 0] + marks[1, 0, 0] - ds[0, 0]) / 2
    ideal = np.broadcast_to((marks[0] + marks[1] - ds) / 2, marks.shape).copy()
    ideal[1] += ds
    if subset == "onset":
        assert np.max(np.abs(ideal[:, :, 0] - marks[:, :, 0])) < 1e-10
    peak = 0.0
    models = {
        r["scenario"]: r
        for r in table(folder / "voice_models.tsv")
        if r["H"] == "50"
        and float(r["L"]) == local
        and r["speed"] == "1500"
        and r["subset"] == subset
    }
    raw = [
        r
        for r in table(folder / "voice_locations.tsv")
        if r["subset"] == subset and float(r["L"]) == local
    ]
    assert set(models) == set(LABELS) == {r["scenario"] for r in raw}
    assert len(raw) == 210
    for name, spec in LABELS.items():
        selected = [r for r in raw if r["scenario"] == name]
        model = models[name]
        arrivals = np.full(marks.shape, np.nan)
        times = np.full(marks.shape[1:], np.nan)
        pts = []
        k = float(model["offset_s"])
        assert abs(k - ((np.min(ds) + np.max(ds)) / 2 - (50 - local) / 1500)) < 1e-9
        for row in selected:
            j = int(row["a_line"]) - 2180
            idx = int(row["click"]) - 1
            g = row["source"]
            assert 0 <= j < 6 and 0 <= idx < 5 and g == spec[j]
            e = instant + float(row["emitted_rel_s"])
            point = tuple(float(row[f"{a}_m"]) for a in "XYZ")
            assert abs(point[2] - (pressure(depths["a"], e) if g == "C" else 5)) < 1e-6
            pts.append((e, g, point))
            times[j, idx] = e
            for b, (tag, x, off) in enumerate([("a", 0, 0), ("b", 50, k)]):
                arrivals[b, j, idx] = flight(point, e, x, depths[tag], off, 1500)
        err = np.abs(arrivals - ideal).max()
        peak = max(err, peak)
        assert err < 2e-9
        assert abs(np.abs(arrivals - marks).max() * 1000 - float(model["error_ms"])) < 2e-6
        ordered = all(
            times[j, -1] < times[end, 0]
            for j, end in combinations(range(6), 2)
            if spec[j] == spec[end]
        )
        assert np.all(np.diff(times, axis=1) > 0)
        assert ordered == (name != "one") == bool(int(model["ordered"]))
        gap = (times[3, 0] - times[2, 0]) * 1000
        length = np.ptp(times, axis=1)
        assert abs(gap - float(model["emission_ms"])) < 1e-6
        assert abs((length[-1] - length[0]) * 1000 - float(model["gain_ms"])) < 1e-6
        fast, lower = trajectories(pts, arrivals, depths, k, local)
        assert (fast <= 5 and lower >= 10 and ordered) == bool(int(model["feasible"]))
        assert abs(fast - float(model["peak_m_s"])) < 0.002
        if fast <= 5:
            assert lower - 0.00001 <= float(model["clearance_m"]) < lower + 0.01001
    return len(raw) * 2, peak


def error_lp(arrivals, v, speed, rate):
    # Times in ms. Ten corrected marks, five common emission times and the
    # minimum possible maximum deviation. Free origins. No source ranges.
    basis = np.eye(16)
    emit = basis[10:15]
    worst = basis[-1]
    lines = []
    limits = []
    for i, tag in enumerate(arrivals):
        pulse = basis[i * 5 : i * 5 + 5]
        for j, t in enumerate((tag - tag[0]) * 1000):
            lines.extend([pulse[j] - worst, -pulse[j] - worst])
            limits.extend([t, -t])
        for a, b in combinations(range(5), 2):
            dt = pulse[b] - pulse[a]
            de = emit[b] - emit[a]
            lines.extend(
                [
                    dt * (1 - speed / v) / (1 + rate) - de * (1 + speed / v),
                    de * (1 - speed / v) - dt * (1 + speed / v) / (1 - rate),
                    -dt,
                ]
            )
            limits.extend([0.0, 0.0, 0.0])
    res = linprog(worst, A_ub=lines, b_ub=limits, bounds=(None, None), method="highs")
    assert res.success
    return res.fun


def travel_check(marks, folder):
    """Solve the interval problem again with explicit timing and path variables."""
    mapping = {"x": 0, "A": 2, "B": 3, "y": 5}
    rows = table(folder / "voice_windows.tsv")
    assert len(rows) == 405
    a, b, e, ga, gb, la, lb = np.eye(7)
    for row in rows:
        left, right = [mapping[x] for x in row["pair"]]
        g, remote = marks[:, right, 0] - marks[:, left, 0]
        assert abs(g - float(row["gap_a_s"])) < 1e-8
        assert abs(remote - float(row["gap_b_s"])) < 1e-8
        s = float(row["speed"]) / 1450
        L = float(row["local_m"]) / 1450
        rho = float(row["ppm"]) * 1e-6
        eps = float(row["mark_ms"]) * 0.001
        A = [
            (1 - s) * e - (1 + s) * a,
            (1 - s) * a - (1 + s) * e,
            (1 - s) * e - (1 + s) * b,
            (1 - s) * b - (1 + s) * e,
            ga - (1 + rho) * a,
            (1 - rho) * a - ga,
            gb - (1 + rho) * b,
            (1 - rho) * b - gb,
        ]
        bounds = [(0, None)] * 3 + [(g - 2 * eps, g + 2 * eps), (0, None), (0, L), (0, L)]
        ends = []
        for sign in [1, -1]:
            sol = linprog(
                sign * gb,
                A_ub=A,
                b_ub=np.zeros(8),
                A_eq=[a - e - lb + la],
                b_eq=[0],
                bounds=bounds,
                method="highs",
            )
            assert sol.success
            ends.append(sign * (sol.fun - 2 * eps))
        assert abs(ends[0] - float(row["low_s"])) < 0.00000051
        assert abs(ends[1] - float(row["high_s"])) < 0.00000051
        assert int(row["inside"]) == int(ends[0] <= remote <= ends[1])
    print("Verified 810 conditional gap endpoints independently.")


def run(root, folder):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    marks, depths = archive(root)
    travel_check(marks, folder)
    checks = [
        check_paths(marks, depths, folder, subset, local)
        for subset in ["six", "onset", "balanced"]
        for local in [5, 10]
    ]
    print(
        f"Verified {sum(c for c, _ in checks)} arrival times and the full predicted paths. "
        f"Worst rounding discrepancy {max(p for _, p in checks) * 1e9:.3f} ns."
    )
    rows = table(folder / "voice_motion_limit.tsv")
    assert len(rows) == 180
    costs = []
    for row in rows:
        key = tuple(int(row[k]) for k in ("v", "speed", "ppm"))
        n = int(row["a_line"]) - 2180
        value = error_lp(marks[:, n, :], key[0], key[1], key[2] * 1e-6)
        assert value + 0.000001 >= float(row["necessary_ms"])
        if key == (1450, 5, 0):
            costs.append(round(value, 6))
    print(
        "Verified 180 motion bounds. Minimum tolerances for the relaxed primary model (ms)", costs
    )


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]) if len(sys.argv) > 2 else HERE / "results")
