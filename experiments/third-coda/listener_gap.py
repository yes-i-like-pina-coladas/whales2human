"""Necessary travel-time tests for four already identified direct arrivals.

The optional reader needs Python alone and the small derived table. No input
recordings are sought or aligned. An absolute clock offset drops out.
"""

import argparse
import csv
import math
from itertools import product
from pathlib import Path

GAPS = ("xy", "xA", "Ay", "xB", "By")
MAIN = (5, 10, 5, 1000)
CONDITIONS = tuple(product([2, 5, 10], [5, 10, 20], [1, 5, 10], [0, 100, 1000]))


def limits(g, speed, local, ms, ppm, v=1450):
    eps, drift = ms / 1000, ppm / 1e6
    if not (
        math.isfinite(g) and 0 <= speed < v and local >= 0 and 0 <= drift < 1 and g > 2 * eps >= 0
    ):
        raise ValueError("Check clock, interval, distance and speed bounds")
    ratio = (v + speed) / (v - speed)
    m, M = (g - 2 * eps) / (1 + drift), (g + 2 * eps) / (1 - drift)
    lo = max(m / ratio, m - local / v)
    hi = min(M * ratio, M + local / v)
    return (1 - drift) * lo / ratio - 2 * eps, (1 + drift) * hi * ratio + 2 * eps


def measure(starts):
    if set(starts) != set("xABy") or not all(math.isfinite(x) for x in starts.values()):
        raise ValueError("All four direct onsets required")
    return {i + j: starts[j] - starts[i] for i, j in GAPS}


def compare(windows, remote):
    gaps = measure(remote)
    inside = {k: lo <= gaps[k] <= hi for k, (lo, hi) in windows.items()}
    if not inside["xy"]:
        return "abstain"
    excluded = "".join(who for who in "AB" if not (inside["x" + who] and inside[who + "y"]))
    return "exclude_" + excluded if excluded else "unresolved"


def analyze(out, tags):
    from records import S

    def observed(tag, lines):
        t = tags[tag]
        first = [t.calls[t.pos[j]].t for j in lines]
        return dict(zip("xABy", [(i - first[0]) / S for i in first]))

    a = measure(observed("090a", [2180, 2182, 2183, 2185]))
    b = observed("090b", [2467, 2469, 2470, 2472])
    for config in CONDITIONS:
        windows = {k: limits(g, *config) for k, g in a.items()}
        for k, g in measure(b).items():
            lo, hi = windows[k]
            out.put(
                "voice_windows",
                "speed local_m mark_ms ppm main pair gap_a_s gap_b_s low_s high_s "
                "nearest_edge_ms inside",
                *config,
                config == MAIN,
                k,
                a[k],
                g,
                lo,
                hi,
                1000 * min(g - lo, hi - g),
                lo <= g <= hi,
            )
        trials = [("none", 0), ("y", -200), ("y", 200)]
        trials += list(product(["A", "B", "AB"], [-150, -50, -25, 25, 50, 150]))
        for source, shift in trials:
            remote = {k: t + (shift / 1000 if k in source else 0) for k, t in b.items()}
            out.put(
                "voice_trials",
                "speed local_m mark_ms ppm main shifted ms status",
                *config,
                config == MAIN,
                source,
                shift,
                compare(windows, remote),
            )


def cli():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--remote",
        type=float,
        nargs=4,
        metavar=("x", "A", "B", "y"),
        help="four independently matched direct onset times (s) on a remote tag",
    )
    p.add_argument("--results", type=Path, default=Path(__file__).resolve().parent / "results")
    args = p.parse_args()
    with (args.results / "voice_windows.tsv").open() as f:
        rows = [r for r in csv.DictReader(f, delimiter="\t") if r["main"] == "1"]
    windows = {r["pair"]: limits(float(r["gap_a_s"]), *MAIN) for r in rows}
    if set(windows) != set(GAPS):
        p.error("Incomplete timing table")
    print("Conditional check of x, A, B and y. Read third-clock.md before interpreting.")
    print("V <= 5 m/s, local path <= 10 m, mark error <= 5 ms, clock rates within 1000 ppm.")
    if args.remote is None:
        print("Using the observed 090b gaps.")
        gaps = {r["pair"]: float(r["gap_b_s"]) for r in rows}
        starts = {"x": 0.0, **{k: gaps["x" + k] for k in "ABy"}}
    else:
        starts = dict(zip("xABy", args.remote))
    for k, g in measure(starts).items():
        lo, hi = windows[k]
        print(f"{k}  {g:10.6f} s  [{lo:.6f}, {hi:.6f}]  {'inside' if lo <= g <= hi else 'outside'}")
    status = compare(windows, starts)
    if status == "abstain":
        print("The C anchor fails. Abstain on both initiators.")
    elif status == "unresolved":
        print("Neither initiator is excluded as C. Identity remains open.")
    else:
        roles = " and ".join(status.split("_")[1])
        print(f"Inconsistent with C emitting {roles}, subject to the stated assumptions.")
    print("No implication about hearing or response.")


if __name__ == "__main__":
    cli()
