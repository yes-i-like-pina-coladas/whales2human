"""What the other Watkins hydrophones detected, independent of track assignment.
William A. Watkins Collection, courtesy of the New Bedford Whaling Museum and WHOI.
"""

import csv
import gzip
import random
from collections import Counter
from itertools import combinations, product
from statistics import median

import numpy as np

from corroborate import identities, locate, places
from records import HERE, S, rows, verify
from watkins import check


def perturb(gaps, rng):
    if rng is None:
        return list(gaps)
    return [max(0.005, g + rng.choice((-1, 1)) * rng.uniform(0.012, 0.030)) for g in gaps]


def trials():
    yield "observed", None
    for i in range(10):
        yield "decoy", random.Random(i)


def other_pair(out, panels):
    for name, (_, trios, _) in sorted(panels.items()):
        other = name[:6] + ("34" if name.endswith("12") else "12")
        if other not in panels:
            continue
        times = np.array(sorted(t / S for x in panels[other][2] for t in x.clicks))
        for tolerance in [0.001, 0.002]:
            tally = Counter()
            for group, rng in trials():
                for a, b, c in trios:
                    fit = []
                    for x in (a, b, c):
                        gaps = perturb([d / S for d in x.gaps], rng)
                        hits = places(gaps, times, tolerance)
                        fit.append([times[z[0]] for z in hits])
                    A, B, C = fit
                    ab = [
                        (t, u)
                        for t, u in product(A, B)
                        if abs(u - t - (b.t - a.t) / S) <= 0.05
                        and 0 < u - t < 0.15
                        and min(a.duration / S + t - u, b.duration / S) >= 0.1
                    ]
                    abc = any(
                        q < t and abs(q - t - (c.t - a.t) / S) <= 0.25
                        for (t, u), q in product(ab, C)
                    )
                    for key, v in zip(["A", "B", "C", "pair", "trio"], [A, B, C, ab, abc]):
                        tally[group, key] += int(bool(v))
            for group, n in (("observed", 1), ("decoy", 10)):
                out.put(
                    "untracked",
                    "table ms sample trials A B prior pair trio",
                    name,
                    int(tolerance * 1000),
                    group,
                    n * len(trios),
                    *(tally[group, z] for z in ("A", "B", "C", "pair", "trio")),
                )


def peaks():
    manifest = {r["path"]: r for r in rows(HERE / "references.tsv", "\t")}
    found = []
    for i in range(1, 5):
        k = f"w04-master-recount-peaks/90040CH{i}.txt"
        row = manifest[k]
        f = verify(HERE.parent / k, row["sha256"], row["bytes"])
        lines = f.read_text().splitlines()
        assert "60600 Hz" in lines[0]
        times = np.fromstring(" ".join(lines[2:]), dtype=float, sep=" ") / 60600
        assert np.all(np.diff(times) > 0)
        found.append(times)
    return found


def hits(centers, t, gaps):
    out = []
    for times in centers:
        lo, hi = times.searchsorted([t - 2, t + 2 + sum(gaps) + 0.005])
        pool = times[lo:hi]
        exact = [u for u in places(gaps, pool, 0.002) if abs(pool[u[0]] - t) <= 2]
        out.append(pool[list(exact[0])] if len(exact) == 1 else None)
    return out


def delay_ms(a, b):
    if a is not None and b is not None:
        return float(np.median(b - a) * 1000)


def inspect(out, centers, panels, annotations):
    found = {}
    pairs = set()
    for name, path in sorted(check().items()):
        if not name.startswith("90040"):
            continue
        d = {}
        with gzip.open(path, "rt") as f:
            delays = {
                (float(r["t_s"]), int(r["source"])): float(r["delay_ms"]) for r in csv.DictReader(f)
            }
        locate(panels[name][2], annotations, d)
        for i, j in combinations(sorted(d, key=lambda k: d[k][0]), 2):
            t, x, m, a = d[i]
            u, y, n, b = d[j]
            if 0 < u - t < 0.15 and min(t + x[-1], u + y[-1]) - u >= 0.1:
                pairs.add((i, j))
                shared = any(abs(p[0] - q[0]) <= 0.002 for p, q in product(m, n))
                copy = len(x) == len(y) and np.max(abs(np.diff(x) - np.diff(y))) <= 0.01
                diff = abs(median(delays[z] for z in m) - median(delays[z] for z in n))
                out.put(
                    "marked_pairs",
                    "table i j gap_ms shared copy dominant_A dominant_B delay_diff_ms",
                    name,
                    i + 1,
                    j + 1,
                    (u - t) * 1000,
                    shared,
                    bool(copy),
                    a,
                    b,
                    diff,
                )
        for i, v in d.items():
            found.setdefault(i, v)
    results = {}
    tally = Counter()
    for k, rng in trials():
        for i, (t, x, _, _) in sorted(found.items()):
            located = hits(centers, t, perturb(np.diff(x), rng))
            tally[k, sum(z is not None for z in located)] += 1
            if rng is None:
                results[i] = located
    for k, n in (("observed", 1), ("decoy", 10)):
        out.put(
            "peak_labels",
            "sample trials channels0 channels1 channels2 channels3 channels4",
            k,
            n * len(found),
            *(tally[k, h] for h in range(5)),
        )
    for i, j in sorted(pairs):
        X, Y = results[i], results[j]
        for q in (0, 2):
            a = delay_ms(X[q], X[q + 1])
            b = delay_ms(Y[q], Y[q + 1])
            delta = abs(a - b) if a is not None and b is not None else None
            for z in (q, q + 1):
                both = X[z] is not None and Y[z] is not None
                gap = (Y[z][0] - X[z][0]) * 1000 if both else None
                shared = any(abs(m - n) <= 0.002 for m, n in product(X[z], Y[z])) if both else None
                out.put(
                    "peak_pairs",
                    "i j channel A B gap_ms shared pair_delay_diff_ms",
                    i + 1,
                    j + 1,
                    z + 1,
                    X[z] is not None,
                    Y[z] is not None,
                    gap,
                    shared,
                    delta,
                )


def analyze(out, panels, book):
    other_pair(out, panels)
    centers = peaks()
    inspect(out, centers, panels, identities(book)["90040"])
    for name, (_, trios, _) in sorted(panels.items()):
        if not name.startswith("90040"):
            continue
        tally = Counter()
        for k, rng in trials():
            for trio in trios:
                seen = []
                for x in trio:
                    ps = hits(centers, x.t / S, perturb([d / S for d in x.gaps], rng))
                    seen.append(sum(v is not None for v in ps))
                for n in (2, 4):
                    tally[k, n, "AB"] += min(seen[:2]) >= n
                    tally[k, n, "ABC"] += min(seen) >= n
        for k, n in (("observed", 1), ("decoy", 10)):
            out.put(
                "peak_trios",
                "table sample trials AB_ge2 ABC_ge2 AB_4 ABC_4",
                name,
                k,
                n * len(trios),
                *(tally[k, m, who] for m in (2, 4) for who in ("AB", "ABC")),
            )
