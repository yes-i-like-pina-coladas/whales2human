"""Recheck timing using the Decimal scan and an independent coverage algorithm.

A realized wait in [L,H] excludes latencies (H-D,L] for a universal
delay of at least D. Count distinct groups covering each latency.
"""

import argparse
from collections import defaultdict, Counter
from decimal import Decimal
from math import inf
from pathlib import Path
from statistics import median

from audit import load, read, scan, equal


def timing(rows, root):
    """Read pressure independently. The scored windows need no repaired samples."""
    from scipy.io import loadmat

    tracks = {}
    for path in (root / "S06").glob("*prh*.mat"):
        tag = path.name[5:9]
        if tag in {x[0] for x in rows.values()}:
            m = loadmat(path, variable_names=["p", "fs"])
            tracks[tag] = m["p"].ravel(), Decimal(str(m["fs"].item()))

    def echo(tag, t):
        data, rate = tracks[tag]
        if tag == "091a" and t >= 6432000:
            return None
        index = int(t * rate / 1000)
        block = [
            float(data[i])
            for i in range(index - 15, index + 1)
            if t - 1000 <= Decimal(i) * 1000 / rate < t and -5 <= data[i] <= 1300
        ]
        if len(block) >= 5:
            return (40 + max(0, 2 * median(block))) * 1000 / 1435

    for c, (tag, b, prev, stim, nxt) in rows.items():
        for path in ("direct", "surface"):
            vals = []
            for mark in (prev, nxt):
                if mark is None:
                    vals.extend((None, None))
                    continue
                d = float(mark - stim)
                left = right = 0
                if path == "surface":
                    left, right = echo(tag, mark), echo(tag, stim)
                if left is None or right is None:
                    vals.extend((None, None))
                    continue
                duration = d / (1.0001 if d >= 0 else 0.9999)
                last = d / (0.9999 if d >= 0 else 1.0001)
                vals.extend((duration - 15 - 30000 / 1435 - left, last + 15 + 20000 / 1435 + right))
            yield path, tag, c, b, vals


def minimum(points, a, b, d):
    # Evaluate coverage exactly at all endpoints of the excluded (open,closed] intervals.
    # After an endpoint the next value is the coverage at the next endpoint.
    events = defaultdict(list)
    current = Counter()
    for g, lo, hi in points:
        if hi - d >= lo:
            continue
        if hi - d < a <= lo:
            current[g] += 1
        if a <= hi - d < b:
            events[hi - d].append((g, 1))
        if a <= lo < b:
            events[lo].append((g, -1))
    v = len(current)
    for t in sorted(events):
        for g, delta in events[t]:
            current[g] += delta
            if current[g] == 0:
                del current[g]
        v = min(v, len(current))
    return v


def limit(points, a, b, q):
    if minimum(points, a, b, inf) < q:
        return inf
    m, n = 0, 1000
    while minimum(points, a, b, n) < q:
        n *= 2
    for _ in range(50):
        mid = (m + n) / 2
        if minimum(points, a, b, mid) < q:
            m = mid
        else:
            n = mid
    return (m + n) / 2


def run(root, mask, out):
    raw = read(root, mask)
    calls = {i: t for seq in raw[0].values() for i, t, _, _ in seq}
    rows = {}
    for name, tag, c, b, k, u, ids, _, _ in scan(*raw):
        if name == "wearer" and ids:
            t = calls[c]
            rows[c] = tag, b, t[k - 1], calls[b][0], t[k] if k < len(t) else None
    target = {
        (x["path"], int(x["C"])): x for x in load(out / "margins.tsv") if x["panel"] == "entry"
    }
    pool = defaultdict(list)
    for path, tag, c, b, vals in timing(rows, root):
        row = target.pop((path, c))
        assert int(row["B"]) == b
        for key, x in zip(("first_low", "first_high", "next_low", "next_high"), vals):
            if x is None:
                assert row[key] == ""
            else:
                equal(x, row[key])
        if vals[1] is None or vals[1] >= 0 or vals[2] is None:
            continue
        joint, ipi = int(row["clean"]), int(row["apart"])
        group = {"100b": "097a", "091a": "090a", "134a": "133a"}.get(tag, tag)
        for condition, active in (
            ("all", 1),
            ("joint", joint),
            ("ipi", ipi),
            ("both", joint * ipi),
        ):
            if active:
                pool[path, condition].append((group, *vals[2:]))
    assert not target
    results = load(out / "continuum.tsv")
    for line in results:
        a, b = float(line["start_ms"]), float(line["end_ms"])
        points = pool[line["path"], line["subset"]]
        if line["threshold"] == "individual":
            points = [(g, inf if lo >= b else -inf, hi) for g, lo, hi in points]
            b = a
        for q in (1, 2, 3):
            estimated = limit(points, a, b, q)
            given = float(line[f"bound_{q}"])
            if estimated == inf or given == inf:
                assert given == estimated
            else:
                equal(estimated, given)
        for d in (80, 100, 150, 200, inf):
            name = "stop" if d == inf else str(d)
            assert minimum(points, a, b, d) == int(line["min_" + name])
    print(
        f"Verified both paths on {len(rows)} matched entries and {len(results)} threshold panels."
    )


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("use Python without -O")
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("mask", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.mask, args.out)
