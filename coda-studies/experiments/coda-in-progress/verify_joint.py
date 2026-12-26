"""Independent decimal reconstruction of the all-orders, all-gaps direct timing test."""

import csv
from collections import defaultdict
from decimal import Decimal as D
from itertools import product, combinations
from pathlib import Path
import sys


def load(file):
    with file.open(encoding="utf-8-sig", newline="") as src:
        return list(csv.DictReader(src, delimiter="\t" if file.suffix == ".tsv" else ","))


def inputs(data, mask):
    records = load(data / "S19A/dswp-2014-2016-retagged-maor-2025.csv")
    bound = {
        x["tag"][-4:]: [1000 * D(x[k]) for k in ("on_whale_s", "off_whale_s")] for x in load(mask)
    }
    by_tag = defaultdict(list)
    times = {}
    for i, r in enumerate(records, 2):
        t = D(r["TsTo"]) * 1000
        v = [t]
        for j in range(1, min(41, int(D(r["nClicks"])))):
            interval = D(r["ICI" + str(j)] or 0)
            if interval <= 0:
                break
            v.append(v[-1] + 1000 * interval)
        times[i] = v
        by_tag[r["Tag"][-4:]].append(i)
    for tag, rows in by_tag.items():
        low, high = bound[tag]
        role = {i: int(records[i - 2]["Whale"]) for i in rows}
        section = {i: (records[i - 2]["REC"], records[i - 2]["Bout"]) for i in rows}
        start = {i: times[i][0] for i in rows}
        ok = [i for i in rows if start[i] >= low and times[i][-1] <= high]
        for c in ok:
            if records[c - 2]["Focal"] not in ("1", "1.0") or role[c] != 1:
                continue
            pool = [
                i
                for i in ok
                if abs(start[i] - start[c]) <= 2000
                and role[i] > 1
                and section[i] == section[c]
                and records[i - 2]["Focal"] in ("0", "0.0")
            ]
            for a, b in combinations(sorted(pool, key=lambda i: (start[i], i)), 2):
                if start[b] - start[a] >= 150 or role[a] == role[b]:
                    continue
                ids = (a, b, c)
                conflict = []
                for x in ids:
                    other = [
                        u
                        for y in rows
                        if y != x
                        for u in times[y]
                        if start[x] - 10 <= u <= times[x][-1] + 10
                    ]
                    conflict.append(
                        [min((abs(t - u) for u in other), default=D("Infinity")) for t in times[x]]
                    )
                yield ids, [times[x] for x in ids], conflict


def drop(marks, distances):
    choices = [i for i, d in enumerate(distances) if d <= 10]
    for keep in product((False, True), repeat=len(choices)):
        mask = dict(zip(choices, keep, strict=True))
        result = [v for j, v in enumerate(marks) if mask.get(j, True)]
        if len(result) >= 3:
            yield result


def direct(d):
    return (
        d / (D("1.0001") if d >= 0 else D(".9999")) - 15 - D(30000) / 1435,
        d / (D(".9999") if d >= 0 else D("1.0001")) + 15 + D(20000) / 1435,
    )


def verify(s, x):
    if x == D("-Infinity"):
        assert not s
    else:
        assert abs(D(s) - x) < D("0.0000000051"), (s, x)


def get(rows, f):
    a, b, c = rows
    i = {"onset": 0, "interval": 1, "two_intervals": 2, "all": -1}[f]
    if min(len(a), len(b)) <= i:
        return [], []
    early, late = sorted((a[i], b[i]))
    return [direct(t - early) for t in c], [direct(t - late) for t in c]


def limit(rows, f, steps, where, indicator):
    early, late = get(rows, f)
    new = early if indicator.startswith("both") else late
    optimistic = int("possible" in indicator)
    best = D("-Infinity")
    pos = None
    for j in range(len(new) - steps):
        if where == "first" and j > 0:
            break
        if new[j][1 - optimistic] < 0 and late[j + steps][optimistic] > best:
            pos = j + 1
            best = late[j + steps][optimistic]
    return best, pos


def check(data, mask, out):
    expected = {tuple(int(r[x]) for x in "ABC"): r for r in load(out / "joint_triples.tsv")}
    direct_rows = [r for r in load(out / "joint_margins.tsv") if r["path"] == "direct"]
    n = 0
    for ids, rows, conflict in inputs(data, mask):
        rec = expected.pop(ids)
        assert any(min(v) <= 2 for v in conflict) == bool(int(rec["shared"]))
        possibilities = list(product(*(drop(t, d) for t, d in zip(rows, conflict, strict=True))))
        assert len(possibilities) == int(rec["readings"])
        assert sum(abs(a[0] - b[0]) < 150 for a, b, c in possibilities) == int(rec["near_readings"])
        subset = [r for r in direct_rows if tuple(int(r[x]) for x in "ABC") == ids]
        assert len(subset) == 12
        for r in subset:
            f = r["feature"]
            left, right = get(rows, f)
            for k, (lo, hi) in enumerate(right[:2], 1):
                verify(r[f"C{k}_lo"], lo)
                verify(r[f"C{k}_hi"], hi)
            for key in ("sure", "possible", "both_new", "both_possible"):
                args = f, int(r["steps"]), r["where"], key
                x, j = limit(rows, *args)
                verify(r[key], x)
                assert r[key + "_k"] == str(j or "")
                pick = max if "possible" in key else min
                edited = pick(limit(z, *args)[0] for z in possibilities)
                verify(r[key + "_edits"], edited)
            n += 1
        if ids == (1173, 1174, 1175):
            for r in load(out / "joint_changes.tsv"):
                edited = [
                    v
                    if not r["keep"] or int(r["keep"]) == i
                    else [q for q, d in zip(v, s, strict=True) if d > 2]
                    for i, v, s in zip(ids, rows, conflict, strict=True)
                ]
                c = edited[2]
                verify(r["C_second_ms"], c[2] - c[1])
                verify(r["C_third_ms"], c[3] - c[2])
                for i, (lo, hi) in enumerate(get(edited, r["feature"])[1][:4], 1):
                    verify(r[f"C{i}_lo"], lo)
                    verify(r[f"C{i}_hi"], hi)
    assert not expected and n == len(direct_rows) > 0
    print(n, "direct timing rows and all allowed deletions agree.")


if __name__ == "__main__":
    check(*map(Path, sys.argv[1:]))
