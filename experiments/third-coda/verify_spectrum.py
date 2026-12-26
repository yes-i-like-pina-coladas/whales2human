"""Recount all spectral cells from the public labels and the two case indexes."""

import csv
import hashlib
import sys
from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = {
    "S58B/codamd.csv": "e3fc6b402eeafa94a168ed215255255ed3d3acbeef2d65abe54312526b42a899",
    "S58B/codasp.csv": "770af6f8057d6b88ccbf18b815015955795cbd7b20ae65733153d28cf117cb5b",
    "S19A/dswp-2014-2016-retagged-maor-2025.csv": "17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856",
}


def select(path, sep="\t"):
    with open(path, encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f, delimiter=sep)


def run(root, results, check):
    indexes = []
    for name, digest in DATA.items():
        path = root / name
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"{path} differs")
        multi = defaultdict(list)
        for i, row in enumerate(select(path, ","), 2):
            token = row.get("codanum", row.get("codaNUM2018")).strip()
            if token:
                multi[token].append((i, row))
        indexes.append({k: xs[0] for k, xs in multi.items() if len(xs) == 1})
    human, machine, locator = indexes
    calls = {i: r for i, r in enumerate(select(path, ","), 2)}

    def duration(r):
        return sum(
            Decimal(r.get("ICI" + str(j)) or "0") for j in range(1, int(Decimal(r["nClicks"])))
        )

    start = {i: Decimal(r["TsTo"]) for i, r in calls.items()}
    end = {i: start[i] + duration(r) for i, r in calls.items()}
    by = defaultdict(list)
    for i, r in calls.items():
        by[r["Tag"]].append(i)
    for ids in by.values():
        ids.sort(key=lambda i: (start[i], i))
    labels = defaultdict(lambda: {None: ""})
    for key in locator.keys() & human.keys():
        i, r = locator[key]
        m = human[key][1]
        a = machine.get(key, (0, {}))[1]
        if not (
            r["Focal"] and Decimal(r["Focal"]) == 1 and m["focal"].strip().casefold() == "true"
        ):
            continue
        n = int(Decimal(r["nClicks"]))
        if n < 3 or any(Decimal(r.get("ICI" + str(j)) or "0") <= 0 for j in range(1, n)):
            continue
        if not (m["Duration"] and r["Duration"]):
            continue
        z = Decimal(m["Duration"])
        if max(abs(z - Decimal(r["Duration"])), abs(z - duration(r))) > Decimal(".001"):
            continue
        h = m["handv"].strip()
        if h in ["i", "a"]:
            labels["human"][i] = h
        if a.get("focal", "").strip().casefold() == "true":
            v = a["autovbycoda"].strip()
            if v in ["i", "a"]:
                labels["automatic"][i] = v
                if v == h == a["handv"].strip():
                    labels["agreement"][i] = v

    cohorts = defaultdict(list)
    for clock, name in [("wait", "cases"), ("common", "fixed_cases")]:
        for row in select(results / (name + ".tsv")):
            if row.get("role", "wearer") != "wearer" or row["control"] == "joint":
                continue

            def index(col):
                s = row[col]
                return int(s) if s != "NA" else None

            a, b, c = (
                map(index, ("A_line", "B_line", "C_line"))
                if clock == "wait"
                else map(index, ("A", "B", "C"))
            )
            target = calls[a]
            ids = by[target["Tag"]]
            if c is not None and start[c] <= start[b]:
                c = None
            immediate = c is not None and ids.index(c) == ids.index(b) + 1
            prev = [
                j
                for j in ids
                if start[a] - 10 <= start[j] < start[a]
                and calls[j]["Whale"] == "1"
                and calls[j]["REC"] == target["REC"]
                and calls[j]["Bout"] == target["Bout"]
            ]
            old = prev[-1] if prev and end[prev[-1]] < start[a] else None
            if len(prev) > 1 and start[prev[-1]] == start[prev[-2]]:
                old = None
            if clock == "wait":
                assert old == index("prior_line")

            def alone(i):
                return i and not any(
                    i != j and start[j] <= end[i] and end[j] >= start[i] for j in ids
                )

            def five(i):
                return (
                    i
                    and calls[i]["guy_coda_type"].strip() == "1+1+3"
                    and Decimal(calls[i]["nClicks"]) == 5
                )

            case = (old, c, immediate, alone(old), alone(c), bool(five(old) and five(c)))
            for tag in ("all", row["tag"]):
                cohorts[clock, row["control"], tag, row.get("kind", row.get("arm"))].append(case)
    count = 0
    for exp in select(check / "spectra.tsv"):
        data = cohorts[tuple(exp[k] for k in ("clock", "control", "tag", "arm"))]
        counts = Counter()
        tag = labels[exp["method"]]
        for x, y, nxt, px, py, repeated in data:
            u = tag.get(x) if exp["clear"] == "0" or px else None
            v = tag.get(y) if exp["clear"] == "0" or py else None
            counts.update(n=1, post_calls=y is not None)
            if u:
                counts.update(earlier_labeled=1, earlier_i=u == "i")
            if v:
                counts.update(
                    labeled=1, post_i=v == "i", immediate_labeled=nxt, immediate_i=nxt and v == "i"
                )
            if u and v:
                counts.update(
                    pairs=1,
                    before_i=u == "i",
                    after_i=v == "i",
                    switches=u != v,
                    to_a=(u, v) == ("i", "a"),
                    to_i=(u, v) == ("a", "i"),
                    paired_113=repeated,
                    switches_113=repeated and u != v,
                )
        for k in list(exp)[6:]:
            if counts[k] != int(exp[k]):
                raise AssertionError((k, list(exp.values())[:6], counts[k], exp[k]))
            count += 1
    if count != 1536:
        raise AssertionError(count)
    print(f"Verified {count} spectral totals across both return clocks.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    run(
        Path(sys.argv[1]),
        HERE / "results",
        Path(sys.argv[2]) if len(sys.argv) > 2 else HERE / "results",
    )
