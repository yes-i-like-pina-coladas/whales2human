"""Independent check of conditional spectra and codes against audited risk sets.

Use python3 -I -S verify_spectra.py DATA RESULTS. No imports from this study.
"""

from collections import Counter, defaultdict
import csv
from decimal import Decimal as D
from fractions import Fraction
import hashlib
from itertools import product
from math import sqrt, log
from pathlib import Path
from statistics import mean
import sys


def table(path):
    with open(path, encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t" if path.suffix == ".tsv" else ",")


def check(left, right):
    if abs(float(left) - float(right)) > 5.1e-9:
        raise ValueError(f"{left} differs from {right}")


def verify(root, out):
    base = Path(__file__).parent
    for entry in table(base / "inputs.tsv"):
        if entry["path"].split("/")[0] in ("S182C", "S19A", "S58B"):
            if hashlib.sha256((root / entry["path"]).read_bytes()).hexdigest() != entry["sha256"]:
                raise ValueError(entry["path"])
    meta = defaultdict(list)
    labels = defaultdict(list)
    for book, filename in [(meta, "codamd.csv"), (labels, "codasp.csv")]:
        for row in table(root / "S58B" / filename):
            book[int(row["codanum"])].append(row)
    bins = defaultdict(dict)
    counts = Counter()
    for row in table(root / "S182C/clickspec.csv"):
        i = int(row.pop("codanum"))
        j = int(row.pop("clicknum"))
        counts[i] += 1
        bands = [0.0] * 8
        for key, value in row.items():
            idx = int(float(key) / 1000) - 2
            if idx in range(8):
                if not float(value) > 0:
                    raise ValueError("bad power")
                bands[idx] += float(value)
        bins[i][j] = bands
    steps = defaultdict(dict)
    for line, r in enumerate(table(root / "S19A/dswp-2014-2016-retagged-maor-2025.csv"), 2):
        i = int(D(r["codaNUM2018"]))
        if r["Focal"] != "1.0" or len(meta[i]) != 1 or not r["Name"]:
            continue
        loc = meta[i][0]
        if loc["focal"] != "True" or loc["whale"] != r["Name"]:
            continue
        n = int(D(r["nClicks"]))
        gaps = [D(r[f"ICI{j}"] or 0) for j in range(1, min(41, n))]
        if n > 41 or min(gaps) <= 0 or abs(sum(gaps) - D(loc["Duration"])) > D(".001"):
            continue
        if n != counts[i] or sorted(bins[i]) != list(range(1, n + 1)):
            continue
        if len(labels[i]) != 1:
            continue
        s = labels[i][0]
        v = s["autovpkcodastr"]
        if s["focal"] != "True" or s["whale"] != r["Name"] or len(v) != n or set(v) - set("ai"):
            continue
        for k in range(1, n):
            diff = [log(x / y) * 10 / log(10) for x, y in zip(bins[i][k], bins[i][k + 1])]
            mu = sum(diff) / 8
            steps[line][k] = (
                Fraction(round(sqrt(sum((x - mu) ** 2 for x in diff) / 8) * 1e6), 10**6),
                Fraction(v[k - 1] != v[k]),
            )
    cases = [r for r in table(out / "cases.tsv") if r["panel"] == "wearer" and r["controls"]]
    check(len(cases), 102)
    details = {(int(r["C"]), r["what"]): r for r in table(out / "spectra_sets.tsv")}
    summaries = [
        r
        for r in table(out / "spectra.tsv")
        if r["sample"] == "base" and r["endpoint"] in ("across", "before", "change")
    ]
    diffs = defaultdict(lambda: defaultdict(list))
    for c in cases:
        k = int(c["k"])
        i = int(c["recipient"])
        ids = [int(x) for x in c["controls"].split(",") if k in steps[int(x)]]
        if k not in steps[i] or not ids:
            continue
        for j, key in enumerate(("dB", "switch")):
            got = details.pop((i, key))
            if got["controls"] != ",".join(map(str, ids)) or got["group"] != c["group"]:
                raise ValueError(i)
            vals = []
            for ordinal, a, b in [(k, "across", "control"), (k - 1, "before", "control_before")]:
                x = steps[i][ordinal][j]
                y = mean(steps[q][ordinal][j] for q in ids)
                check(x, got[a])
                check(y, got[b])
                vals.append(x - y)
                diffs[key, a][c["group"]].append(x - y)
            diffs[key, "change"][c["group"]].append(vals[0] - vals[1])
    if details or len(summaries) != 6:
        raise ValueError("wrong set count")
    for s in summaries:
        z = diffs[s["what"], s["endpoint"]]
        means = [mean(v) for v in z.values()]
        check(s["groups"], len(z))
        check(s["cases"], sum(map(len, z.values())))
        check(s["mean"], mean(means))
        count = sum(
            abs(sum(v * f for v, f in zip(means, signs))) >= abs(sum(means))
            for signs in product([-1, 1], repeat=len(means))
        )
        check(s["tail"], count / 2 ** len(z))
    print("Reproduced matched spectral and label contrasts, prior steps and exact tails.")


if __name__ == "__main__":
    verify(*map(Path, sys.argv[1:]))
