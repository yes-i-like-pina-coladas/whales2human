"""Independent catalogue, budget and finite-aperture checks. No study imports."""

import csv
from collections import Counter, defaultdict
from datetime import datetime
from decimal import Decimal as D
from itertools import accumulate
from math import acos, cos, radians
from pathlib import Path
import sys


def load(path):
    with open(path, encoding="utf-8-sig", newline="") as src:
        return list(csv.DictReader(src, delimiter="\t" if path.suffix == ".tsv" else ","))


def rows(base):
    survey = load(base / "hawaii-codas-encounters.csv")
    intervals = defaultdict(list)
    for r in load(base / "hawaii-codas-noaa-times.csv") + load(
        base / "hawaii-coda-effect-detections.csv"
    ):
        if r.get("species", "Sperm whale") != "Sperm whale":
            continue
        name = r.get("encounter")
        if "species" not in r:
            key = [
                s["encounter"]
                for s in survey
                if (s["detections"], s["cruise"]) == (r["detection"], r["cruise"])
                and len(s["encounter"]) > 10
            ]
            if not key:
                continue
            (name,) = key
        first = datetime.fromisoformat(name[:10])
        a, b = [
            int((datetime.fromisoformat(r[k]) - first).total_seconds()) * 1000
            for k in ("start_utc", "end_utc")
        ]
        intervals[name].append((a, b if "species" in r else b + D("59999.9999")))
    catalog = defaultdict(dict)
    for n, r in enumerate(load(base / "hawaii-codas.csv"), 2):
        label = r["encounter"]
        (metadata,) = [d for d in survey if d["encounter"] == label]
        if D(r["likely"]) < D(".5") or set(r["flags"].split()) & {"endfire", "double"}:
            continue
        t = D(r["start"]) * 1000
        if not any(a <= t <= D(r["end"]) * 1000 <= b for a, b in intervals[label]):
            continue
        if not metadata["cable_front_m"] or not metadata["cable_rear_m"]:
            continue
        marks = list(accumulate(map(D, r["gaps_ms"].split()), initial=t))
        catalog[label][n] = (
            marks,
            D(r["delay_ms"]),
            D(r["level_db"]),
            float(metadata["cable_rear_m"]) - float(metadata["cable_front_m"]),
        )
    return catalog


def extract(catalog):
    for name, pool in catalog.items():
        starts = Counter(v[0] for v, _, _, _ in pool.values())
        for i, (v, x, d, lng) in pool.items():
            if starts[v[0]] != 1:
                continue
            later = [
                (z, j, y, e)
                for j, (z, y, e, _) in pool.items()
                if v[0] < z[0] <= min(v[0] + 2000, v[-1])
            ]
            if not later:
                continue
            z, j, y, e = min(later)
            if z[0] == v[-1] or starts[z[0]] != 1 or abs(x - y) < 1:
                continue
            k = sum(t <= z[0] for t in v)
            third = [
                a
                for w, a, p, _ in sorted(later)
                if z[0] < w[0] <= z[0] + 150 and w[0] < v[-1] and min(abs(p - y), abs(p - x)) >= 1
            ]
            main = 2 <= k <= 4 and 35 <= z[0] - v[k - 1] <= 350
            yield name, i, j, third, main, min(d, e) >= 12


def geometry(lng, h, r, q, wide):
    dl, dd, theta = (2, 1, 15) if wide else (1, 0.25, 5)

    def interval(t, d):
        # Use the signs of delay bounds to choose extremes of speed / length.
        a, b = -float(t) - dd, -float(t) + dd
        low = a * (1.450 / (lng + dl) if a >= 0 else 1.560 / (lng - dl))
        high = b * (1.560 / (lng - dl) if b >= 0 else 1.450 / (lng + dl))
        assert low <= 1 and high >= -1
        return acos(min(1, high + (lng + dl) / (2 * d))), acos(max(-1, low))

    a, b = interval(r, h)
    c, d = interval(q, h / 2)
    if a > d:
        angle = a - d
    elif c > b:
        angle = c - b
    else:
        angle = 0
    return h * (1 - max(0, cos(max(0, angle - radians(theta)))))


def limit(t, delta=0, gap=0):
    u = max(D(t) * 10000 / D(s) for s in (9999, 10001)) + 10 + D(delta)
    return max(
        float((u * c + abs(u) * 12 + 20000 - D(gap) * 1000) / (c - 15)) for c in (1450, 1560)
    )


def run(base, out):
    cat = rows(base)
    cases = load(out / "pacific_pairs.tsv")
    expected = {(int(x["C"]), int(x["B"])): x for x in cases}
    counts = load(out / "pacific_bridges.tsv")
    budget = {
        (int(x["recipient"]), int(x["cue"]), int(x["k"]), int(x["j"]), x["model"]): x
        for x in counts
    }
    tape = load(base / "hawaii-codas-minutes.csv")
    names = set()

    def file(tag, t):
        answers = [
            r["file"]
            for r in tape
            if r["encounter"] == tag and D(r["start"]) <= t / 1000 < D(r["start"]) + D(r["seconds"])
        ]
        return answers[0] if len(answers) == 1 else ""

    for tag, i, j, third, main, loud in extract(cat):
        row = expected.pop((i, j))
        assert list(map(int, row["third"].split())) == third
        assert main == int(row["main"]) and loud == int(row["loud"])
        if main or loud:
            names.update(file(tag, t) for n in (i, j) for t in cat[tag][n][0])
        for a, b in [(i, j), (j, i)]:
            v, r, _, length = cat[tag][a]
            z, q, _, _ = cat[tag][b]
            for k, (x, y) in enumerate(zip(v, v[1:]), 1):
                for m, t in enumerate(z, 1):
                    if not x <= t < y:
                        continue
                    for model in ("standard", "wide"):
                        item = budget.pop((a, b, k, m, model))
                        dt = y - t
                        vals = [limit(dt), limit(dt + r - q, 2 if model == "wide" else 0.5)]
                        assert abs(float(item["near"]) - vals[0]) < 5.2e-9
                        assert abs(float(item["far"]) - vals[1]) < 5.2e-9
                        assert item["cue_file"] == file(tag, t) and item["next_file"] == file(
                            tag, y
                        )
                        limits = {0: min(vals)}
                        for h in (100, 250, 500, 1000, 2000, 5000, 10000):
                            term = geometry(length, h, r, q, model == "wide")
                            limits[h] = min(vals[1], limit(dt, gap=term))
                        for y0 in (0, 50, 100):
                            key = next((str(h) for h in limits if limits[h] < y0), "")
                            assert item["at_" + str(y0)] == key
    assert not expected and not budget
    assert names == {r["file"] for r in load(out / "pacific_files.tsv")}
    print(
        sum(len(v) for v in cat.values()),
        "rows",
        len(cases),
        "pairs",
        len(counts),
        "budget rows",
        len(names),
        "files agree",
    )


if __name__ == "__main__":
    run(Path(__file__).resolve().parents[1], Path(sys.argv[-1]))
