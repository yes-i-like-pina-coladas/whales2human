"""Audit the local release. This uses only shipped summaries and the Python standard library."""

import csv
from collections import defaultdict
import hashlib
from itertools import product
import json
from math import isclose, sqrt
from pathlib import Path
from statistics import mean, stdev
import sys

ROOT = Path(__file__).resolve().parent
STUDY = ROOT / "experiments/coda-in-progress"
OUT = STUDY / "results"


def read(path):
    with path.open(encoding="utf-8", newline="") as src:
        return list(csv.DictReader(src, delimiter="\t"))


def rows(name, **conditions):
    return [
        r for r in read(OUT / (name + ".tsv")) if all(r[k] == str(v) for k, v in conditions.items())
    ]


def same(a, b):
    if not isclose(float(a), float(b), rel_tol=0, abs_tol=0.000002):
        raise ValueError(f"{a} differs from {b}")


def validate():
    inventory = read(STUDY / "outputs.tsv")
    assert len(inventory) == 270
    assert {r["table"] for r in inventory} == {p.name for p in OUT.glob("*.tsv")}
    for entry in inventory:
        path = OUT / entry["table"]
        assert hashlib.sha256(path.read_bytes()).hexdigest() == entry["sha256"], path
    print("All 270 result files match the inventory.")


def score(v):
    return 300 if v is None else min(300, max(0, v - 100))


def entries(data):
    allcases = rows("cases", panel="wearer")
    refs = {int(r["recipient"]): r for r in allcases if r["controls"]}
    recent = {int(r["C"]): r for r in rows("transfer_cases", panel="core_wearer") if r["controls"]}
    assert len(allcases) == 107 and len(refs) == 102 and len(recent) == 12
    by_group = defaultdict(list)
    may = []
    for p in data["sets"]:
        case, *alternatives = p["r"]
        z = score(case[2]) - mean(score(x[2]) for x in alternatives)
        same(z, p["d"])
        if p["g"] == "May":
            row = recent.pop(p["id"])
            same(z, row["delta"])
            may.append(z)
        else:
            row = refs.pop(p["id"])
            same(z, row["difference"])
            assert p["g"] == row["group"]
            by_group[p["g"]].append(z)
        assert [x[0] for x in alternatives] == list(map(int, row["controls"].split(",")))
    assert not refs and not recent
    v = list(map(mean, by_group.values()))
    assert len(v) == 9
    avg = mean(v)
    half = 2.306004135 * stdev(v) / sqrt(9)
    tail = mean(
        abs(sum(z * k for z, k in zip(v, s))) >= abs(sum(v)) - 1e-6
        for s in product([-1, 1], repeat=9)
    )
    same(avg, -0.51618434)
    same(half, 4.50828425)
    same(tail, 0.7890625)
    same(mean(may), 24.83045258)
    print(
        f"102 comparisons in nine groups. Mean {avg:+.4f} ms, 95% limits {avg - half:.3f}, {avg + half:.3f}."
    )
    print(
        f"All 512 sign assignments. Two-sided tail {tail:.7f}. May on one day {mean(may):+.4f} ms."
    )


def laws():
    groups = {r["recipient"]: r["group"] for r in rows("cases", panel="wearer") if r["controls"]}
    for kind in ("direct", "surface"):
        trials = rows("margins", panel="entry", path=kind)
        assert len(trials) == 102
        spans = [
            (groups[r["C"]], float(r["next_low"]), float(r["next_high"]))
            for r in trials
            if r["first_high"] and float(r["first_high"]) < 0 and r["next_low"]
        ]
        for delay in (100, float("inf")):
            limits = {0, 200}
            for _, a, b in spans:
                limits.update(x for x in (a, b - delay) if 0 < x < 200)
            v = sorted(limits)
            times = v + [(x + y) / 2 for x, y in zip(v, v[1:])]
            minimum = min(len({g for g, a, b in spans if a >= t and b < t + delay}) for t in times)
            if kind == "direct":
                assert minimum == (3 if delay == 100 else 5)
            print(
                f"{kind}, {'100 ms delay' if delay == 100 else 'complete stop'} under a shared 0 to 200 ms threshold. At least {minimum} conflicting groups."
            )


def interior():
    seq = rows("inside_cases", source="primary", method="separate")
    assert len(seq) == 201 and len({r["C"] for r in seq}) == 158
    err = defaultdict(list)
    for r in seq:
        v, x, h, y = map(float, (r["M"], r["X"], r["H"], r["Y"]))
        u = min(550, max(150, v + 0.5 * (x - h)))
        same(u, r["update"])
        err[r["group"]].append(abs(y - v) - abs(y - u))
    gains = list(map(mean, err.values()))
    assert len(gains) == 10 and all(sum(gains) - x < 0 for x in gains)
    same(mean(gains), -1.28652820)
    print(
        f"201 decisions in ten groups. Half update saved {mean(gains):+.4f} ms. Negative on every group omission."
    )


def trio():
    seq = rows(
        "joint_margins", view="primary", feature="interval", path="direct", steps=1, where="any"
    )
    good = [r for r in seq if r["both_new"] and float(r["both_new"]) >= 0]
    assert len(seq) == 7 and [r["C"] for r in good] == ["1175"]
    same(good[0]["C2_lo"], 27.17856821)
    same(good[0]["C2_hi"], 92.03439194)
    pairs = rows("opportunities", source="S19A", scorable=1)
    assert len(pairs) == 6
    for p in pairs:
        a0, b0, a, b = [float(p[k + "_ms"]) for k in ("prior_A", "prior_B", "now_A", "now_B")]
        assert max(a, b) <= 0
        for feat in (lambda x, y: abs(x - y), lambda x, y: max(0, 150 - abs(x - y))):
            expected = feat(a0, b0)
            first, second, full = (
                feat(a, b0) - expected,
                feat(a0, b) - expected,
                feat(a, b) - expected,
            )
            assert min(abs(full - r) for r in (0, first, second, first + second)) < 1e-7
    (tail,) = rows("tail_comparison", source="S19A", C=1175, reading="listed", feature="overlap150")
    same(tail["own_error_ms"], 26.5251)
    same(tail["add_error_ms"], tail["joint_error_ms"])
    same(tail["joint_error_ms"], 5.0452)
    print(
        "One direct opportunity among seven near starts. All six forecastable combinations, near and offset, tie a rival under both features."
    )
    print("C1175 ending error 26.5251 ms from C, 5.0452 ms from either overlap or addition.")


def summaries():
    """Recount the other four studies. Inputs here are published, derived results."""
    import re
    from fractions import Fraction
    if not __debug__:
        sys.exit("Run again with Python assertions enabled.")
    checks = ROOT / "checks"
    exps = ROOT / "experiments"
    # Exclude the overlapping stereo subset. It repeats training examples.
    placement = (checks / "arrival-overlap/check.txt").read_text()
    counts = re.findall(r"^top tenth (106|091|140) (\d+) \[(\d+), (\d+), (\d+)\]", placement, re.M)
    assert len(counts) == 3 and {r[0] for r in counts} == {"106", "091", "140"}
    n, direct, moved, returned = (sum(int(t[k]) for t in counts) for k in range(1, 5))
    assert (n, direct, moved, returned) == (441, 56, 69, 369)
    print(f"Overlaps. Top tenth {direct}/{n}, allowing 2 ms {moved}/{n}.")
    # Use the per-date rows from the main panel, not the related alternate labelings.
    social = (checks / "third-listener/social.txt").read_text().split("panel 106a n,overlap,fit 85 52 51", 1)[1]
    four = re.findall(r"^(\d{3}[a-z]) n,ov,fit (\d+) (\d+) \d+ outcome sum ov,other \[([\d.]+), ([\d.]+)\]", social, re.M)[:4]
    assert [r[0] for r in four] == ["106a", "061b", "078a", "085a"]
    n, over, yes, ctrl = (sum(int(float(t[k])) for t in four) for k in range(1, 5))
    assert (n, over, yes, ctrl) == (85, 52, 20, 14)
    print(f"Third role. Conditional returns {yes}/{over} and {ctrl}/{n - over}.")
    # A shift scores as a win only when strictly less than 10% of choices beat it.
    desc = (exps / "descent-coordination/results/verify.txt").read_text().splitlines()
    ranks = [[Fraction(col) for col in line.split()[3:]] for line in desc[1:43]]
    assert len({line.split()[1] for line in desc[1:43]}) == 42
    sums = [sum(r < Fraction(1, 10) for r in col) for col in zip(*ranks, strict=True)]
    assert sums == [4, 12, 12]
    print(f"Descent. Of {len(ranks)} pairs, {sums[0]} observed and {sums[1]} at most with fixed labels.")
    third = read(exps / "third-coda/results/cases.tsv")
    groups = {}
    for arm in ("near", "stagger"):
        cohort = [r for r in third if r["role"] == "wearer" and r["control"] == "stagger" and r["kind"] == arm]
        assert len(cohort) == {"near": 19, "stagger": 20}[arm]
        groups[arm] = [r for r in cohort if r["C_count"] != "NA"]
    returns = [row for group in groups.values() for row in group]
    between = [int(r["n_other_starts_to_C"]) for r in returns]
    assert len(returns) == 10 and (min(between), max(between)) == (1, 6)
    assert all(r["first_after_pair"] == "0" for r in returns)
    print("Other starts before C. Range 1 to 6. No immediate next turn in these ten returns.")
    common = set.intersection(*({r["tag"] for r in g} for g in groups.values()))
    assert common == {"061b"}
    for selection, expected in [(None, [(4, 5), (3, 5)]), (common, [(1, 2), (3, 5)])]:
        got = []
        for g in groups.values():
            selected = [r for r in g if selection is None or r["tag"] in selection]
            got.append((sum(r["C_count"] == "5" for r in selected), len(selected)))
        assert got == expected
        print("Five-click returns.", "All dates" if selection is None else "Shared date", " and ".join(f"{h}/{n}" for h, n in got) + ".")


def manifest():
    rows = (ROOT / "SHA256SUMS").read_text().splitlines()
    seen = set()
    for line in rows:
        digest, name = line.split("  ", 1)
        file = (ROOT / name).resolve()
        if file in seen or not file.is_relative_to(ROOT) or not file.is_file():
            raise ValueError(f"Bad or missing entry {name}")
        seen.add(file)
        if hashlib.sha256(file.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Digest mismatch for {name}")
    print(f"Verified the SHA-256 digests of {len(seen)} listed files.")


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Run without -O.")
    manifest()
    summaries()
    validate()
    html = (ROOT / "one-more-click.html").read_text()
    data, _ = json.JSONDecoder().raw_decode(html.split("const DATA=", 1)[1])
    entries(data)
    laws()
    interior()
    trio()
