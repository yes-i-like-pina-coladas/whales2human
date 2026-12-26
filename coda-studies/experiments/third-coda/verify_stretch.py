"""Independent Decimal scan of repeated turns and all admissible scene positions."""

import csv
import hashlib
import sys
from collections import Counter, defaultdict
from decimal import Decimal as D
from itertools import pairwise, product
from pathlib import Path

HERE = Path(__file__).resolve().parent
PRIMARY = "106a 114b 119a 061b 078a 085a 090a 091a 097a 100b 103a 115b 133a 134a".split()
DIGEST = "17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856"
WEAR = "a0b497060102af95b64392ffe0b38e2e4267d6804df58b6800853fcb45f6a4ee"


def read(path, digest=None):
    if digest and hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"{path} differs")
    with path.open(encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f, delimiter="," if digest else "\t")


class Row:
    def __init__(self, line, r):
        self.line = line
        self.id = r["Whale"]
        self.tag = r["Tag"][-4:]
        self.scene = self.tag, r["REC"], r["Bout"]
        self.n = int(D(r["nClicks"]))
        self.type = r["guy_coda_type"].strip()
        self.start = D(r["TsTo"])
        self.gaps = []
        self.marks = [self.start]
        for j in range(1, self.n):
            v = D(r.get("ICI" + str(j)) or 0)
            if v <= 0:
                break
            self.gaps.append(v)
            self.marks.append(self.marks[-1] + v)
        self.end = self.marks[-1]
        self.length = self.end - self.start
        self.head = sum(self.gaps[:2])
        self.full = self.n == len(self.marks) and self.n >= 3 and bool(r["Focal"])


def pair(a, b):
    if not (a.ok and b.ok) or a.id == b.id:
        return
    g = b.start - a.start
    if g <= 2 and a.n == b.n and max(abs(i - j) for i, j in zip(a.gaps, b.gaps)) <= D(".01"):
        return
    if min(abs(i - j) for i, j in product(a.marks, b.marks)) <= D(".002"):
        return
    if D(".15") <= b.start - a.end <= D(".5"):
        return "stagger"
    if min(a.end, b.end) >= b.start + D(".1") and g <= D(".5"):
        return "near" if g < D(".15") else "offset"
    return "available"


def scan(tape, limits):
    tape.sort(key=lambda r: (r.start, r.line))
    counts = Counter(r.start for r in tape)
    prev = {}
    for i, y in enumerate(tape):
        y.ok = counts[y.start] == 1 and y.full
        j = prev.get(y.id)
        prev[y.id] = i
        if j is None:
            continue
        x = tape[j]
        if not (x.ok and y.ok and x.n == y.n and x.type == y.type):
            continue
        if x.type.lower() in ["", "na", "nan", "unid", "unknown", "?"]:
            continue
        if not (limits[0] <= x.start and x.end < y.start <= x.start + 20 and y.end <= limits[1]):
            continue
        if len({v.scene for v in tape[j : i + 1]}) > 1:
            continue
        pairs = []
        for a, b in pairwise(tape[j + 1 : i]):
            if a.start <= x.end:
                continue
            k = pair(a, b)
            if k:
                pairs.append((k, a, b))
        yield x, y, pairs


def check_prior(tags, limits, results):
    # First check every location. Eligibility is reconstructed without conditioning
    # on whether a repeat follows. Selection is then rerun on each universe.
    panels = defaultdict(list)
    cases = {}
    for clock in ("wait", "from_A", "extended"):
        h = 15 if clock == "extended" else 10
        for tag in PRIMARY:
            stream = tags[tag]
            start, end = limits[tag]
            wearer = [s for s in stream if s.id == "1"]
            visible = stream if clock == "wait" else [s for s in stream if s.id != "1"]
            times = Counter(s.start for s in visible)
            for s in visible:
                s.ok = s.full and times[s.start] == 1
            for a, b in pairwise(visible):
                if a.scene != b.scene or "1" in (a.id, b.id):
                    continue
                arm = pair(a, b)
                if arm in (None, "available"):
                    continue
                cutoff = max(a.end, b.end) + 1 if clock == "wait" else a.start
                if a.start < start + 30 or cutoff + h + 4 > end:
                    continue
                past = [s for s in wearer if s.start < a.start]
                if any(s.end >= a.start or (s.start >= a.start - 10 and not s.full) for s in past):
                    continue
                if clock == "wait" and any(a.start <= s.start <= cutoff for s in wearer):
                    continue
                panels[clock].append((tag, cutoff, a.start, a.line, arm, h))
                if len(past) < 2:
                    continue
                p, x = past[-2:]
                if (
                    x.scene != a.scene
                    or x.start < a.start - 10
                    or p.start < x.start - 20
                    or p.start < start
                    or p.end >= x.start
                    or any(v.scene != a.scene for v in stream if p.start <= v.start <= x.start)
                ):
                    continue
                if not all(
                    v.full
                    and v.type == "1+1+3"
                    and v.n == 5
                    and sum(s.start == v.start for s in stream) == 1
                    for v in [p, x]
                ):
                    continue
                lo = cutoff if clock == "wait" else a.start - D("1e-17")
                upcoming = [v for v in stream if lo < v.start <= cutoff + h]
                y = next((v for v in upcoming if v.id == "1"), None)
                if y and (
                    not y.full
                    or y.end > end
                    or any(v.scene != a.scene and v.start <= y.start for v in upcoming)
                    or sum(s.start == y.start for s in stream) > 1
                ):
                    y = None
                post = bool(y and y.start > b.start)
                repeat = post and y.n == 5 and y.type == "1+1+3"
                cases[clock, a.line] = [
                    b.line,
                    p.line,
                    x.line,
                    y.line if y else "NA",
                    post,
                    x.length < p.length,
                    repeat,
                    repeat and y.length > x.length,
                    repeat and y.length > D("1.05") * x.length,
                    repeat and y.head > x.head,
                ]
    seen = set()
    for r in read(results / "choice_index.tsv"):
        k = r["clock"], int(r["A"])
        fields = "B p x y post_B drop repeat longer over_5 opening_longer".split()
        v = [int(r[f]) if r[f] != "NA" else "NA" for f in fields]
        assert cases[k] == v, (k, cases[k], v)
        seen.add(k)
    assert seen == set(cases)
    checks = 0
    for r in read(results / "choice_history.tsv"):
        clock = r["clock"]
        subset = []
        blocked = {}
        for tag, cutoff, t, i, arm, h in sorted(panels[clock]):
            if arm not in ("near", r["control"]):
                continue
            item = cases.get((clock, i))
            eligible = item and (not int(r["require_drop"]) or item[5])
            if r["order"] != "unthinned":
                if r["order"] == "history" and not eligible:
                    continue
                if t <= blocked.get(tag, -1):
                    continue
                blocked[tag] = cutoff + h
            if r["subset"] == "other" and tag in ("061b", "085a", "090a", "091a"):
                continue
            if eligible and r["arm"] == arm:
                subset.append(item)
        assert len(subset) == int(r["n"])
        for j, key in enumerate(
            ["post_B", "prior_shorter", "repeats", "longer", "over_5", "opening_longer"], 4
        ):
            assert sum(item[j] for item in subset) == int(r[key]), (key, r)
        assert int(r["absent"]) == sum(item[3] == "NA" for item in subset)
        checks += 1
    print(f"Verified {len(seen)} history-eligible windows and {checks} arm summaries.")


def verify(data, results):
    clocks = HERE.parent / "behaviour-labels" / "deployments.csv"
    limits = {r["tag"][-4:]: (D(r["on_whale_s"]), D(r["off_whale_s"])) for r in read(clocks, WEAR)}
    tags = defaultdict(list)
    for i, row in enumerate(
        read(data / "S19A" / "dswp-2014-2016-retagged-maor-2025.csv", DIGEST), 2
    ):
        tags[row["Tag"][-4:]].append(Row(i, row))
    near = set()
    counts = Counter()
    triples = defaultdict(list)
    actual = []
    for tag in PRIMARY:
        old = {}
        for x, y, ps in scan(tags[tag], limits[tag]):
            typ = x.n == 5 and x.type == "1+1+3"
            role = "wearer" if x.id == "1" else "prior"
            classified = [q for q in ps if q[0] != "available"]
            direct = classified[0][0] if classified else None
            if direct:
                for subset in ["any", "113"] if typ else ["any"]:
                    k = role, subset, direct
                    counts[k] += 1
                    counts[k, "longer"] += int(y.length > x.length)
            t = next((q for q in ps if q[0] == "near"), None)
            if t:
                near.add((role, x.line, y.line, t[1].line, t[2].line, int(y.length > x.length)))
            if not (typ and role == "wearer"):
                continue
            if x.line in old:
                earlier = old[x.line]
                loc = earlier, x, y, ps
                triples[x.scene].append(loc)
                if direct == "near":
                    actual.append((*loc, classified[0][1]))
            old[y.line] = x
    observed = {
        (r["roster"], *(int(r[z]) for z in ("prev", "C", "A", "B", "longer")))
        for r in read(results / "stretch_near.tsv")
    }
    assert near == observed, near ^ observed
    for r in read(results / "stretch_rates.tsv"):
        k = r["roster"], r["form"], r["kind"]
        if (
            r["rule"] == "first"
            and r["selection"] == "all"
            and k[2] in ("near", "stagger", "offset")
        ):
            assert (int(r["n"]), int(r["longer"])) == (counts[k], counts[k, "longer"]), k
    spots = defaultdict(list)
    for p, x, y, pairs, a in actual:
        for i, j, h, ps in triples[x.scene]:
            shorter = i.length > j.length
            longer = h.length > j.length
            close = (
                shorter
                and D(".9") * x.length <= j.length <= D("1.1") * x.length
                and D(".5") <= (h.start - j.start) / (y.start - x.start) <= 2
            )
            fit = (
                i.length < x.start - p.start
                and j.length < a.start - x.start
                and h.length <= limits[x.tag][1] - y.start
            )
            flags = {
                "all": True,
                "previous": shorter,
                "room": ps,
                "room_previous": shorter and ps,
                "class": any(v != "available" for v, _, _ in ps),
                "overlap": any(v in {"near", "offset"} for v, _, _ in ps),
                "tight": close,
                "tight_room": close and ps,
                "slot": fit,
            }
            for k, ok in flags.items():
                if ok:
                    spots[x.line, k].append(
                        (
                            shorter,
                            longer,
                            shorter and longer,
                            h.head > j.head,
                            h.length / j.length >= y.length / x.length,
                        )
                    )
    metrics = ("previous_drop", "longer", "trough", "opening_longer", "as_large")
    seen = set()
    for r in read(results / "trough_positions.tsv"):
        key = int(r["x"]), r["filter"]
        sample = spots[key]
        assert len(sample) == int(r["n"])
        assert [int(r[m]) for m in metrics] == [sum(w) for w in zip(*sample)]
        seen.add(key)
    assert seen == set(spots)
    support = 0
    for r in read(results / "trough_products.tsv"):
        j = metrics.index(r["measure"])
        rows = [
            spots[x.line, r["filter"]]
            for _, x, *_ in actual
            if r["panel"] == "all" or x.tag != "061b"
        ]
        wins = total = 0
        for row in product(*rows):
            wins += int(all(v[j] for v in row))
            total += 1
        assert wins == int(r["favorable"]) and total == int(r["assignments"])
        support += 1
    print(
        f"Verified {len(near)} near repeats, {len(spots)} scene counts and {support} combination counts."
    )

    check_prior(tags, limits, results)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    verify(Path(sys.argv[1]), Path(sys.argv[2]) if len(sys.argv) > 2 else HERE / "results")
