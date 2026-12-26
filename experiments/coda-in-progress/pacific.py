"""Upper bounds on time to react to a mark during an apparent Pacific overlap."""

from bisect import bisect_right
from collections import defaultdict, Counter
import csv
from datetime import datetime
from decimal import Decimal
from functools import lru_cache
import hashlib
from itertools import product
from math import acos, cos, radians
from pathlib import Path
import sys
from typing import NamedTuple
from pending import ROOT, MS, S, records, ticks, write

SPEEDS = (1450, 1560)
RANGES = (100, 250, 500, 1000, 2000, 5000, 10000)
BUDGETS = {"standard": (0.25, 1, 5), "wide": (1.0, 2, 15)}


class Run(NamedTuple):
    line: int
    name: str
    field: str
    precise: bool
    length: float
    delay: float
    db: float
    flags: str
    marks: tuple

    @property
    def start(self):
        return self.marks[0]


class Overlap(NamedTuple):
    c: Run
    b: Run
    k: int
    u: int
    third: tuple

    @property
    def main(self):
        return self.k in (2, 3, 4) and 35 * MS <= self.u <= 350 * MS

    @property
    def loud(self):
        return min(self.c.db, self.b.db) >= 12


@lru_cache(maxsize=1)
def refs():
    with (ROOT / "references.tsv").open() as f:
        return {r["path"]: r["sha256"] for r in csv.DictReader(f, delimiter="\t")}


def table(name):
    return records(ROOT.parent / name, refs()["experiments/" + name])


def hashes():
    seen = {}
    for name in ("far-groups.sha256", "beat-clicks.md5", "hawaii-codas.md5"):
        file = ROOT.parent / name
        if hashlib.sha256(file.read_bytes()).hexdigest() != refs()["experiments/" + name]:
            raise ValueError(name)
        for row in file.read_text().splitlines():
            if not row:
                continue
            digest, url, key = row.split(maxsplit=2)
            stem = Path(url).stem
            if stem not in seen or len(digest) > len(seen[stem][1]):
                seen[stem] = (url, digest)
    return seen


def annotate():
    equipment = {r["encounter"]: r for r in table("hawaii-codas-encounters.csv")}
    spans = defaultdict(list)
    for name in ("hawaii-codas-noaa-times.csv", "hawaii-coda-effect-detections.csv"):
        for r in table(name):
            precise = "species" in r
            if precise:
                if r["species"] != "Sperm whale":
                    continue
                label = r["encounter"]
            else:
                ids = [
                    e
                    for e, w in equipment.items()
                    if len(e) > 10
                    and w["cruise"] == r["cruise"]
                    and w["detections"] == r["detection"]
                ]
                if not ids:
                    continue
                (label,) = ids
            midnight = datetime.fromisoformat(label[:10])
            start, end = [
                int((datetime.fromisoformat(r[k + "_utc"]) - midnight).total_seconds()) * S
                for k in ("start", "end")
            ]
            spans[label].append((start, end if precise else end + 60 * S - 1))
    by = defaultdict(list)
    exclusions = Counter()
    for i, r in enumerate(table("hawaii-codas.csv"), 2):
        label = r["encounter"]
        d = equipment[label]
        f = r["flags"].split()
        a, z = ticks(r["start"]), ticks(r["end"])
        if Decimal(r["likely"]) < Decimal(".5") or "endfire" in f:
            reason = "quality"
        elif not any(u <= a <= z <= v for u, v in spans[label]):
            reason = "outside"
        elif "double" in f:
            reason = "double"
        elif not (d["cable_front_m"] and d["cable_rear_m"]):
            reason = "length"
        else:
            reason = "keep"
            t = [a]
            for w in r["gaps_ms"].split():
                g = Decimal(w) * MS
                assert int(g) == g and g > 0
                t.append(t[-1] + int(g))
            assert len(t) == int(r["clicks"])
            by[label].append(
                Run(
                    i,
                    label,
                    d["field_encounter"],
                    len(label) == 10,
                    float(d["cable_rear_m"]) - float(d["cable_front_m"]),
                    float(r["delay_ms"]),
                    float(r["level_db"]),
                    r["flags"],
                    tuple(t),
                )
            )
        exclusions[reason] += 1
    return by, exclusions


def apart(a, b):
    return abs(round(a.delay * 1000) - round(b.delay * 1000)) >= 1000


def pairs(by):
    for seq in by.values():
        v = sorted(seq, key=lambda x: (x.start, x.line))
        counts = Counter(x.start for x in v)
        for i, (c, b) in enumerate(zip(v, v[1:])):
            if any(counts[x.start] > 1 for x in (c, b)):
                continue
            if b.start - c.start > 2 * S or not apart(c, b) or b.start >= c.marks[-1]:
                continue
            k = bisect_right(c.marks, b.start)
            third = tuple(
                x.line
                for x in v[i + 2 :]
                if x.start <= b.start + 150 * MS
                and x.start < c.marks[-1]
                and apart(c, x)
                and apart(b, x)
            )
            yield Overlap(c, b, k, b.start - c.marks[k - 1], third)


def bridges(p):
    for recipient, cue in [(p.c, p.b), (p.b, p.c)]:
        for j, t in enumerate(cue.marks, 1):
            if recipient.start <= t < recipient.marks[-1]:
                k = bisect_right(recipient.marks, t)
                yield recipient, cue, k, j, t - recipient.marks[k - 1], recipient.marks[k] - t


def cap(g, excess=0):
    """Signed received time difference in ms, length in m, maximum w in ms."""
    return max((c * g + 12 * abs(g) + (20 - excess) * 1000) / (c - 15) for c in SPEEDS)


def inflate(g, extra=0):
    return max(g / 1.0001, g / 0.9999) + 10 + extra


def cone(delay, length, distance, err):
    """Conservative interval in radians to a nuisance, possibly moving, baseline."""
    dt, dl, _ = err
    front, back = length - dl, length + dl
    xs = [
        -c * (delay + d) / (1000 * length_i)
        for c, d, length_i in product(SPEEDS, (-dt, dt), (front, back))
    ]
    low, high = max(-1, min(xs)), min(1, max(xs) + back / (2 * distance))
    if max(xs) < -1 or min(xs) > 1 or low > high:
        return None
    return acos(high), acos(low)


def separation(rdelay, bdelay, length, h, err):
    a = cone(rdelay, length, h, err)
    b = cone(bdelay, length, h / 2, err)
    if a is None or b is None:
        return None
    theta = max(0, max(a[0] - b[1], b[0] - a[1]) - radians(err[2]))
    return h * min(1, 1 - cos(theta))


def limits(response, cue, length, time, budget):
    far = cap(inflate(time + response - cue, 2 * budget[0]))
    ceiling = min(cap(inflate(time)), far)
    values = []
    for h in RANGES:
        gap = separation(response, cue, length, h, budget)
        if gap is None:
            return dict(
                far=far, anywhere=ceiling, consistent=0, **{f"at_{x}": None for x in (0, 50, 100)}
            )
        values.append(min(ceiling, cap(inflate(time), gap)))
    assert all(v >= w - 1e-8 for v, w in zip(values, values[1:]))
    row = dict(far=far, anywhere=ceiling, consistent=1)
    for x in (0, 50, 100):
        row[f"at_{x}"] = (
            0 if ceiling < x else next((d for d, v in zip(RANGES, values) if v < x), None)
        )
    return row


class Files:
    def __init__(self):
        self.by = defaultdict(list)
        for r in table("hawaii-codas-minutes.csv"):
            self.by[r["encounter"]].append((ticks(r["start"]), ticks(r["seconds"]), r["file"]))

    def lookup(self, name, t):
        which = [f for a, n, f in self.by[name] if a <= t < a + n]
        return which[0] if len(which) == 1 else ""


def inventory(ps, files):
    needed = defaultdict(list)
    manifest = hashes()
    for p in ps:
        if not (p.main or p.loud):
            continue
        for line in (p.c, p.b):
            for t in line.marks:
                name = files.lookup(line.name, t)
                if name:
                    needed[name].append((int(not p.main), p.c.line, p.b.line))
    order = sorted(needed, key=lambda name: (min(t[0] for t in needed[name]), name[5:20], name))
    for j, key in enumerate(order, 1):
        path, digest = manifest[key]
        yield dict(
            rank=j,
            selected=int(j <= 24),
            file=key,
            priority=min(t[0] for t in needed[key]),
            pairs=" ".join(f"{c}/{b}" for _, c, b in sorted(set(needed[key]))),
            reference=digest,
            url="https://storage.googleapis.com/noaa-pifsc-bioacoustic/" + path,
        )


def run(out):
    by, exclude = annotate()
    files = Files()
    ps = list(pairs(by))
    needed = list(inventory(ps, files))
    data = defaultdict(list)
    data["files"] = needed
    data["funnel"] = [dict(reason=k, rows=n) for k, n in exclude.items()]
    for p in ps:
        base = dict(
            name=p.c.name,
            field=p.c.field,
            precise=int(p.c.precise),
            C=p.c.line,
            B=p.b.line,
            main=int(p.main),
            loud=int(p.loud),
        )
        table_entry = dict(
            **base,
            k=p.k,
            u_ms=p.u / MS,
            wait_ms=(p.c.marks[p.k] - p.b.start) / MS,
            delay_difference=p.b.delay - p.c.delay,
            third=" ".join(map(str, p.third)),
            C_flags=p.c.flags,
            B_flags=p.b.flags,
        )
        data["pairs"].append(table_entry)
        for r, q, k, j, u, g in bridges(p):
            first = int(q == p.b and j == 1)
            for name, budget in BUDGETS.items():
                values = limits(r.delay, q.delay, r.length, g / MS, budget)
                data["bridges"].append(
                    dict(
                        **base,
                        opening=first,
                        recipient=r.line,
                        cue=q.line,
                        k=k,
                        j=j,
                        elapsed_ms=u / MS,
                        wait_ms=g / MS,
                        near=cap(inflate(g / MS)),
                        model=name,
                        **values,
                        cue_file=files.lookup(q.name, q.marks[j - 1]),
                        next_file=files.lookup(r.name, r.marks[k]),
                    )
                )
    for model in BUDGETS:
        all_rows = [r for r in data["bridges"] if r["model"] == model]
        for panel, which in [
            ("all", all_rows),
            ("loud", [r for r in all_rows if r["loud"]]),
            ("precise", [r for r in all_rows if r["precise"]]),
            ("main", [r for r in all_rows if r["main"]]),
        ]:
            for at in ("opening", "inside", "both"):
                sel = [r for r in which if at == "both" or r["opening"] == int(at == "opening")]
                valid = [r for r in sel if r["consistent"]]
                for delay in (0, 50, 100):
                    data["count"].append(
                        dict(
                            model=model,
                            panel=panel,
                            at=at,
                            processing=delay,
                            decisions=len(sel),
                            pairs=len({(r["C"], r["B"]) for r in sel}),
                            fields=len({r["field"] for r in sel}),
                            files=len({r["cue_file"] for r in sel if r["cue_file"]}),
                            no_file=sum(not r["cue_file"] or not r["next_file"] for r in sel),
                            feasible_geometry=len(valid),
                            first=sum(r["near"] < delay for r in sel),
                            **{
                                f"over_{d}": sum(
                                    r[f"at_{delay}"] is not None and r[f"at_{delay}"] <= d
                                    for r in valid
                                )
                                for d in (0, *RANGES)
                            },
                        )
                    )
    print(
        exclude,
        len(ps),
        "apparent overlaps,",
        sum(p.main for p in ps),
        "main,",
        len(needed),
        "files",
    )
    for key, rows in data.items():
        write(out, "pacific_" + key, rows)


if __name__ == "__main__":
    run(Path(sys.argv[-1]))
