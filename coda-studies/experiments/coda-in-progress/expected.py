"""Compare projected coincidences without requiring a subsequent click."""

import argparse
from bisect import bisect_right
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
from typing import NamedTuple

from pending import Call, GROUP, MS, S, read, scenes, summary, wear, write
from tiny import alter


class Decision(NamedTuple):
    c: Call
    b: Call
    k: int
    j: int
    t: int
    p: int
    q: int

    @property
    def spread(self):
        return abs(self.p - self.q)

    @property
    def joint(self):
        return (self.c.line, self.b.line, self.k, self.j) == (23, 22, 5, 4)

    @property
    def clear(self):
        return all(
            abs(t - u) > 10 * MS for t in self.c.marks[: self.k] for u in self.b.marks[: self.j]
        )

    def label(self):
        return f"{self.c.line}.{self.k}/{self.b.line}.{self.j}"


def project(row, k):
    return 2 * row.marks[k - 1] - row.marks[k - 2]


def ratio(a, b, k, last=False):
    return max(
        Fraction(max(x, y), min(x, y))
        for i in range(k - 1 if last else 1, k)
        for x, y in [(a.marks[i] - a.marks[i - 1], b.marks[i] - b.marks[i - 1])]
    )


def opening(history, example, wearing):
    candidates = [x for x in history if x.line not in (22, 23)]
    early = min(example.c.start, example.b.start)
    opposite = defaultdict(list)
    for x in history:
        opposite[x.tag].extend((v, x.role) for v in x.marks)
    for x, k in ((example.c, 5), (example.b, 4)):
        for pct in (20, 10):
            for clock in ("joint", "own"):
                elapsed = example.t - x.marks[k - 1] if clock == "joint" else 0
                rows = defaultdict(list)
                for other in candidates:
                    if other.focal != x.focal or len(other.marks) < k:
                        continue
                    a, z = wearing[other.tag]
                    at = other.marks[k - 1]
                    if other.start < a or at + 550 * MS > z:
                        continue
                    if k < len(other.marks) and other.marks[k] <= at + elapsed:
                        continue
                    if 100 * ratio(x, other, k) > 100 + pct:
                        continue
                    d = at - other.marks[k - 2]
                    gap = other.marks[k] - at if len(other.marks) > k else 100 * S
                    result = (gap <= 550 * MS, abs(gap - d) <= 25 * MS, abs(gap - 2 * d) <= 25 * MS)
                    if GROUP[x.tag] != GROUP[other.tag]:
                        rows["other groups"].append(result)
                    if x.tag != other.tag:
                        continue
                    rows["tag"].append(result)
                    if x.role != other.role:
                        continue
                    rows["role"].append(result)
                    period = "earlier" if at + 550 * MS < early else "elsewhere"
                    rows[period].append(result)
                    if not any(
                        other.start <= v <= at + elapsed and r != x.role
                        for v, r in opposite[other.tag]
                    ):
                        rows["no rival"].append(result)
                        rows[period + " alone"].append(result)
                for location in (
                    "earlier",
                    "elsewhere",
                    "role",
                    "no rival",
                    "earlier alone",
                    "elsewhere alone",
                    "tag",
                    "other groups",
                ):
                    seen = rows[location]
                    yield dict(
                        example=x.line,
                        tolerance=pct,
                        clock=clock,
                        where=location,
                        total=len(seen),
                        next_550=sum(y[0] for y in seen),
                        one=sum(y[1] for y in seen),
                        two=sum(y[2] for y in seen),
                    )


def choices(rows, masks):
    for seq in scenes(rows).values():
        for c in seq:
            if c.focal is not True:
                continue
            for b in seq:
                if b.focal is not False or abs(c.start - b.start) > 2 * S:
                    continue
                a, z = masks[c.tag]
                if min(c.start, b.start) < a:
                    continue
                for t in sorted(set(c.marks[2:8] + b.marks[2:8])):
                    if t + 850 * MS > z:
                        continue
                    k, j = bisect_right(c.marks, t), bisect_right(b.marks, t)
                    if not (3 <= k <= 8 and 3 <= j <= 8):
                        continue
                    p, q = project(c, k), project(b, j)
                    if not all(
                        50 * MS <= x - y <= 400 * MS and 35 * MS <= x - t <= 400 * MS
                        for x, y in [(p, c.marks[k - 1]), (q, b.marks[j - 1])]
                    ):
                        continue
                    yield Decision(c, b, k, j, t, p, q)


def output(d):
    c, b, k, j, t, p, q = d
    # Professed returns must be on one of the two assigned rows.
    missing = t + 100 * S
    x = c.marks[k] if k < len(c.marks) else missing
    y = b.marks[j] if j < len(b.marks) else missing
    short = t + 550 * MS
    end = t + 850 * MS
    nearest = min(x, y)
    quiet = nearest > max(p, q) + 25 * MS
    src = "none" if nearest > end else "tie" if x == y else "B" if x > y else "C"
    metrics = dict(
        C_next=int(x <= short),
        B_next=int(y <= short),
        both=int(max(x, y) <= short),
        neither=int(nearest > short),
        hit=int(min(abs(x - p), abs(y - q)) <= 25 * MS),
        quiet=int(quiet),
    )
    devs = {}
    for title, g, rival in (("C", 2 * p - c.marks[k - 1], "B"), ("B", 2 * q - b.marks[j - 1], "C")):
        devs[title + "_offset_ms"] = (nearest - g) / MS if nearest <= end else None
        for w in (1, 5, 10, 25):
            ok = quiet and nearest <= end and abs(nearest - g) <= w * MS
            metrics[f"{title}_{w}"] = int(ok)
            metrics[f"{title}_{w}_other"] = int(ok and src == rival)
            if title == "C":
                metrics["late_B_" + str(w)] = int(
                    ok and x > short and src == "B" and bisect_right(b.marks, end) == j + 1
                )
    return dict(
        p_ms=(p - t) / MS, q_ms=(q - t) / MS, spread_ms=d.spread / MS, first=src, **devs
    ), metrics


def count(windows, table):
    samples = [table[d][1] for d in windows]
    measures = next(iter(table.values()))[1]
    return dict(
        choices=len(samples),
        pairs=len({(d.c, d.b) for d in windows}),
        callers=len({d.c for d in windows}),
        groups=len({GROUP[d.c.tag] for d in windows}),
        **{k: sum(r[k] for r in samples) for k in measures},
    )


def aggregate(windows, table):
    for panel, subset in [
        ("all", windows),
        ("except example", [d for d in windows if not d.joint]),
        ("061b", [d for d in windows if d.c.tag == "061b"]),
        ("other dates", [d for d in windows if d.c.tag != "061b"]),
        ("stereo", [d for d in windows if max(d.b.line, d.c.line) <= 219]),
        ("5 and 4", [d for d in windows if (d.k, d.j) == (5, 4)]),
    ]:
        for veto in [False, True]:
            usable = [d for d in subset if not veto or d.clear]
            for label, lo, hi in [
                ("0-5", -1, 5),
                ("5-25", 5, 25),
                ("0-25", -1, 25),
                ("25-100", 25, 100),
                ("over 100", 100, 500),
            ]:
                keep = [d for d in usable if lo * MS < d.spread <= hi * MS]
                yield dict(panel=panel, clear_only=int(veto), band=label, **count(keep, table))


def ranked(d, wider, last):
    for x in wider:
        if x.c.tag != d.c.tag or (x.k, x.j) != (d.k, d.j):
            continue
        if x.c == d.c or x.b == d.b:
            continue
        a = abs(x.p - x.t - d.p + d.t)
        b = abs(x.q - x.t - d.q + d.t)
        if max(a, b) > 100 * MS:
            continue
        r = max(ratio(x.c, d.c, d.k, last), ratio(x.b, d.b, d.j, last))
        if 5 * r > 6:
            continue
        yield (r, a + b, abs(x.t - d.t), x.c.line, x.b.line), x


def compare(windows, table, links):
    close = [d for d in windows if d.spread <= 25 * MS]
    wider = [d for d in windows if 25 * MS < d.spread <= 100 * MS]
    for last in [False, True]:
        by = defaultdict(lambda: defaultdict(list))
        for d in close:
            others = [x for _, x in sorted(ranked(d, wider, last))[:5]]
            links[d]["last" if last else "full"] = " ".join(x.label() for x in others)
            if not others:
                continue
            for key in ["C_next", "neither", "quiet", "C_25"]:
                dy = table[d][1][key] * 60 - (60 // len(others)) * sum(
                    table[x][1][key] for x in others
                )
                by[key][GROUP[d.c.tag]].append(dy)
        for key in ["C_next", "neither", "quiet", "C_25"]:
            row = summary(by[key], unit=1, threshold=0.1)
            row.pop("verdict")
            lead = (
                key == "neither"
                and row["groups"] >= 6
                and row["mean"] >= 0.1
                and row["tail"] <= 0.05
                and row["omit_min"] > 0
            )
            yield dict(
                last_only=int(last), metric=key, eligible=len(close), passes=int(lead), **row
            )


def run(root, out):
    source = read(root)[0]
    masks = wear()
    data = defaultdict(list)
    for name in ("first", "raw"):
        history = [alter(c, name) for seq in scenes(source).values() for c in seq]
        windows = list(choices(history, masks))
        (ex,) = [d for d in windows if d.joint]
        table = {d: output(d) for d in windows}
        links = {d: dict(full="", last="") for d in windows}
        for key, stream in [
            ("prior", opening(history, ex, masks)),
            ("rates", aggregate(windows, table)),
            ("contrast", compare(windows, table, links)),
        ]:
            data[key].extend(dict(rule=name, **r) for r in stream)
        for d in windows:
            data["choices"].append(
                dict(
                    rule=name,
                    group=GROUP[d.c.tag],
                    tag=d.c.tag,
                    C=d.c.line,
                    B=d.b.line,
                    k=d.k,
                    j=d.j,
                    clear=int(d.clear),
                    **table[d][0],
                    **table[d][1],
                    **links[d],
                )
            )
    for key, items in data.items():
        write(out, "expected_" + key, items)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
