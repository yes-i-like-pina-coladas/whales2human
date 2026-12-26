"""Development-only feasibility. William A. Watkins Collection,
courtesy of the New Bedford Whaling Museum and WHOI.
"""

import csv
import gzip
from collections import Counter, defaultdict
from itertools import pairwise
from statistics import median

from records import HERE, MS, S, Train, rows, ticks, verify
from windows import ARMS, arm, copy_or_share


def check():
    allow = {"90018", "90019", "90021", "90036", "90040"}
    trust = HERE.parent / "watkins-masters/clicks.csv"
    paths = {}
    for v in rows(HERE / "references.tsv", "\t"):
        p = HERE.parent / v["path"]
        if p == trust:
            verify(trust, v["sha256"], v["bytes"])
            break
    else:
        raise ValueError("Missing trust list")
    for v in rows(trust):
        if v["table"][:5] in allow and v["trusted"] == "yes":
            paths[v["table"]] = None
    for v in rows(HERE / "references.tsv", "\t"):
        p = HERE.parent / v["path"]
        key = p.name.split(".")[0]
        if key in paths:
            paths[key] = verify(p, v["sha256"], v["bytes"])
    if len(paths) != 7 or None in paths.values():
        raise ValueError("Trusted tables changed")
    return paths


def stretches(path):
    stream = defaultdict(list)
    with gzip.open(path, "rt", newline="") as f:
        for i, r in enumerate(csv.DictReader(f), 2):
            stream[int(r["source"])].append((ticks(r["t_s"]), i, ticks(r["delay_ms"])))
    spans = {}
    for who, seq in stream.items():
        groups = []
        for t, i, d in sorted(seq):
            if not groups or t - groups[-1][-1][0] >= 600 * MS:
                groups.append([])
            groups[-1].append((t, i, d))
        for g in groups:
            clicks, lines, lag = zip(*g)
            a = Train(
                path.name,
                lines[0],
                (path.name,),
                who,
                None,
                len(clicks),
                clicks,
                tuple(b - a for a, b in pairwise(clicks)),
            )
            # The input unit here is ms. Scale integers by S per millisecond.
            spans[a] = (min(lag), median(lag), max(lag))
    return sorted(spans, key=lambda x: (x.t, x.who)), spans


def analyze(out):
    panels = {}
    for key, path in sorted(check().items()):
        all_rows, delays = stretches(path)
        eligible = [
            x
            for x in all_rows
            if 5 <= x.n <= 12
            and x.duration <= 2500 * MS
            and min(x.gaps) >= 20 * MS
            and max(x.gaps) <= 500 * MS
        ]
        ties = Counter(x.t for x in eligible)
        start = all_rows[0].t
        stop = max(x.end for x in all_rows)

        def separated(x, y, threshold):
            a, b, c = delays[x]
            d, e, f = delays[y]
            return x.who != y.who and (a > f or d > c) and abs(b - e) > threshold

        n = Counter()
        triples = []
        for x, y in pairwise(eligible):
            k = arm(x, y)
            if not k or x.who == y.who or ties[x.t] > 1 or ties[y.t] > 1:
                continue
            n[k, "possible"] += 1
            if copy_or_share(x, y) or x.t - start < 30 * S or stop - max(x.end, y.end) < 15 * S:
                continue
            n[k, "clean"] += 1
            for broad in (False, True):
                limit = 3 * S // 10 if broad else S
                if not separated(x, y, limit):
                    continue
                n[k, "separate_loose" if broad else "separate"] += 1
                before = [
                    z
                    for z in (all_rows if broad else eligible)
                    if x.t - 30 * S <= z.t < x.t and z.who not in (x.who, y.who)
                ]

                def third(z):
                    return separated(x, z, limit) and separated(y, z, limit)

                if any(third(z) for z in before):
                    n[k, "any_loose" if broad else "any"] += 1
                if not broad and before and (len(before) == 1 or before[-1].t != before[-2].t):
                    n[k, "last"] += third(before[-1])
                    if k == "near" and third(before[-1]):
                        triples.append((x, y, before[-1]))
        panels[key] = (eligible, triples, all_rows)
        for k in ARMS:
            cols = "possible clean separate last any separate_loose any_loose"
            out.put(
                "watkins",
                "tape_pair kind stretches short " + cols,
                key,
                k,
                len(all_rows),
                len(eligible),
                *(n[k, c] for c in cols.split()),
            )
    return panels
