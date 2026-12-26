"""Require no recorded earlier intruder and locate a difference in schedule shifts."""

import argparse
from bisect import bisect_left
from collections import defaultdict
import concurrent.futures as cf
from functools import partial
from pathlib import Path
from statistics import median
from fractions import Fraction

from archive import sheets, scene_set
from credit import earlier_version
from extension import collect, valid, effect, units
from extension_shifts import local
from flags import contact
from pending import (
    GROUP,
    MS,
    MAIN,
    MAIN_SHA,
    read,
    scenes,
    records,
    panel,
    summary,
    wear,
    write,
    difference,
)
from replay import move, shift_world
from spectra import linked, dbs
from tiny import alter, gaps


def hits(x, p, where, look, marks):
    a = x.start - look * MS
    end = x.marks[4] if where == "fifth" else x.marks[p.k - 1] + p.u
    tape = marks[x.tag]
    pos = bisect_left(tape, (a,))
    result = set()
    while pos < len(tape) and tape[pos][0] <= end:
        i = tape[pos][1]
        if i != x.line and not (p.c.line == x.line and i == p.b.line):
            result.add(i)
        pos += 1
    return result


def compare(cases, name, where, masks, marks, keys, near, data):
    for look in (0, 500):
        ready = []
        eligibility = 0
        total = gone = 0
        for p in cases:
            quiet = []
            reject = False
            for j, x in enumerate((p.c, *p.controls)):
                before = x.start - look * MS < masks[x.tag][0]
                blocked = hits(x, p, where, look, marks)
                if 1 <= j <= 5:
                    total += 1
                    gone += int(bool(blocked or before))
                if name == "S19A first" and p.c.line == 411:
                    data["411"].append(
                        dict(
                            at=where,
                            look_ms=look,
                            rank=j,
                            line=x.line,
                            before=int(before),
                            other=" ".join(map(str, sorted(blocked))),
                        )
                    )
                if j == 0:
                    reject = bool(before or blocked)
                elif not before and not blocked:
                    quiet.append(x)
            if reject:
                continue
            eligibility += 1
            if quiet:
                ready.append(p._replace(controls=tuple(quiet[:5])))
        for clean in (False, True):
            stamp = dict(
                data=name,
                at=where,
                look_ms=look,
                clean=int(clean),
                before=len(cases),
                eligible=eligibility,
                original=total,
                blocked=gone,
            )
            if where == "entry":
                retained = []
                for p in ready:
                    if clean and (
                        1 in near.get(p.b.line, ())
                        or any(
                            any(
                                x.marks[j - 1] <= x.marks[p.k - 1] + p.u + 400 * MS
                                for j in near.get(x.line, ())
                            )
                            for x in (p.c, *p.controls)
                        )
                    ):
                        continue
                    retained.append(p)
                by = defaultdict(list)
                for p in retained:
                    by[keys[p.c.tag]].append(difference(p))
                data["isolation"].append(
                    dict(**stamp, score="wait_ms", observed=None, control=None, **summary(by))
                )
            chosen = [p for p in ready if valid(p, masks, where, near if clean else None)]
            data["isolation"].append(dict(**stamp, score="six", **effect(chosen, where, keys)))
            if name == "S19A first" and not clean:
                for p in ready:
                    data["alone"].append(
                        dict(
                            look_ms=look,
                            at=where,
                            C=p.c.line,
                            B=p.b.line,
                            k=p.k,
                            controls=" ".join(str(x.line) for x in p.controls),
                            wait=difference(p) / (60 * MS) if where == "entry" else None,
                            sixth=int(valid(p, masks, where)),
                            contrast=(units(p, where)[0] - units(p, where)[1]) / 60
                            if valid(p, masks, where)
                            else None,
                        )
                    )


def recorded(name, by, masks, keys, data):
    calls = [x for seq in by.values() for x in seq]
    near = contact(calls, 10)[1]
    marks = defaultdict(list)
    for x in calls:
        marks[x.tag].extend((v, x.line) for v in x.marks)
    for tape in marks.values():
        tape.sort()
    for where, cases in zip(("entry", "fifth"), collect(by, masks, cap=None), strict=True):
        compare(cases, name, where, masks, marks, keys, near, data)


def diagnostics(by, masks, flags):
    rows = [p for p in panel(by, masks) if valid(p, masks, "entry")]
    contrasts = {p: units(p, "entry")[0] - units(p, "entry")[1] for p in rows}
    keys = set(GROUP.values())
    frame = {}

    def one(name, items):
        sums = defaultdict(list)
        for p in items:
            sums[GROUP[p.c.tag]].append(contrasts[p])
        if name == "pooled":
            sums = {0: list(contrasts.values())} if rows else {}
        v = sum(Fraction(sum(r), len(r) * 60) for r in sums.values()) / len(sums) if sums else None
        frame[name] = (len(items), v)

    one("all", rows)
    one("pooled", rows)
    for g in sorted(keys):
        one("minus" + g, [p for p in rows if GROUP[p.c.tag] != g])
    for name, bad in (("no pair", {2836, 2841}), ("no shared", flags)):
        one(name, [p for p in rows if not any(x.line in bad for x in (p.c, *p.controls))])
    selections = [
        (p.c.line, p.b.line, " ".join(str(x.line) for x in p.controls))
        for p in rows
        if any(x.line in (2836, 2841) for x in (p.c, *p.controls))
    ]
    return frame, selections


def check(i, by, masks, flags):
    return {
        name: diagnostics(method(by, i), masks, flags)[0]
        for name, method in [("local", local), ("scene", shift_world)]
    }


def inspect(root, original, merged, old, broken, data):
    meta = dict(enumerate(records(root / MAIN, MAIN_SHA), 2))
    link = linked(original, broken, meta, dbs(root))[2]
    peers = [x for x in merged if x.tag == "097a"]
    for i, other in ((2836, 2841), (2841, 2836)):
        c = merged[i - 2]
        prev = merged[other - 2]
        assert c.line == i and prev.line == other
        oldlinks = [
            x
            for x in old
            if x.tag == c.tag and x.role == c.role and abs(x.start - c.start) <= 5 * MS
        ]
        g = gaps(c)
        h = gaps(prev)
        oldg = gaps(oldlinks[0]) if len(oldlinks) == 1 else []
        ipis = [float(meta[i]["IPI" + str(j + 1)] or 0) for j in range(len(original[i - 2].marks))]
        indices = [original[i - 2].marks.index(v) for v in c.marks]
        for j, t in enumerate(c.marks):
            dt, k = min(
                ((u - t, x.line) for x in peers if x.line != i for u in x.marks),
                key=lambda a: (abs(a[0]), a[1]),
            )
            refs = [ipis[idx] for idx in indices[:5] if idx != indices[j] and ipis[idx] > 0]
            data["097"].append(
                dict(
                    line=i,
                    mark=j + 1,
                    gap_ms=g[j - 1] / MS if j else None,
                    other=k,
                    offset_ms=dt / MS,
                    other_gap_delta_ms=(g[j - 1] - h[j - 1]) / MS if 0 < j <= len(h) else None,
                    ipi_error_samples=120 * (ipis[indices[j]] - median(refs))
                    if ipis[indices[j]] and refs
                    else None,
                    S01=oldlinks[0].line if len(oldlinks) == 1 else None,
                    S01_marks=len(oldlinks[0].marks) if len(oldlinks) == 1 else None,
                    previous_delta_ms=(g[j - 1] - oldg[j - 1]) / MS if 0 < j <= len(oldg) else None,
                    spectra=link[i][0],
                )
            )


def replay(by, masks, data, worlds, workers):
    flags = set(contact([x for seq in by.values() for x in seq], 10)[1])
    actual = diagnostics(by, masks, flags)[0]
    for delta in range(-200, 201, 5):
        mod = {
            k: [x if x.focal is True else move(x, delta * MS) for x in seq] for k, seq in by.items()
        }
        frame, subset = diagnostics(mod, masks, flags)
        data["displacement"].append(
            dict(
                ms=delta,
                cases=frame["all"][0],
                mean=float(frame["all"][1]),
                pooled=float(frame["pooled"][1]),
                without_pair=float(frame["no pair"][1]),
                matches=" | ".join(f"{c}/{b} vs {z}" for c, b, z in subset),
            )
        )
    counts = defaultdict(list)
    with cf.ProcessPoolExecutor(max_workers=workers) as p:
        for index in p.map(
            partial(check, by=by, masks=masks, flags=flags), range(worlds), chunksize=12
        ):
            for mode, scores in index.items():
                for label, row in scores.items():
                    if row[1] is not None:
                        counts[mode, label].append(row)
    for (mode, label), items in counts.items():
        n, y = actual[label]
        vals = [z[1] for z in items]
        data["sensitivity"].append(
            dict(
                mode=mode,
                screen=label,
                n=n,
                observed=float(y),
                valid=len(vals),
                median_n=median(z[0] for z in items),
                center=float(median(vals)),
                lower=(1 + sum(x <= y for x in vals)) / (len(vals) + 1),
                upper=(1 + sum(x >= y for x in vals)) / (len(vals) + 1),
            )
        )


def run(root, out, worlds, workers):
    main, broken = read(root)
    old = list(earlier_version(root))
    masks = wear()
    data = defaultdict(list)
    merged = [alter(x, "first") for x in main]
    inspect(root, main, merged, old, broken, data)
    by = scenes(merged)
    for label, seq in (
        ("S19A first", by),
        ("S19A raw", scenes(main)),
        ("S01 first", scenes(alter(x, "first") for x in old)),
    ):
        recorded(label, seq, masks, GROUP, data)
    clips = {
        info["name"]: (seq, bounds)
        for info, seq, bounds in sheets(root, "S04")
        if info["panel"] == "core"
    }
    clips_by, limits = scene_set(clips, False)
    recorded("May", clips_by, limits, {name: "May" for name in limits}, data)
    for key, rows in data.items():
        write(out, "extension_" + key, rows)
    replay(by, masks, data, worlds, workers)
    for key in ("sensitivity", "displacement"):
        write(out, "extension_" + key, data[key])


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    cmd.add_argument("--worlds", type=int, default=999)
    cmd.add_argument("--workers", type=int, default=3)
    args = cmd.parse_args()
    run(args.data, args.out, args.worlds, args.workers)
