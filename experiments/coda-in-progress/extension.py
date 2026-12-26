"""Does entry accompany extension to a sixth same-row mark?"""

import argparse
from bisect import bisect_right
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from statistics import median, mean

from archive import sheets, scene_set
from clock import lead
from credit import earlier_version
from flags import contact
from pending import (
    GROUP,
    S,
    MS,
    MAIN,
    MAIN_SHA,
    Pair,
    read,
    scenes,
    records,
    match_key,
    controls,
    find_entry,
    summary,
    wear,
    write,
)
from spectra import linked, dbs, rms
from tiny import alter, gaps


def within(c, limits):
    return (
        len(c.marks) >= 5
        and c.start >= limits[0]
        and c.marks[4] <= min(c.start + 2 * S, limits[1] - 550 * MS)
    )


@lru_cache(maxsize=200000)
def compare(c, x):
    return match_key(c, x, 5)


def groups(rows, limits, earlier=False, only=False, cap=5):
    """Eligible entry comparisons and surviving C5 comparisons for one scene."""
    waiting = []
    exposed = []
    solo = []
    for i, c in enumerate(rows):
        if c.focal is not True:
            continue
        p = find_entry(rows, i, limits, (2, 3, 4), False)
        if not isinstance(p, str):
            xs = controls(p, rows, limits)
            if earlier:
                xs = tuple(x for x in xs if x.start < c.start)
            waiting.append(p._replace(controls=xs[:cap]))
        if not within(c, limits):
            continue
        if i and rows[i - 1].start == c.start:
            continue
        if i + 1 == len(rows) or rows[i + 1].start > c.marks[4]:
            solo.append(c)
            continue
        b = rows[i + 1]
        if b.focal is not False or b.role == c.role or b.start == c.start:
            continue
        if i + 2 < len(rows) and rows[i + 2].start == b.start:
            continue
        if b.start > c.marks[4] - 136 * MS:
            continue
        if only and isinstance(p, str):
            continue
        k = bisect_right(c.marks, b.start)
        exposed.append(Pair(c, b, k, b.start - c.marks[k - 1], ()))
    fifth = []
    for p in exposed:
        ranked = []
        for x in solo:
            if x.role != p.c.role or (earlier and x.start >= p.c.start):
                continue
            key = compare(p.c, x)
            if key is not None:
                ranked.append((key, x))
        fifth.append(p._replace(controls=tuple(x for _, x in sorted(ranked)[:cap])))
    return waiting, fifth


def collect(by, masks, earlier=False, only=False, cap=5):
    entry, fifth = [], []
    for key, seq in by.items():
        rows = sorted(seq, key=lambda x: (x.start, x.line))
        a, b = groups(rows, masks[key[0]], earlier, only, cap)
        entry.extend(a)
        fifth.extend(b)
    return entry, fifth


def end(x, which):
    return x.start + 3 * S if which == "entry" else x.marks[4] + 550 * MS


def valid(p, masks, which, near=None):
    if not p.controls:
        return False
    if near is not None and 1 in near.get(p.b.line, ()):
        return False
    for x in (p.c, *p.controls):
        at = end(x, which)
        if at > masks[x.tag][1]:
            return False
        if near is not None and any(x.marks[j - 1] <= at for j in near.get(x.line, ())):
            return False
    return True


def value(x, n, which, insert=()):
    if n == 6 and x.line in insert:
        return int(x.marks[4] + 150 * MS <= end(x, which))
    return int(len(x.marks) >= n and x.marks[n - 1] <= end(x, which))


def units(p, which, n=6, insert=()):
    a = value(p.c, n, which, insert)
    b = sum(value(x, n, which, insert) for x in p.controls)
    return a * 60, b * (60 // len(p.controls))


def eligible(stat):
    return (
        stat["groups"] >= 6
        and stat["cases"] >= 30
        and stat["mean"] >= 0.05
        and stat["lower"] > 0
        and stat["omit_min"] > 0
        and stat["tail"] <= 0.05
    )


def effect(pairs, which, keys=GROUP, n=6, insert=()):
    by = defaultdict(list)
    case = defaultdict(list)
    control = defaultdict(list)
    for p in pairs:
        g = keys[p.c.tag]
        a, b = units(p, which, n, insert)
        case[g].append(a)
        control[g].append(b)
        by[g].append(a - b)
    stat = summary(by, unit=1, threshold=0.05)
    stat["verdict"] = "passes" if eligible(stat) else "no"

    def arm(d):
        return mean(mean(v) for v in d.values()) / 60 if d else None

    return dict(observed=arm(case), control=arm(control), **stat)


def report(name, by, masks, keys, data):
    near = contact([x for seq in by.values() for x in seq], 10)[1]
    for earlier in (False, True):
        a, b = collect(by, masks, earlier)
        _, narrow = collect(by, masks, earlier, True)
        for setting, cases in [("entry", a), ("fifth", b), ("restricted", narrow)]:
            for check in ["earlier"] if earlier else ["all", "no shared", "no 061b"]:
                if name == "May" and check == "no 061b":
                    continue
                pool = [p for p in cases if p.c.tag != "061b" or check != "no 061b"]
                used = [
                    p
                    for p in pool
                    if valid(p, masks, setting, near if check == "no shared" else None)
                ]
                base = dict(data=name, at=setting, screen=check, eligible=len(pool))
                for n in [5, 6] if setting == "entry" else [6]:
                    data["rates"].append(dict(**base, n=n, **effect(used, setting, keys, n)))
                if check == "all":
                    for k in range(1, 5):
                        data["ordinal"].append(
                            dict(
                                **base, k=k, **effect([p for p in used if p.k == k], setting, keys)
                            )
                        )
                if check in ("all", "earlier"):
                    for p in used:
                        a6, b6 = units(p, setting)
                        data["cases"].append(
                            dict(
                                **base,
                                tag=p.c.tag,
                                C=p.c.line,
                                B=p.b.line,
                                k=p.k,
                                controls=" ".join(str(x.line) for x in p.controls),
                                reached=a6 // 60,
                                control=b6 / 60,
                                clean=int(valid(p, masks, setting, near)),
                            )
                        )


def trace(root, calls, raw, broken, mask, data):
    meta = dict(enumerate(records(root / MAIN, MAIN_SHA), 2))
    spectra = linked(raw, broken, meta, dbs(root))[0]
    c, b = calls[409], calls[410]
    assert (c.line, b.line) == (411, 412)
    tag = [x for x in calls if x.tag == c.tag]
    for x, count in ((c, 5), (b, 3)):
        foreign = [t for y in tag if y.line != x.line for t in y.marks]
        ipi = [float(meta[x.line]["IPI" + str(j + 1)] or 0) for j in range(len(x.marks))]
        for j, t in enumerate(x.marks):
            g = (t - x.marks[j - 1]) / MS if j else None
            delta = min(foreign, key=lambda u: abs(u - t)) - t
            refs = [v for i, v in enumerate(ipi[:count]) if i != j and v > 0]
            lo, hi = lead(t, c.marks[5])
            db = None
            if j and x.line in spectra:
                db = rms(spectra[x.line][j], spectra[x.line][j + 1]) / 1e6
            data["marks"].append(
                dict(
                    line=x.line,
                    j=j + 1,
                    gap_ms=g,
                    nearest_ms=delta / MS,
                    ipi_error_samples=120 * (ipi[j] - median(refs))
                    if ipi[j] > 0 and refs
                    else None,
                    step_db=db,
                    to_six_ms=(c.marks[5] - t) / MS,
                    lower=lo if x == b else None,
                    upper=hi if x == b else None,
                )
            )
    v = spectra[c.line]
    target = rms(v[5], v[6])
    for key in ("inside", "tag", "other"):
        if key == "inside":
            changes = [rms(v[i], v[i + 1]) for i in range(1, 5)]
        else:
            changes = [
                rms(spectra[x.line][5], spectra[x.line][6])
                for x in raw
                if x.line != c.line
                and x.tag in GROUP
                and ((x.tag == c.tag) == (key == "tag"))
                and 6 in spectra.get(x.line, {})
            ]
        data["steps"].append(
            dict(
                reference=key,
                target_db=target / 1e6,
                total=len(changes),
                smaller=sum(z < target for z in changes),
                equal=changes.count(target),
                median_db=median(changes) / 1e6 if changes else None,
            )
        )
    foreign = [t for x in tag if x.role != c.role for t in x.marks]
    for key in ("tag", "scene", "alone"):
        choices = []
        for y in tag:
            if (
                y.role != c.role
                or len(y.marks) < 5
                or y.start < mask[c.tag][0]
                or y.marks[4] + 550 * MS >= c.start
            ):
                continue
            if key == "scene" and c.scene != y.scene:
                continue
            if key == "alone" and any(y.start <= z <= y.marks[4] for z in foreign):
                continue
            distance = max(abs(t - u) for t, u in zip(gaps(c)[:4], gaps(y)[:4]))
            choices.append((distance, -y.start, y.line, y))
        for d, _, _, y in sorted(choices)[:5]:
            data["neighbors"].append(
                dict(
                    reference=key,
                    line=y.line,
                    choices=len(choices),
                    worst_ms=d / MS,
                    six=value(y, 6, "fifth"),
                    sixth_error_ms=(gaps(y)[4] - gaps(c)[4]) / MS if len(y.marks) > 5 else None,
                )
            )


def run(root, out):
    main, broken = read(root)
    old = list(earlier_version(root))
    masks = wear()
    data = defaultdict(list)
    for name, calls in (("S19A", main), ("S01", old)):
        for version in ("first", "raw"):
            seq = [alter(c, version) for c in calls]
            report(name + " " + version, scenes(seq), masks, GROUP, data)
            if name == "S19A" and version == "first":
                trace(root, seq, main, broken, masks, data)
    clips = {
        info["name"]: (seq, bounds)
        for info, seq, bounds in sheets(root, "S04")
        if info["panel"] == "core"
    }
    by, limits = scene_set(clips, False)
    report("May", by, limits, {name: "May" for name in limits}, data)
    for key, rows in data.items():
        write(out, "extension_" + key, rows)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
