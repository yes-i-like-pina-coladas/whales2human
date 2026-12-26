"""Does the next measured click sound different? See spectra-plan.md."""

import argparse
from collections import Counter, defaultdict
import csv
from decimal import Decimal
from math import fsum, isfinite, log10, sqrt
from pathlib import Path
from statistics import mean

from archive import files
from context import context, flag_table, pressure, similar_gaps
from flags import contact
from pending import GROUP, MS, panel, read, scenes, summary, wait, wear, write

UNIT = 10**6
EXAMPLES = (116, 23, 419, 423, 477, 560, 957, 964, 1175)


def buckets(freq):
    return tuple(
        tuple(i for i, f in enumerate(freq) if j * 1000 <= f < (j + 1) * 1000) for j in range(2, 10)
    )


def center(values, bins):
    power = [fsum(values[i] for i in band) for band in bins]
    if not all(v > 0 and isfinite(v) for v in power):
        return None
    logs = [10 * log10(p) for p in power]
    m = fsum(logs) / 8
    return tuple(x - m for x in logs)


def rms(a, b):
    return round(sqrt(fsum((x - y) ** 2 for x, y in zip(a, b, strict=True)) / 8) * UNIT)


def parse_id(s):
    v = Decimal(s)
    if v != int(v):
        raise ValueError(f"not an integer identifier {s}")
    return int(v)


def dbs(root):
    def index(path):
        rows = defaultdict(list)
        with open(path, newline="", encoding="utf-8-sig") as file:
            for d in csv.DictReader(file):
                rows[parse_id(d["codanum"])].append(d)
        return rows

    meta, labels = map(index, files(root, "S58B"))
    tab = defaultdict(list)
    with open(files(root, "S182C")[0], newline="", encoding="utf-8-sig") as file:
        reader = csv.reader(file)
        ids = next(reader)
        assert ids[:2] == ["codanum", "clicknum"]
        cols = buckets([float(x) for x in ids[2:]])
        for i, j, *values in reader:
            if len(values) != len(ids) - 2:
                raise ValueError(i)
            vals = list(map(float, values))
            ok = all(vals[k] > 0 and isfinite(vals[k]) for col in cols for k in col)
            tab[parse_id(i)].append((parse_id(j), center(vals, cols) if ok else None))
    return meta, labels, tab


def linked(calls, broken, rows, db, require_name=True):
    md, ls, tab = db
    band, code, status = {}, {}, {}
    for c in calls:
        if c.focal is not True:
            continue
        i = c.line
        r = rows[i]
        n = parse_id(r["codaNUM2018"])
        flag = "linked"
        if len(md[n]) != 1:
            flag = "no metadata" if not md[n] else "ambiguous metadata"
        elif md[n][0]["focal"] != "True":
            flag = "metadata role"
        elif require_name and not (r["Name"] and r["Name"] == md[n][0]["whale"]):
            flag = "name"
        elif i in broken:
            flag = "count"
        elif abs(Decimal(md[n][0]["Duration"]) * 1000 * MS - (c.marks[-1] - c.start)) > MS:
            flag = "duration"
        elif sorted(j for j, _ in tab[n]) != list(range(1, 1 + len(c.marks))):
            flag = "indices"
        elif any(v is None for _, v in tab[n]):
            flag = "spectrum"
        if flag != "linked":
            status[i] = (flag, flag)
            continue
        band[i] = dict(tab[n])
        if len(ls[n]) != 1:
            flag = "label missing or duplicated"
        elif ls[n][0]["focal"] != "True" or ls[n][0]["whale"] != md[n][0]["whale"]:
            flag = "label metadata"
        else:
            s = ls[n][0]["autovpkcodastr"]
            if len(s) != len(c.marks) or not set(s) <= {"a", "i"}:
                flag = "label format"
            else:
                code[i] = dict(enumerate(s, 1))
        status[i] = ("linked", flag)
    return band, code, status


def available(pairs, status):
    for kind, idx in [("step", 0), ("label", 1)]:
        for role in ("C", "control"):
            counts = Counter()
            unique = defaultdict(set)
            for p in pairs:
                for x in (p.c,) if role == "C" else p.controls:
                    flag = status[x.line][idx]
                    if flag == "linked" and len(x.marks) <= p.k:
                        flag = "linked without a next mark"
                    counts[flag] += 1
                    unique[flag].add(x.line)
            for flag, n in sorted(counts.items()):
                yield dict(what=kind, role=role, reason=flag, slots=n, distinct=len(unique[flag]))
        tally = Counter()
        for p in pairs:

            def ok(x):
                return status[x.line][idx] == "linked" and len(x.marks) > p.k

            tally[
                ("C" if ok(p.c) else "no C")
                + (" with control" if any(map(ok, p.controls)) else " no control")
            ] += 1
        for flag, n in sorted(tally.items()):
            yield dict(what=kind, role="set", reason=flag, slots=n, distinct=None)


def extract(pairs, profiles, offsets=(0, 1), categorical=False, exclude=None, timing=None):
    """Match only within the locked sets. Require all listed offsets for each retained item."""
    for p in pairs:
        ordinals = tuple(p.k + k for k in offsets)
        items = [
            x for x in (p.c, *p.controls) if all(j in profiles.get(x.line, {}) for j in ordinals)
        ]
        if len(items) < 2 or items[0] is not p.c:
            continue
        if exclude is not None and any(
            set(ordinals[-2:]).intersection(exclude.get(x.line, ())) for x in (p.c, *p.controls)
        ):
            continue
        if timing == "long":
            if any(wait(x, p.k, p.u, max(offsets)) < 136 * MS for x in items):
                continue
        elif timing and wait(p.c, p.k, p.u) >= timing * MS:
            continue

        def step(x, i, j):
            v = profiles[x.line]
            return UNIT * int(v[i] != v[j]) if categorical else rms(v[i], v[j])

        record = {}
        for i, j in zip(ordinals, ordinals[1:]):
            a = step(p.c, i, j)
            b = sum(step(x, i, j) for x in items[1:]) * (60 // (len(items) - 1))
            record[i - p.k, j - p.k] = 60 * a, b
        yield p, items[1:], record


def comparison(sets, endpoint, groups=GROUP):
    out = defaultdict(list)
    cases = defaultdict(list)
    others = defaultdict(list)

    def score(data):
        if endpoint == "change":
            return tuple(x - y for x, y in zip(data[0, 1], data[-1, 0]))
        return data[endpoint]

    for p, _, data in sets:
        group = groups[p.c.tag]
        a, b = score(data)
        out[group].append(a - b)
        cases[group].append(a)
        others[group].append(b)

    def average(z):
        return mean([mean(v) for v in z.values()]) / (60 * UNIT) if z else None

    ans = summary(out, unit=UNIT, threshold=1)
    ans.update(case=average(cases), control=average(others))
    return ans


def compare(pairs, profiles, categorical=False, groups=GROUP, first=False, **filters):
    ords = (0, 1) if first else (-1, 0, 1)
    sets = list(extract(pairs, profiles, ords, categorical, **filters))
    ans = comparison(sets, (0, 1), groups)
    if categorical:
        # Descriptive only. A 1 dB boundary cannot be used for a proportion.
        ans["verdict"] = "descriptive"
    out = {"across": ans}
    if not first:
        out["before"] = comparison(sets, (-1, 0), groups)
        out["change"] = comparison(sets, "change", groups)
        if ans["verdict"] == "lead" and ans["mean"] <= out["before"]["mean"]:
            ans["verdict"] = "inconclusive"
    for key in ("before", "change"):
        if key in out:
            out[key]["verdict"] = "descriptive"
    return out, sets


def pairs_table(sets, groups=GROUP):
    for p, others, dat in sets:
        a, b = dat[0, 1]
        z = dat.get((-1, 0))
        yield dict(
            group=groups[p.c.tag],
            tag=p.c.tag,
            C=p.c.line,
            B=p.b.line,
            k=p.k,
            remaining_ms=wait(p.c, p.k, p.u) / MS,
            controls=",".join(str(x.line) for x in others),
            across=a / (60 * UNIT),
            control=b / (60 * UNIT),
            delta=(a - b) / (60 * UNIT),
            before=z[0] / (60 * UNIT) if z else None,
            control_before=z[1] / (60 * UNIT) if z else None,
        )


def by_date(sets):
    for group in sorted({GROUP[p.c.tag] for p, _, _ in sets}):
        rows = [r for r in sets if GROUP[r[0].c.tag] == group]
        a = comparison(rows, (0, 1))
        b = comparison(rows, (-1, 0))
        yield dict(
            group=group,
            n=len(rows),
            observed=a["case"],
            reference=a["control"],
            delta=a["mean"],
            prior=b["mean"],
            difference=a["mean"] - b["mean"],
        )


def examples(calls, band, code, near, group="S182C"):
    for c in calls:
        if c.line not in EXAMPLES:
            continue
        i = c.line
        for j in range(1, len(c.marks)):
            a = band.get(i, {})
            b = code.get(i, {})
            yield dict(
                source=group,
                C=i,
                step=j,
                close_10=int(bool({j, j + 1}.intersection(near.get(i, ())))),
                rms=rms(a[j], a[j + 1]) / UNIT if j in a and j + 1 in a else None,
                change=int(b[j] != b[j + 1]) if j in b and j + 1 in b else None,
            )


def second(pairs, profiles, categorical, groups=GROUP, **filters):
    return {
        f"{i} to 2": {
            **comparison(
                list(extract(pairs, profiles, (i, 2), categorical, **filters)), (i, 2), groups
            ),
            "verdict": "descriptive",
        }
        for i in [0, 1]
    }


def run(root, out):
    calls, broken = read(root)
    flags, _, meta = flag_table(root, calls, broken)
    db = dbs(root)
    band, code, status = linked(calls, broken, meta, db)
    relaxed = linked(calls, broken, meta, db, False)
    by = scenes(calls)
    masks = wear()
    rows = [p for p in panel(by, masks) if p.controls]
    early = [p for p in panel(by, masks, ks=(1,)) if p.controls]
    bad = flags["review"] | flags["old"] | flags["ms2"]
    joint = [
        p
        for p in rows
        if not similar_gaps(p.c, p.b, 10)
        and bad.isdisjoint(x.line for x in (p.c, p.b, *p.controls))
    ]
    signals = pressure(root)
    hist = [
        context(p, sorted(by[p.c.scene], key=lambda x: (x.start, x.line)), signals, masks)
        for p in rows
    ]
    near = contact(calls, 10)[1]
    stats, links, dates, details = [], [], [], []
    for name, s in [("strict", status), ("ignore_name", relaxed[2])]:
        links.extend(dict(link=name, **z) for z in available(rows, s))
    for j, (what, prof) in enumerate([("dB", band), ("switch", code)]):
        for kind, sample, chosen, opts in [
            ("base", rows, prof, {}),
            ("ignore_name", rows, relaxed[j], {}),
            ("far", rows, prof, {"exclude": near}),
            ("joint", joint, prof, {}),
            ("history", [p for p in hist if p.controls], prof, {}),
            ("long", rows, prof, {"timing": "long"}),
            ("below35", rows, prof, {"timing": 35}),
            ("below100", rows, prof, {"timing": 100}),
            ("first", early, prof, {"first": True}),
        ]:
            scores, sets = compare(sample, chosen, bool(j), **opts)
            if kind in ("base", "long", "far"):
                scores.update(second(sample, chosen, bool(j), **opts))
            for endpoint, ans in scores.items():
                if kind != "base":
                    ans["verdict"] = "descriptive"
                stats.append(dict(what=what, sample=kind, endpoint=endpoint, **ans))
            if kind == "base":
                details.extend(dict(what=what, **z) for z in pairs_table(sets))
                dates.extend(dict(what=what, **z) for z in by_date(sets))
    write(out, "spectra_links", links)
    write(out, "spectra_sets", details)
    write(out, "spectra_dates", dates)
    write(out, "spectra", stats)
    write(out, "spectra_examples", examples(calls, band, code, near))


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
