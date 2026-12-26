"""Checks on prior motion, social activity, disputed labels and their clocks."""

import argparse
from bisect import bisect_left
from collections import defaultdict
import csv
import hashlib
import importlib.util
from itertools import combinations
from pathlib import Path
from statistics import median, mean

import numpy as np

from pending import (
    TAGS,
    ROOT,
    GROUP,
    MS,
    S,
    MAIN,
    MAIN_SHA,
    controls,
    records,
    panel,
    read,
    wear,
    scenes,
    wait,
    write,
)
from flags import contact, second
from news import select, history, forecast, earlier, compare as news_compare, gap
from score import compare
from replay import move


def verify(path, h):
    with open(path, "rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != h:
            raise ValueError(f"{path.name} checksum failed")
    return path


def pressure(root):
    path = ROOT.parents[1] / "tools/s06.py"
    verify(path, "7dfe2926e01b40ab0552cba2aaf760402dd727e9675e2101cb70e132d12fd139")
    spec = importlib.util.spec_from_file_location("s06", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    out = {}
    with open(ROOT / "inputs.tsv") as src:
        for r in csv.DictReader(src, delimiter="\t"):
            if not r["path"].startswith("S06/"):
                continue
            path = verify(root / r["path"], r["sha256"])
            data = module.loadmat(str(path), repair=("faults", "end"), variable_names=["p", "fs"])
            fs = float(data["fs"].item())
            assert int(fs * 2) == fs * 2
            out[path.name[5:9]] = data["p"].ravel(), int(fs * 2)
    assert set(out) == set(TAGS)
    return out


def level(signals, tag, t):
    p, fs = signals[tag]
    if t < S or tag == "091a" and t >= 6432 * S:
        return None
    i = -((-t * fs) // (2 * S))
    j = -(((S - t) * fs) // (2 * S))
    if i > len(p):
        return None
    v = p[j:i]
    v = v[np.isfinite(v) & (v >= -5) & (v <= 1300)]
    return float(np.median(v)) if len(v) >= 5 else None


def depth(signals, masks, c, t):
    if t - 11 * S < masks[c.tag][0] or t > masks[c.tag][1]:
        return None
    a, b = level(signals, c.tag, t), level(signals, c.tag, t - 10 * S)
    return (a, a - b) if a is not None and b is not None else None


def normal(z):
    return z is not None and z[0] >= 1


def setting(seq, c):
    prior = [v for v in seq if c.start - 10 * S <= v.start < c.start]
    n = sum(v.role == c.role for v in prior)
    h = earlier(seq, c, c.start)
    return n, len(prior) - n, gap(h[0]) if h else None


def similar(a, b):
    if a is None or b is None:
        return a is None and b is None
    return 5 * max(a, b) <= 6 * min(a, b)


def matches(a, b):
    return normal(a) and normal(b) and abs(a[0] - b[0]) <= 10 and abs(a[1] - b[1]) <= 3


def context(p, seq, signals, masks, shift=0):
    """Filter eligible controls by histories known before their respective decisions."""

    def prior(c):
        return (
            depth(signals, masks, c, c.start + shift),
            depth(signals, masks, c, c.marks[p.k - 1] + p.u + shift),
            *setting(seq, c),
        )

    x, y, a, b, h = prior(p.c)

    def ok(c):
        u, v, m, n, g = prior(c)
        return (
            matches(x, u)
            and matches(y, v)
            and abs(a - m) <= 1
            and abs(b - n) <= 1
            and similar(h, g)
        )

    opts = controls(p, seq, masks[p.c.tag])
    return p._replace(controls=tuple(c for c in opts if ok(c))[:5])


def reblock(meta, all_tags):
    links = dict(GROUP)
    days = {t[:3]: t for t in TAGS}
    found = {}
    for r in meta.values():
        day = r["Tag"][-4:]
        if (all_tags or day in links) and float(r["Focal"] or 0) and r["IDN"].isdigit():
            t = days[day[:3]]
            earlier = found.setdefault(r["IDN"], t)
            a, b = links[t], links[earlier]
            links = {tag: b if val == a else val for tag, val in links.items()}
    return links


def similar_gaps(x, y, width):
    return len(x.marks) == len(y.marks) and all(
        abs((p - q) - (u - v)) <= width * MS
        for p, q, u, v in zip(x.marks[1:], x.marks, y.marks[1:], y.marks)
    )


def flag_table(root, calls, broken):
    meta = dict(enumerate(records(root / MAIN, MAIN_SHA), 2))
    labels = {x.line: x for x in calls}
    old = set()
    by = defaultdict(list)
    for x in calls:
        if x.line not in broken:
            by[x.tag[:3], len(x.marks)].append(x)
    for seq in by.values():
        for x, y in combinations(seq, 2):
            if x.tag != y.tag and similar_gaps(x, y, 2):
                old.update((x.line, y.line))
    cross = second(root)
    dual = {i for i in cross if labels[i].focal and any(labels[j].focal for j in cross[i])}
    ipi = {}
    for i, c in labels.items():
        v = [float(meta[i].get("IPI" + str(j)) or 0) for j in range(1, min(40, len(c.marks)) + 1)]
        clean = [x for x in v if 1 <= x <= 10]
        if len(clean) >= 3:
            ipi[i] = median(clean)
    flags = dict(
        ms1=set(contact(calls, 1, True)[0]),
        ms2=set(contact(calls)[0]),
        ms10=set(contact(calls, 10)[0]),
        old=old,
        review=set(cross),
        dual=dual,
    )
    return flags, ipi, meta


def level_class(z):
    return (
        "unknown"
        if z is None
        else "shallow"
        if z[0] < 1
        else "1-10"
        if z[0] < 10
        else "10-100"
        if z[0] < 100
        else "100+"
    )


def score_checks(root, calls, broken, by, masks, signals, out):
    flags, ipi, meta = flag_table(root, calls, broken)
    pairs = [p for p in panel(by, masks) if p.controls]
    updates = [o for o in select(by, masks, {}) if history(o) == "eligible"]
    pending, news, details, stage = [], [], [], []

    def both(name, ps, os, groups=GROUP):
        pending.append(compare(name, [p for p in ps if p.controls], groups=groups))
        news.append(news_compare(name, [forecast(o, groups) for o in os]))

    def touched(p):
        if hasattr(p, "h_c"):
            return p.involved
        return {x.line for x in (p.c, p.b, *p.controls)}

    def shape(p):
        return abs(p.b.start - p.c.start) <= 2 * S and similar_gaps(p.c, p.b, 10)

    def ipi_ok(p):
        return ipi.get(p.c.line) is not None and ipi.get(p.b.line) is not None

    def apart(p):
        return ipi_ok(p) and abs(ipi[p.c.line] - ipi[p.b.line]) >= 0.2

    joint = flags["review"] | flags["old"] | flags["ms2"]
    for name, pred in [
        ("reference", lambda p: True),
        ("shape", lambda p: not shape(p)),
        ("joint", lambda p: not shape(p) and not joint.intersection(touched(p))),
        ("ipi_measured", ipi_ok),
        ("ipi_split", apart),
        ("ipi_and_ms2", lambda p: apart(p) and flags["ms2"].isdisjoint(touched(p))),
        ("no_061", lambda p: p.c.tag != "061b"),
        ("no_134", lambda p: p.c.tag != "134a"),
    ] + [(k, lambda p, bad=bad: bad.isdisjoint(touched(p))) for k, bad in flags.items()]:
        both(name, filter(pred, pairs), filter(pred, updates))
    for any_tag in (False, True):
        both("IDN_all" if any_tag else "IDN", pairs, updates, reblock(meta, any_tag))
    keep = [
        p._replace(controls=tuple(x for x in p.controls if x.line not in joint))
        for p in pairs
        if p.c.line not in joint and p.b.line not in joint and not shape(p)
    ]
    pending.append(compare("prune", [p for p in keep if p.controls]))
    used = set()
    unique = []
    for p in sorted(pairs, key=lambda p: (TAGS.index(p.c.tag), p.c.start, p.c.line)):
        alt = next((x for x in p.controls if x.line not in used), None)
        if p.c.line not in used and alt:
            used.update([p.c.line, alt.line])
            unique.append(p._replace(controls=(alt,)))
    pending.append(compare("one_to_one", unique))
    ordered = {s: sorted(seq, key=lambda x: (x.start, x.line)) for s, seq in by.items()}
    strict = []
    for p in pairs:

        def tight(x):
            return all(
                20 * max(a, b) <= 21 * min(a, b)
                for a, b in zip(np.diff(p.c.marks[: p.k]), np.diff(x.marks[: p.k]))
            )

        opts = tuple(x for x in p.controls if tight(x))
        if opts:
            strict.append(p._replace(controls=opts))
    pending.append(compare("five_percent", strict))
    for shift in (-S, 0, S):
        ms = str(shift // S)

        def deep(p):
            if hasattr(p, "h_c"):
                return all(
                    normal(depth(signals, masks, p.c, t + shift)) for t in (p.c.start, p.b.start)
                )
            return all(
                normal(depth(signals, masks, c, t + shift))
                for c in (p.c, *p.controls)
                for t in (c.start, c.marks[p.k - 1] + p.u)
            )

        both("deep_sets_" + ms, filter(deep, pairs), filter(deep, updates))
        close = [context(p, ordered[p.c.scene], signals, masks, shift) for p in pairs]
        pending.append(compare("history_" + ms, [p for p in close if p.controls]))
        if not shift:
            for c in close:
                stage.append(dict(C=c.c.line, controls=",".join(str(x.line) for x in c.controls)))
    for name, rows in [("entry", pairs), ("update", updates)]:
        for p in rows:
            a = depth(signals, masks, p.c, p.c.start)
            b = depth(signals, masks, p.c, p.b.start)
            z = level(signals, p.c.tag, p.b.start)
            details.append(
                dict(
                    panel=name,
                    C=p.c.line,
                    B=p.b.line,
                    C_depth=level_class(a),
                    B_depth=level_class(b),
                    delta_before_B_m=round(b[1], 1) if b else None,
                    surface=int(z < 1) if z is not None else None,
                    ipi_available=int(ipi_ok(p)),
                    ipi_apart=int(apart(p)),
                    shape=int(shape(p)),
                    **{k: int(bool(bad & touched(p))) for k, bad in flags.items()},
                )
            )
    write(out, "contexts", details)
    write(out, "prior_matching", stage)
    write(out, "entry_checks", pending)
    write(out, "news_checks", news)
    return pairs, updates, flags


def balance(pairs, by, signals, masks, out):
    info = []
    stats = defaultdict(lambda: defaultdict(list))
    for p in pairs:
        for i, x in enumerate((p.c, *p.controls)):
            d = x.marks[p.k - 1] + p.u
            latest = x.marks[p.k - 1] - x.marks[p.k - 2]
            residual = wait(x, p.k, p.u)
            a, b, _ = setting(by[x.scene], x)
            z = depth(signals, masks, x, d)
            if i == 0:
                xset = []
            xset.append(
                dict(
                    first=gap(x) / MS,
                    latest=latest / MS,
                    tilt=(latest - gap(x)) / MS if p.k >= 3 else None,
                    elapsed_fraction=p.u / latest,
                    own=a,
                    other=b,
                    level=z[0] if z else None,
                    move=z[1] if z else None,
                )
            )
            info.append(
                dict(
                    case=p.c.line,
                    row=x.line,
                    kind="case" if i == 0 else "control",
                    k=p.k,
                    prior_ms=latest / MS,
                    through400_ms=min(residual / MS, 400) if residual is not None else 400,
                    listed=int(residual is not None),
                    by35=int(residual is not None and residual <= 35 * MS),
                    by100=int(residual is not None and residual <= 100 * MS),
                )
            )
        for key in xset[0]:
            vals = [r[key] for r in xset]
            if None not in vals:
                stats[key][GROUP[p.c.tag]].append((vals[0], mean(vals[1:])))
    rows = []
    for key, gs in stats.items():
        a, b = [mean(mean(x[j] for x in seq) for seq in gs.values()) for j in (0, 1)]
        rows.append(
            dict(
                measure=key,
                cases=sum(map(len, gs.values())),
                groups=len(gs),
                case=a,
                control=b,
                difference=a - b,
            )
        )
    write(out, "balance", rows)
    write(out, "risk_sets", info)


def translated(by, dt):
    return {
        scene: [move(c, dt * MS) if c.focal is False else c for c in seq]
        for scene, seq in by.items()
    }


def exclusive(by, keep, width):
    revised = {}
    reference = defaultdict(list)
    for s, seq in by.items():
        reference[s[:2]].extend(t for c in seq if c.focal == keep for t in c.marks)
    for s, seq in by.items():
        ref = sorted(reference[s[:2]])

        def distant(t):
            j = bisect_left(ref, t - width * MS)
            return j >= len(ref) or ref[j] > t + width * MS

        calls = []
        for c in seq:
            if c.focal is not None and c.focal != keep:
                c = c._replace(marks=tuple(t for t in c.marks if distant(t)))
            if c.marks:
                calls.append(c)
        revised[s] = calls
    return revised


def edit_trials(by, masks, out):
    entry, opening, counts = [], [], []
    base = None
    for name, v in (
        [("reference", by)]
        + [("B_ms_" + str(t), translated(by, t)) for t in (-15, -5, 5, 15)]
        + [
            (("keep_C_" if keep else "keep_B_") + str(w), exclusive(by, keep, w))
            for w in (1, 2, 10)
            for keep in (True, False)
        ]
    ):
        ps = [p for p in panel(v, masks) if p.controls]
        os = [p for p in select(v, masks, {}) if history(p) == "eligible"]
        entry.append(compare(name, ps))
        opening.append(news_compare(name, [forecast(o) for o in os]))
        sets = [
            {p.c.line: (p.b.line, p.k, p.u, tuple(c.line for c in p.controls)) for p in ps},
            {p.c.line: (p.b.line, tuple(c.line for c in p.h_b + p.h_c)) for p in os},
        ]
        if base is None:
            base = sets
        for kind, before, after in zip(("entry", "opening"), base, sets, strict=True):
            shared = before.keys() & after.keys()
            counts.append(
                dict(
                    panel=name,
                    kind=kind,
                    lost=len(before) - len(shared),
                    added=len(after) - len(shared),
                    same_C=len(shared),
                    revised=sum(before[k] != after[k] for k in shared),
                )
            )
    write(out, "entry_edits", entry)
    write(out, "news_edits", opening)
    write(out, "eligibility_edits", counts)


def run(root, out):
    calls, broken = read(root)
    masks = wear()
    by = scenes(calls)
    signals = pressure(root)
    pairs, updates, flags = score_checks(root, calls, broken, by, masks, signals, out)
    print("screens", len(pairs), len(updates), {k: len(v) for k, v in flags.items()})
    balance(pairs, by, signals, masks, out)
    edit_trials(by, masks, out)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
