"""Archived positive controls, background injections, field counts and coordinate-free summaries."""

from bisect import bisect_left
from collections import Counter, defaultdict

import duckdb
import numpy as np

from floor import (
    ARMS,
    METHODS,
    Catalog,
    Points,
    clicks,
    deployment,
    metadata,
    previous_days,
    vectors,
    windows,
)
from records import HERE, rows

STEPS = "pair clock clean apart prior eligible kept answer uncertain unlisted first same five either previous tracks"
FILES = "recordings days groups seconds all_clicks assigned echoes good_clicks"
SUBSETS = ("eligible", "sperm")


def old_runs(files):
    locations = {}
    for key in files:
        tag, stamp = key
        if tag[:3] in ("BLE", "CHB", "WIL", "VAC", "SAV", "HAT", "JAX"):
            f = "AMAR" + tag.split("-")[-1] + "." + stamp
            assert f not in locations
            locations[f] = key
    base = HERE.parent

    def signature(r):
        return r["file"], round(float(r["start_s"]), 2), int(r["clicks"])

    drawn = {
        signature(r)
        for r in rows(base / "adeon-codas-look.csv")
        if r["drawn"] == "coda" and r["verdict"] == "clear"
    }
    matches = defaultdict(list)
    inventory = defaultdict(Counter)
    for split in ("dev", "held"):
        for r in rows(base / f"adeon-codas-{split}.csv"):
            if r["echo_s"]:
                continue
            f, ts, n = signature(r)
            marks = ts + np.cumsum([0] + [int(x) for x in r["gaps_ms"].split()]) / 1000
            assert len(marks) == n
            names = [split] + (["clear"] if split == "held" and signature(r) in drawn else [])
            for subset in names:
                counts = inventory[subset]
                counts["total"] += 1
                if f in locations:
                    key = locations[f]
                    counts["file"] += 1
                    counts["eligible"] += files[key][3]
                    matches[key].append((subset, marks))
    return matches, inventory


def hits(t, template):
    if not len(t):
        return 0, 0
    pos = t.searchsorted(template)
    left, right = np.maximum(pos - 1, 0), np.minimum(pos, len(t) - 1)
    nn = np.where(np.abs(template - t[left]) <= np.abs(t[right] - template), left, right)
    ok = np.abs(t[nn] - template) <= 0.010
    return int(ok[0]), len(set(nn[ok]))


def benchmark(counter, matches, t, p, calls, seconds, eligible):
    for subset, marks in matches:
        for delta in (0, -5, 5, -10, 10, -20, 20):
            ref = marks + delta
            if delta and (ref[0] < 0 or ref[-1] > seconds):
                continue
            for batch in ["all", "eligible"] if eligible else ["all"]:
                k = counter[subset, batch, "shift" if delta else "aligned"]
                k["runs"] += 1
                k["marks"] += len(ref)
                for name, times in (("raw", t), ("screen", p.t)):
                    first, match = hits(times, ref)
                    k[name + "_first"] += first
                    k[name + "_marks"] += match
                    k[name + "_80"] += match >= 0.8 * len(ref)
                    k[name + "_all"] += match == len(ref)
                if batch == "eligible":
                    for method in METHODS:
                        k[method] += any(
                            c.n == len(ref) and np.all(np.abs(c.ts - ref) <= 0.010)
                            for c in calls[method]
                        )


def add_plants(p, times, u, loud, dead):
    n = len(p.t)
    t = np.concatenate([p.t, *times])
    extra = np.arange(len(t) - n)
    level = np.r_[p.level, loud]
    if dead:
        keep, times_kept = [], []
        for i in np.lexsort((np.arange(len(t)), t, -level)):
            pos = bisect_left(times_kept, t[i])
            if all(abs(t[i] - y) >= dead for y in times_kept[max(0, pos - 1) : pos + 1]):
                keep.append(i)
                times_kept.insert(pos, t[i])
        ids = np.asarray(keep)
    else:
        ids = np.arange(len(t))
    order = ids[np.lexsort((ids, t[ids]))]
    return Points(
        t[order],
        np.vstack([p.u, u])[order],
        level[order],
        np.r_[p.track, extra * 0 - 1][order],
        np.r_[p.ids, -1 - extra][order],
    )


def plants(out, catalog, bg, samples, rng):
    picks = rng.integers(len(catalog.plants), size=(len(samples), 4))
    totals = defaultdict(Counter)
    for key, selection in zip(samples, picks):
        p = bg[key]
        shapes = [np.cumsum(np.r_[0, catalog.plants[i]]) for i in selection]
        a, b, z, q = shapes
        lengths = [len(x) for x in shapes]
        n = sum(lengths)
        directions = np.repeat([0, 100, -100, -100], lengths) + rng.uniform(0, 360)
        u = vectors(directions + rng.normal(0, 1.5, n), 20 + rng.normal(0, 1.5, n))
        loud = 20 + rng.normal(0, 1, n)
        labels = list(map(tuple, np.split(-1 - np.arange(n), np.cumsum(lengths)[:-1])))
        for kind, gap in zip(ARMS, (0.075, 0.300, a[-1] + 0.300)):
            ts = [40 + a, 40 + gap + b, 34 + z, 43 + max(a[-1], gap + b[-1]) + q]
            for ms in (0, 8, 16):
                mix = add_plants(p, ts, u, loud, ms / 1000)
                recovered = catalog.classify(mix, 70)
                for method in ("broad", "template"):
                    seq = recovered[method]
                    found = {r.ids for r in seq}
                    aa, bb, zz, cc = [x in found for x in labels]
                    k = totals[method, ms, kind]
                    k["sets"] += 1
                    k.update(
                        A=aa, B=bb, prior=zz, reply=cc, pair=aa and bb, four=aa and bb and zz and cc
                    )
                    cases = windows(seq, 70, True, defaultdict(Counter))
                    for arm, x, y, w, c, status in cases:
                        if arm == kind and (x.ids, y.ids, w.ids) == tuple(labels[:3]):
                            k["window"] += 1
                            k["answered"] += c is not None
                            k["exact"] += c is not None and c.ids == labels[3]
    for (method, ms, arm), counts in sorted(totals.items()):
        names = "sets A B prior reply pair four window answered exact"
        out.put(
            "floor_plants",
            "method separation_ms arm " + names,
            method,
            ms,
            arm,
            *(counts[k] for k in names.split()),
        )


def analyze(out, paths, s19a, phase=None):
    files = metadata(paths)
    groups = previous_days(files)
    catalog = Catalog(s19a)
    matches, inventory = old_runs(files)
    rng = np.random.default_rng(298625)
    background = sorted(k for k, (s, n, kind, ok) in files.items() if s >= 90 and ok)
    samples = [background[i] for i in rng.integers(len(background), size=500)]
    need = set(samples)
    bg = {}
    by_file = defaultdict(Counter)
    check = defaultdict(Counter)
    by_run = defaultdict(Counter)
    by_arm = defaultdict(lambda: defaultdict(Counter))
    info = defaultdict(set)
    observed = 0
    with duckdb.connect(
        config={
            "threads": 1,
            "autoload_known_extensions": False,
            "autoinstall_known_extensions": False,
        }
    ) as connection:
        for path in sorted(path for path in paths if path.suffix == ".parquet"):
            for key, raw in deployment(connection, path, files):
                seconds, n, kind, ok = files[key]
                date = key[1][:8]
                spelling = groups[date]
                p = clicks(raw)
                observed += n
                if key in need:
                    bg[key] = p.take(p.t <= 70)
                tallies = (
                    ["all"]
                    + (["eligible"] if ok else [])
                    + (["sperm"] if ok and kind == "sperm" else [])
                )
                for subset in tallies:
                    s = by_file[subset]
                    s.update(
                        recordings=1,
                        seconds=seconds,
                        all_clicks=n,
                        assigned=int(np.sum(raw["whale"] >= 0)),
                        echoes=int(raw["echo"].sum()),
                        good_clicks=len(p.t),
                    )
                    info[subset, "days"].add(date)
                    info[subset, "groups"].add(spelling)
                forward = catalog.classify(p, seconds) if ok else {}
                if key in matches:
                    benchmark(
                        check, matches[key], raw["second"].astype(float), p, forward, seconds, ok
                    )
                if not ok:
                    continue
                if phase is not None and forward["template"]:
                    phase.add(key, forward["template"], seconds)
                turned = p.turn(seconds)
                backward = catalog.classify(turned, seconds)
                for direction, result in (
                    ("forward", forward),
                    ("reverse", backward),
                    ("forward_550", catalog.classify(p, seconds, 0.55)),
                    ("reverse_550", catalog.classify(turned, seconds, 0.55)),
                ):
                    for method, seq in result.items():
                        if not seq:
                            continue
                        for subset in tallies[1:]:
                            group = subset, direction, method
                            stats = by_run[group]
                            stats.update(
                                recordings=1,
                                runs=len(seq),
                                fives=sum(c.n == 5 for c in seq),
                                majority=sum(c.track >= 0 for c in seq),
                            )
                            info[group, "days"].add(date)
                            info[group, "groups"].add(spelling)
                            for az in (True, False):
                                basis = group + (int(az),)
                                for arm, a, b, z, c, status in windows(
                                    seq, seconds, az, by_arm[basis]
                                ):
                                    k = basis + (arm,)
                                    info[k, "kept"].add(spelling)
                                    if c is not None:
                                        info[k, "answer"].add(spelling)
                                        out.put(
                                            "floor_returns",
                                            "subset order rule bearing arm deployment recording start_s gap_s before A B C intervening",
                                            *basis,
                                            arm,
                                            key[0],
                                            key[1],
                                            a.t,
                                            b.t - a.t,
                                            z.n,
                                            a.n,
                                            b.n,
                                            c.n,
                                            seq.index(c) - seq.index(b) - 1,
                                        )
    assert observed == 49571724 and set(bg) == need
    for key, info0 in files.items():
        seconds, n, kind, ok = info0
        if n == 0:
            by_file["all"]["recordings"] += 1
            by_file["all"]["seconds"] += seconds
            info["all", "days"].add(key[1][:8])
            info["all", "groups"].add(groups[key[1][:8]])
            if key in matches:
                a = np.array([])
                benchmark(check, matches[key], a, Points(a, a, a, a, a), {}, seconds, False)
    for subset in ("all", *SUBSETS):
        s = by_file[subset]
        for field in ("days", "groups"):
            s[field] = len(info[subset, field])
        out.put("floor_files", "subset " + FILES, subset, *(s[k] for k in FILES.split()))
    assert by_file["all"]["recordings"] == len(files)
    for subset in SUBSETS:
        for direction in ("forward", "reverse", "forward_550", "reverse_550"):
            for method in METHODS:
                group = subset, direction, method
                stats = by_run[group]
                out.put(
                    "floor_runs",
                    "subset order rule files dates groups runs fives majority",
                    *group,
                    stats["recordings"],
                    len(info[group, "days"]),
                    len(info[group, "groups"]),
                    stats["runs"],
                    stats["fives"],
                    stats["majority"],
                )
                for az in (1, 0):
                    basis = group + (az,)
                    for arm in ARMS:
                        k = basis + (arm,)
                        counts = by_arm[basis][arm]
                        out.put(
                            "floor_windows",
                            "subset order rule bearing arm " + STEPS + " kept_groups answer_groups",
                            *k,
                            *(counts[j] for j in STEPS.split()),
                            len(info[k, "kept"]),
                            len(info[k, "answer"]),
                        )
    for label, counts in sorted(inventory.items()):
        out.put(
            "floor_sources",
            "source listed located eligible",
            label,
            counts["total"],
            counts["file"],
            counts["eligible"],
        )
    for key, counts in sorted(check.items()):
        fields = "runs marks raw_first raw_marks raw_80 raw_all screen_first screen_marks screen_80 screen_all"
        out.put(
            "floor_control",
            "source batch timing " + fields + " broad template slow",
            *key,
            *(counts[j] for j in fields.split()),
            *(counts[j] if key[1] == "eligible" else None for j in METHODS),
        )
    plants(out, catalog, bg, samples, rng)
