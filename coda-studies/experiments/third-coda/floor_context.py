"""Does each putative coda simply continue a local click train? See floor-checks.md."""

import csv
import gzip
from collections import Counter, defaultdict
from dataclasses import dataclass
from math import cos, radians

import duckdb
import numpy as np

from floor import (
    ARMS,
    C8,
    Call,
    Catalog,
    Points,
    clicks,
    metadata,
    previous_days,
    windows,
)
from records import HERE, rows
from reports import diff, fmt

ROLES = ("before", "A", "B", "C")


@dataclass
class Episode:
    key: tuple
    arm: str
    group: str
    calls: tuple[Call, ...]
    symmetric: bool
    sperm: bool
    broad: list
    sample: Points
    raw: dict
    seconds: int
    intervening: int

    @property
    def anchor(self):
        return (*self.key, self.arm, self.calls[1].t)

    @property
    def tracks(self):
        z, a, b, q = (c.track for c in self.calls)
        return min(a, b, z) >= 0 and z == q and len({a, b, z}) == 3


def selected():
    return list(rows(HERE / "floor-recheck.tsv", "\t"))


def recheck(by):
    """If the whole survey ran, verify the list against it directly."""
    if "floor_returns" in by:
        columns, *data = by["floor_returns"]
        original = [
            dict(zip(columns, line))
            for line in data
            if line[:4] == ["eligible", "forward", "template", "1"]
        ]
        index = selected()
        assert [{key: r[key] for key in index[0]} for r in original] == index


def recalculate(seq, seconds):
    for arm, a, b, z, c, status in windows(seq, seconds, True, defaultdict(Counter)):
        if c is not None:
            yield arm, (z, a, b, c), seq.index(c) - seq.index(b) - 1


def episodes(paths, s19a):
    files = metadata(paths)
    groups = previous_days(files)
    catalog = Catalog(s19a)
    wanted = defaultdict(list)
    for r in selected():
        wanted[r["deployment"], r["recording"]].append(r)
    with duckdb.connect(
        config={
            "threads": 1,
            "autoload_known_extensions": False,
            "autoinstall_known_extensions": False,
        }
    ) as db:
        parts = {p.stem: p for p in paths if p.suffix == ".parquet"}
        for key, index in wanted.items():
            dep, stamp = key
            seconds, n, kind, ok = files[key]
            assert ok
            v = db.execute(
                """SELECT second,bearing,height,loud,alike,x,y,up,whale,echo
                            FROM read_parquet(?,file_row_number=true) WHERE recording=?
                            ORDER BY second,file_row_number""",
                [str(parts[dep]), stamp],
            ).fetchnumpy()
            assert n == len(v["second"])
            p = clicks(v)
            main = catalog.classify(p, seconds)
            alternate = catalog.classify(p, seconds, 0.55)
            further = {
                (k, tuple(c.ids for c in calls))
                for k, calls, _ in recalculate(alternate["template"], seconds)
            }
            found = list(recalculate(main["template"], seconds))
            assert len(index) == len(found)
            for r, (k, calls, m) in zip(index, found, strict=True):
                z, a, b, c = calls
                assert (k, fmt(a.t), fmt(b.t - a.t)) == (r["arm"], r["start_s"], r["gap_s"])
                assert [call.n for call in calls] == [int(r[x]) for x in ROLES] and m == int(
                    r["intervening"]
                )
                same = (k, tuple(call.ids for call in calls)) in further
                yield Episode(
                    key,
                    k,
                    groups[stamp[:8]],
                    calls,
                    same,
                    kind == "sperm",
                    main["broad"],
                    p,
                    v,
                    seconds,
                    m,
                )


def tracks(paths):
    matches = {}
    for path in paths:
        if path.suffix == ".gz":
            with gzip.open(path, "rt", newline="") as stream:
                for r in csv.DictReader(stream):
                    key = (path.name[:-7], r["recording"], int(r["whale"]))
                    assert key not in matches
                    matches[key] = r
    return matches


def nearby(t, c):
    return c.t - t[t < c.t][::-1], t[t > c.end] - c.end


def steady(seq):
    v = np.diff(seq)
    return bool(v.min() >= 0.30 and v.max() <= 1.2 and np.max(np.abs(v / np.median(v) - 1)) <= 0.20)


def pace(c, p, v):
    gap = np.diff(c.ts)
    med = np.median(gap)
    rel = gap.std() / gap.mean()
    angle = p.u @ c.unit
    pre, post = nearby(p.t[angle >= C8], c)
    edge12 = nearby(p.t[angle >= cos(radians(12))], c)
    before, after = (int((x <= 10).sum()) for x in (pre, post))
    enough = min(before, after) >= 3
    continuous = enough and steady(np.r_[c.t - pre[:3][::-1], c.ts, c.end + post[:3]])
    earlier = later = 0
    outside = None
    similar = False
    if c.track >= 0:
        tt = v["second"][v["whale"] == c.track].astype(float)
        x, y = nearby(tt, c)
        earlier, later = (int((d <= 10).sum()) for d in (x, y))
        if min(earlier, later) >= 3:
            outside = np.median(np.r_[np.diff(x[:earlier]), np.diff(y[:later])])
            similar = bool(abs(med - outside) <= 0.10 * outside)
    return {
        "gap_min": gap.min(),
        "gap_median": med,
        "cv": rel,
        "min300": bool(gap.min() >= 0.30),
        "min350": bool(gap.min() >= 0.35),
        "usual": bool(0.35 <= med <= 1.2 and rel <= 0.10),
        "left_s": pre[0] if len(pre) else None,
        "right_s": post[0] if len(post) else None,
        "quiet1": all(not (t <= 1).any() for t in (pre, post)),
        "quiet2": all(not (t <= 2).any() for t in (pre, post)),
        "quiet12": all(not (t <= 1).any() for t in edge12),
        "left10": before,
        "right10": after,
        "steady": continuous,
        "tracked": int((v["whale"][list(c.ids)] >= 0).sum()),
        "majority": c.track if c.track >= 0 else None,
        "sideL": earlier,
        "sideR": later,
        "outside": outside,
        "continues": similar,
    }


def indicators(e):
    data = [pace(c, e.sample, e.raw) for c in e.calls]
    quiet = all(x["quiet1"] and not x["steady"] and not x["continues"] for x in data)
    return data, quiet


def contrast(out, items, group, level):
    def take(k):
        return [int(e.calls[-1].n == 5) for e in items if e.arm == k]

    responses = [take(k) for k in ("near", "stagger", "offset")]
    a, b, c = responses
    out.put(
        "floor_paired",
        "selection value near five_near stagger five_stagger offset five_offset diff_stagger diff_offset",
        group,
        level,
        *(i for r in responses for i in [len(r), sum(r)]),
        diff(a, b),
        diff(a, c),
    )


def summarize(out, items):
    contrast(out, items, "all", "all")
    for group, key in [
        ("time", lambda e: e.group),
        ("day", lambda e: e.key[1][:8]),
        ("recording", lambda e: "/".join(e.key)),
        ("deployment", lambda e: e.key[0]),
    ]:
        by = defaultdict(list)
        for e in items:
            by[key(e)].append(e)
        for level, q in sorted(by.items()):
            contrast(out, q, group, level)
            if group in ("time", "deployment"):
                contrast(out, [e for e in items if key(e) != level], "without_" + group, level)
        for alt in ("stagger", "offset"):
            both = [v for v in by.values() if {"near", alt} <= {e.arm for e in v}]
            contrast(
                out, [e for v in both for e in v if e.arm in ("near", alt)], "shared_" + group, alt
            )


def analyze(out, paths, s19a, trackfiles):
    recheck(out.by)
    labels = tracks(trackfiles)
    items = list(episodes(paths, s19a))
    assert len(items) == 86 and sum(e.tracks for e in items) == 5
    totals = defaultdict(Counter)
    summarize(out, items)
    for e in items:
        data, quiet = indicators(e)
        z, a, b, q = e.calls
        shared = "deployment recording arm start"
        for name, c, r in zip(ROLES, e.calls, data, strict=True):
            info = labels[(*e.key, c.track)] if c.track >= 0 else {}
            out.put(
                "floor_pace",
                shared
                + " role time clicks "
                + " ".join(r.keys())
                + " track_steady track_pulses_ms track_spacing",
                *e.anchor,
                name,
                c.t,
                c.n,
                *r.values(),
                *(info.get(k) or None for k in ("steady", "pulses", "interval")),
            )
        by = totals[e.arm]
        by["answers"] += 1
        by["symmetric"] += e.symmetric
        by["tracks"] += e.tracks
        by["kept"] += quiet and e.symmetric
        for key in (
            "quiet1",
            "quiet2",
            "quiet12",
            "min300",
            "min350",
            "usual",
            "steady",
            "continues",
            "tracked",
            "majority",
        ):
            hits = (
                [c.track >= 0 for c in e.calls]
                if key == "majority"
                else [bool(d[key]) for d in data]
            )
            by[key] += sum(hits)
            by[key + "_all"] += all(hits)
            by[key + "_any"] += any(hits)
        pre = sum(a.t < c.t < b.t for c in e.broad)
        between = sum(b.t < c.t < q.t for c in e.broad)
        out.put(
            "floor_cases",
            shared
            + " group sperm symmetric tracks before_B after_B template_after_B "
            + "quiet1 quiet2 quiet12 steady continues majority pulse_track retain audio",
            *e.anchor,
            e.group,
            e.sperm,
            e.symmetric,
            e.tracks,
            pre,
            between,
            e.intervening,
            *(
                sum(r[k] for r in data)
                for k in ["quiet1", "quiet2", "quiet12", "steady", "continues"]
            ),
            sum(c.track >= 0 for c in e.calls),
            sum(bool(labels.get((*e.key, c.track), {}).get("pulses")) for c in e.calls),
            e.symmetric and quiet,
            e.arm == "near" or e.tracks or (e.symmetric and quiet),
        )
    for k in totals["near"]:
        out.put("floor_cadence", "check " + " ".join(ARMS), k, *(totals[arm][k] for arm in ARMS))
