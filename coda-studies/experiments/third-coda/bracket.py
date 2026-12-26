"""Can pulse spacing recognize an initiator as the wearer between flanking calls?"""

from collections import Counter, defaultdict
from dataclasses import dataclass
from decimal import Decimal
from functools import lru_cache
from itertools import pairwise, product
from statistics import median

import soundfile as sf

import stereo
from records import GROUP, MS, PRIMARY, S, rows
from reports import avg
from windows import copy_or_share

SELECTED = {"061", "085", "090"}
TOL = (50, 100, 200, 400)  # microseconds
TARGETS = {388, 1152, 421, 752, 962, 1785, 2171, 2182}


def pulse_series(table):
    # Microseconds. Use the actual reconstructed clicks only when scoring.
    return {
        i: [
            Decimal(row[f"IPI{j}"] or 0) * 1000
            for j in range(1, 1 + min(40, int(float(row["nClicks"]))))
        ]
        for i, row in enumerate(rows(table), 2)
    }


def indicator(tl, pulses):
    @lru_cache(None)
    def score(x, clean):
        other = []
        if clean:
            other = [
                t
                for y in tl.segment(x.t - tl.longest - 10 * MS, x.end + 10 * MS)
                if y != x
                for t in y.clicks
            ]
        good = [
            p
            for p, t in zip(pulses[x.line], x.clicks)
            if 1000 <= p <= 10000 and not any(abs(t - z) <= 10 * MS for z in other)
        ]
        if len(good) >= 3:
            return median(good)

    return score


def valid(tl, x, wear):
    on, off = wear
    return (
        x.full
        and x.n <= 20
        and min(x.gaps) >= 15 * MS
        and x.focal is not None
        and not tl.tied(x)
        and on <= x.t
        and x.end <= off
    )


def conflict(tl, x):
    return any(
        y != x and copy_or_share(x, y)
        for y in tl.segment(
            min(x.t - tl.longest - 2 * MS, x.t - 2 * S), max(x.end + 2 * MS, x.t + 2 * S)
        )
    )


def flank(tl, a, b):
    # Hide BOTH test labels. Even the lag to the most recent wearer
    # must ignore candidate A. Check quality only after taking x and y.
    ia = tl.pos[a.line]
    ib = tl.pos[b.line]
    x = next((x for x in reversed(tl.calls[:ia]) if x.t < a.t and x.focal), None)
    y = next((y for y in tl.calls[ib + 1 :] if y.t > b.t and y.focal), None)
    return x, y


def truth(a, b):
    return ("both" if b.focal else "A") if a.focal else ("B" if b.focal else "none")


def distance(u, a, b):
    return max(abs(u - a), abs(u - b))


def compatible(da, db, tol):
    if da <= tol:
        return "ambiguous" if db <= tol else "A"
    return "B" if db <= tol else "none"


@dataclass
class Entry:
    tag: str
    i: int
    near: bool
    marked: str
    strict: bool
    horizon: int
    status: str
    da: Decimal | None = None
    db: Decimal | None = None

    @property
    def group(self):
        return GROUP[self.tag]


def assess(tl, wear, a, b, x, y, ipi, clean):
    def record(status, strict=False, horizon=0, da=None, db=None):
        return Entry(
            a.tag, a.line, b.t - a.t < 150 * MS, truth(a, b), strict, horizon, status, da, db
        )

    if x is None or y is None:
        return record("absent")
    span = tl.calls[tl.pos[x.line] : tl.pos[y.line] + 1]
    if any(v.scene != a.scene for v in span):
        return record("scene")
    if not valid(tl, x, wear) or not valid(tl, y, wear) or x.end >= a.t:
        return record("flank")
    lag = max(a.t - x.t, y.t - b.t)
    strict = a.scene[1] != "sw061b00" and not any(conflict(tl, v) for v in (a, b, x, y))
    if lag > 20 * S:
        return record("outside", strict)
    horizon = 10 if lag <= 10 * S else 20
    u, v, left, right = (ipi(z, clean) for z in (a, b, x, y))
    if None in (u, v, left, right):
        return record("missing", strict, horizon)
    da, db = distance(u, left, right), distance(v, left, right)
    return record("measured" if abs(left - right) <= 100 else "disagree", strict, horizon, da, db)


def angles(files, tl):
    output = {}
    for x, path in files.items():
        others = [
            t
            for y in tl.segment(x.t - tl.longest - 3 * MS, x.end + 3 * MS)
            if y != x
            for t in y.clicks
        ]
        data = sf.read(path, always_2d=True)[0]
        output[x] = [
            stereo.center(stereo.listen(data, x, others, alternative=alt)) for alt in (False, True)
        ]
    return output


def bearing_pairs(out, pairs, ipi, lag):
    for clean, alt, quick in product([0, 1], repeat=3):
        total = usable = far = similar = far_similar = 0
        for a, b in pairs:
            if a not in lag or b not in lag or (quick and b.t - a.t >= 150 * MS):
                continue
            total += 1
            u, v = ipi(a, clean), ipi(b, clean)
            x, y = lag[a][alt], lag[b][alt]
            if None in (x, y, u, v):
                continue
            diff = float(abs(x - y))
            close = abs(u - v) <= 100
            usable += 1
            far += diff > 4
            similar += close
            far_similar += close and diff > 4
            if not quick:
                out.put(
                    "bracket_stereo_pairs",
                    "clean alt A B near similar delta_us exceeds",
                    clean,
                    alt,
                    a.line,
                    b.line,
                    b.t - a.t < 150 * MS,
                    close,
                    diff,
                    diff > 4,
                )
        out.put(
            "bracket_stereo",
            "clean alt near_only pairs eligible far similar far_similar",
            clean,
            alt,
            quick,
            total,
            usable,
            far,
            similar,
            far_similar,
        )


def weighted(values):
    dates = defaultdict(list)
    groups = defaultdict(list)
    for z, score in values:
        dates[z.tag].append(score)
        groups[z.group].append(score)
    by_day = [avg(rows) for rows in dates.values()]
    by_group = [avg(rows) for rows in groups.values()]
    worst = min((avg(by_group[:i] + by_group[i + 1 :]) for i in range(len(by_group))), default=None)
    return len(dates), avg(by_day), len(groups), avg(by_group), worst


def summary(out, entries, clean):
    for panel, strict, horizon, quick, tol in product(
        ["comparison", "examples", "without_061", "all"], [0, 1], [10, 20], [0, 1], TOL
    ):
        subset = [
            z
            for z in entries
            if (not quick or z.near)
            and (
                panel == "all"
                or (panel == "comparison" and z.group not in SELECTED)
                or (panel == "examples" and z.group in SELECTED)
                or (panel == "without_061" and z.group != "061")
            )
            and (not strict or z.strict)
        ]
        for kind in ("wearer", "neither"):
            data = [
                z
                for z in subset
                if (z.marked in {"A", "B"} if kind == "wearer" else z.marked == "none")
            ]
            with_anchors = [z for z in data if 0 < z.horizon <= horizon]
            scored = [z for z in with_anchors if z.status == "measured"]
            tally = Counter()
            forced = []
            matches = []
            for z in scored:
                guess = compatible(z.da, z.db, tol)
                correct = guess == z.marked
                tally[guess] += 1
                tally["correct"] += correct
                tally["wrong_one"] += int(not correct and guess in {"A", "B"})
                matches.append((z, correct))
                if kind == "wearer":
                    right, left = (z.da, z.db) if z.marked == "A" else (z.db, z.da)
                    forced.append((z, float(right < left) if right != left else 0.5))
            out.put(
                "bracket_counts",
                "panel clean strict horizon near_only tolerance_us class "
                "n anchored measured unavailable unique_wrong ambiguous neither compatible "
                "correct dates by_date groups by_group worst_deletion forced_by_date forced_by_group",
                panel,
                clean,
                strict,
                horizon,
                quick,
                tol,
                kind,
                len(data),
                len(with_anchors),
                len(scored),
                len(data) - len(scored),
                tally["wrong_one"],
                tally["ambiguous"],
                tally["none"],
                len(scored) - tally["none"],
                tally["correct"],
                *weighted(matches),
                weighted(forced)[1],
                weighted(forced)[3],
            )


def analyze(out, p, table, paths):
    pulses = pulse_series(table)
    entries = defaultdict(list)
    for tag in PRIMARY:
        tl = p.tags[tag]
        wear = p.wear[tag]
        ipi = indicator(tl, pulses)
        reasons = Counter()
        pairs = []
        for a, b in pairwise(tl.calls):
            if a.scene != b.scene or a.t >= b.t or min(a.end, b.end) - b.t < 100 * MS:
                continue
            if not (valid(tl, a, wear) and valid(tl, b, wear)):
                reasons["individual"] += 1
                continue
            flag = copy_or_share(a, b)
            if flag:
                reasons[flag] += 1
                continue
            pairs.append((a, b))
            reasons[truth(a, b)] += 1
            x, y = flank(tl, a, b)
            for clean in (0, 1):
                z = assess(tl, wear, a, b, x, y, ipi, clean)
                entries[clean].append(z)
                out.put(
                    "bracket_pairs",
                    "tag A B x y target clean marked near strict horizon "
                    "status A_us B_us predicted_100",
                    tag,
                    a.line,
                    b.line,
                    x.line if x else None,
                    y.line if y else None,
                    a.line in TARGETS,
                    clean,
                    z.marked,
                    z.near,
                    z.strict,
                    z.horizon,
                    z.status,
                    z.da,
                    z.db,
                    compatible(z.da, z.db, 100) if z.status == "measured" else None,
                )
        out.put(
            "bracket_flow",
            "tag initial quality copy shared two A B neither",
            tag,
            sum(reasons.values()),
            *(reasons[k] for k in ("individual", "copy", "shared", "both", "A", "B", "none")),
        )
        if tag == "061b":
            files, _ = stereo.clip_map(tl, paths, table)
            bearing_pairs(out, pairs, ipi, angles(files, tl))
    for clean in (0, 1):
        summary(out, entries[clean], clean)
