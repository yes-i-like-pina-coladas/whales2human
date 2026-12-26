"""What joint starts at two receivers can say about the emission gap."""

from itertools import combinations, product
from math import dist, hypot, sqrt
from statistics import median

import numpy as np
from scipy.io import loadmat

import depth_gap
import photo_clock
import wearer_geometry
from detections import OTHERS
from quality import links
from records import MS, S
from second_view import delays

SPEEDS = (1450, 1500, 1550)
LINES = (
    (388, 389, 394),
    (1152, 1153, 1156),
    (1785, 1786, 1791),
    (2171, 2172, 2176),
    (2182, 2183, 2185),
)
PAIRED = {
    "S01": {2171: (2493, 2494, 2498), 2182: (2504, 2505, 2507)},
    "S19A": {2182: (2469, 2470, 2472)},
}


def overlap(a, b, gap):
    """Time shared by [0,a] and [gap,gap+b]."""
    return max(0.0, min(a, b + gap) - max(0.0, gap))


def near_listener(out, rows):
    for line, second, _ in LINES:
        a, b = rows[line], rows[second]
        g = (b.t - a.t) / S
        for v, e in product(SPEEDS, [0, 5, 10, 20]):
            shift = 2 * e / v
            shorter = min(overlap(a.duration / S, b.duration / S, g + d) for d in (-shift, shift))
            out.put(
                "joint_arrivals",
                "line g_ms speed ear_m worst_ms min_shared_ms under_150 shared100 ear_limit_m range_limit_m",
                line,
                1000 * g,
                v,
                e,
                1000 * (g + shift),
                1000 * shorter,
                g + shift < 0.15,
                shorter >= 0.1,
                (0.15 - g) * v / 2,
                (0.15 - g) * v,
            )


def depths(out, tag, cue, source, line, tag_paths):
    raw = tag_paths[tag]
    p = raw["p"].astype(float).ravel()
    f = int(raw["fs"].item())
    assert f == 10
    k = cue * f // S
    before = p[k - f + 1 : k + 1]
    near = p[k - 10 * f : k + 10 * f + 1]

    def usable(x):
        return x[np.isfinite(x) & (x >= -5) & (x <= 1300)]

    a, b = usable(before), usable(near)
    assert len(a) > 0
    values = float(a.mean()), float(np.median(a))
    out.put(
        "joint_depth",
        "source line tag time_s n1 mean median n_context range_low range_high",
        source,
        line,
        tag,
        cue / S,
        len(a),
        *values,
        len(b),
        float(b.min()),
        float(b.max()),
    )
    return tuple(max(0.0, x) for x in values)


def interval(H, dz, r, d, v):
    """The allowed second-minus-first clock offset given a known range at a."""
    return d - (hypot(H + r, dz) - r) / v, d - (hypot(H - r, dz) - r) / v


def intersect(records):
    a, b = zip(*records)
    return max(a), min(b)


def midpoint(x):
    return sum(x) / 2 if x[0] <= x[1] else None


def target(H, dz, r, d, offset, v, side):
    rb = r + (d - offset) * v
    x = (r * r + H * H + dz * dz - rb * rb) / (2 * H)
    assert abs(x) <= r + 1e-6 and rb >= 0
    return (x, side * sqrt(max(0.0, r * r - x * x)), 0.0)


def sketch(H, dz, g, v, d, ear, desired):
    difference = v * (desired - g)
    radii = (30.0 + max(0.0, difference), 30.0 + max(0.0, -difference), ear)
    allow = intersect([interval(H, dz, r, delay, v) for r, delay in zip(radii, d)])
    return radii, allow


def check(H, dz, v, d, radii, offset, first, desired):
    """Rebuild the two arrival clocks from points and source times."""
    source = [
        target(H, dz, r, delay, offset, v, sign) for r, delay, sign in zip(radii, d, (1, -1, 1))
    ]
    times = [t - r / v for t, r in zip(first, radii)]
    assert abs(times[1] - times[0] - desired) < 1e-9
    errors = []
    for z, emit, recorded, lag in zip(source, times, first, d):
        errors.extend(
            [
                emit + dist(z, (0, 0, 0)) / v - recorded,
                emit + dist(z, (H, 0, dz)) / v + offset - (recorded + lag),
            ]
        )
    error = max(map(abs, errors))
    assert error < 1e-6
    apart = min(dist(a, b) for a, b in combinations(source, 2))
    return times, source, apart, error


def examples(out, source, pairs):
    for mode, v, H, e, stat in product(
        ("first", "center"), SPEEDS, (20, 50, 100, 200), (5, 10), (0, 1)
    ):
        if stat and (v, H, e) != (1500, 50, 5):
            continue
        tag = "median" if stat else "mean"
        prefix = (source, mode, v, H, e, tag)
        key = "source mode speed H_m C_range_m depth"
        windows = []
        for line, (a, b, depths1, depths2) in pairs.items():
            first = tuple((x.t - a[0].t) / S for x in a)
            d = tuple(
                (y.t - x.t) / S if mode == "first" else median(delays(x, y)) / S
                for x, y in zip(a, b)
            )
            dz = depths2[stat] - depths1[stat]
            for label, desired in [
                ("together", 0.0),
                ("later", 0.25),
                ("earlier", -0.25),
                ("stagger", a[0].duration / S + 0.25),
            ]:
                radii, allowed = sketch(H, dz, first[1], v, d, e, desired)
                windows.append((line, label, first, d, dz, radii, allowed, desired))
        common = intersect([r[-2] for r in windows])
        choice = midpoint(common)
        out.put(
            "joint_clocks",
            key + " snapshots worlds feasible common lower_s upper_s midpoint_s",
            *prefix,
            len(pairs),
            len(windows),
            sum(w[-2][0] <= w[-2][1] for w in windows),
            choice is not None,
            *common,
            choice,
        )
        for line, label, first, d, dz, radii, allowed, desired in windows:
            picked = choice if choice is not None else midpoint(allowed)
            out.put(
                "joint_gaps",
                key
                + " line version first_ms second_ms source_ms range_A_m range_B_m dz_m low_s high_s feasible common",
                *prefix,
                line,
                label,
                first[1] * 1000,
                (first[1] + d[1] - d[0]) * 1000,
                desired * 1000,
                *radii[:2],
                dz,
                *allowed,
                picked is not None,
                choice is not None,
            )
            if picked is not None:
                times, src, apart, error = check(H, dz, v, d, radii, picked, first, desired)
                out.put(
                    "joint_locations",
                    key
                    + " line version offset_s closest_m max_error_us "
                    + "A_time A_x A_y B_time B_x B_y C_time C_x C_y",
                    *prefix,
                    line,
                    label,
                    picked,
                    apart,
                    error * 1e6,
                    *(x for t, z in zip(times, src) for x in (t, z[0], z[1])),
                )


def analyze(out, p, other, paths, photographs):
    photo_clock.align(out, photographs, paths)
    raw = {
        x.name[5:9]: loadmat(x, variable_names=["p", "fs"])
        for x in paths
        if x.name[5:9].startswith("090")
    }
    entries = {x.line: x for y in p.tags.values() for x in y.calls}
    near_listener(out, entries)
    for source, cases in PAIRED.items():
        pairs = {}
        bank = other if source == "S01" else p.tags
        alt = {x.line: x for x in bank["090b"].calls}
        for line, second in cases.items():
            a = tuple(entries[x] for x in next(t for t in LINES if line == t[0]))
            if source == "S01":
                assert all(links(p.tags, other, x) == "agrees" for x in a)
                a = tuple(bank["090a"].segment(x.t - 2 * MS, x.t + 2 * MS)[0] for x in a)
            b = tuple(alt[x] for x in second)
            for x, y in zip(a, b, strict=True):
                assert x.full and y.full and x.n == y.n
                d = delays(x, y)
                spread = [abs(t - median(d)) for t in d]
                assert (
                    max(spread) <= 15 * MS and sum(z * 5 <= 3 * MS for z in spread) * 5 >= 4 * x.n
                )
                out.put(
                    "joint_delays",
                    "source line a_line b_line clicks first_s median_s largest_deviation_ms",
                    source,
                    line,
                    x.line,
                    y.line,
                    x.n,
                    d[0] / S,
                    median(d) / S,
                    max(spread) / MS,
                )
            first = depths(out, "090a", a[0].t, source, line, raw)
            next_depth = depths(out, "090b", b[0].t, source, line, raw)
            depths(out, "090c", a[0].t + S * OTHERS["090a"]["090c"], source, line, raw)
            pairs[line] = (a, b, first, next_depth)
        photo_clock.contested(out, source, pairs, bank)
        examples(out, source, pairs)
        wearer_geometry.analyze(out, source, pairs, raw)
        depth_gap.analyze(out, source, pairs, raw)
