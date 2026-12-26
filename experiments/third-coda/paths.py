"""Arrival geometry at an apparent return group. Group centers are not individuals."""

from collections import defaultdict
from datetime import datetime
from itertools import combinations
from math import acos, cos, degrees, inf, isfinite, pi, radians, sin

import numpy as np

from records import MS, S, instrument, reference, rows


def membership(arrays, out):
    info = {int(r["row_idx"]): r for r in rows(reference("hawaii-within-group-ipis.csv"))}
    raw = defaultdict(list)
    for i, r in enumerate(rows(reference("far-groups-codas.csv"))):
        raw[
            round(float(r["start"]) * 1e6), int(r["clicks"]), round(float(r["delay_ms"]) * 1000)
        ].append(i)
    for n, (measures, selected) in arrays.items():

        def index(x):
            if x:
                hits = raw.get((round(x.t * 1e6 / S), x.n, round(measures[x][0] * 1e3)), [])
                if len(hits) == 1:
                    return hits[0]

        for j, (a, b, prior, c, k, status) in enumerate(selected, 1):
            ref = [index(x) for x in [a, b, prior, c]]
            group = [info[r]["group"] if r in info else None for r in ref]

            def agree(i, h):
                return group[i] == group[h] if group[i] and group[h] else None

            available = all(r in info and int(info[r]["reliable"]) for r in ref)
            separated = None
            if available:
                ipi = [float(info[r]["ipi_34_ms"]) for r in ref]
                separated = abs(ipi[2] - ipi[3]) <= 0.20 + 1e-12 and all(
                    abs(x - y) >= 0.25 - 1e-12
                    for x, y in combinations([ipi[i] for i in [0, 1, 3]], 2)
                )
            fit = all(group[i] for i in (0, 1, 3)) and len({group[i] for i in (0, 1, 3)}) == 3
            out.put(
                "group_paths",
                "min_n case class status mapped_calls assigned_groups prior_same_return AB_same_group three_groups reliable_IPIs consistent_IPIs",
                n,
                j,
                k,
                status,
                sum(z is not None for z in ref),
                sum(z is not None for z in group),
                agree(2, 3),
                agree(0, 1),
                fit,
                available,
                separated,
            )
            if fit or (n == 3 and k == "near" and c):
                yield (n, j, k, a, b, c, group[0], group[1], group[3])


def summarize(out, arrays):
    for case, (_, a, b, c) in targets(arrays):
        limits = thresholds(a, b, c, arrays[3][0])
        out.put(
            "radii",
            "case reply_lag_s A_angle_deg B_angle_deg nominal_km allow250us_km finite40_km broad_grid_km",
            case,
            (c.t - a.t) / S,
            *limits,
        )
    records = list(membership(arrays, out))
    candidates = [case for case in records if None not in case[-3:] and len(set(case[-3:])) == 3]
    if not candidates:
        return
    for n, j, k, a, b, c, *_ in candidates:
        if n == 3 and k == "near":
            joint_limits(out, arrays[3][0], j, a, b, c)
    method = instrument("far_groups")
    ship = method.Array(np.loadtxt(reference("far-groups-ship.csv"), delimiter=",", skiprows=1).T)
    calls = method.read_calls(reference("far-groups-codas.csv"), ship)
    for he, swim in ((3.0, 0.7), (5.0, 1.2)):
        draws = method.positions(calls, ship, he, swim)
        for n, j, k, a, b, c, ga, gb, gc in records:
            if n == 3 and k == "near":
                series = method.travel(draws, ship, a.t / S / 60)[0]
                ray_audit(out, arrays[3][0], j, he, a, b, c, series, ga, gb, gc)
        for n, j, k, a, b, c, ga, gb, gc in candidates:
            reach, _, lags = method.travel(draws, ship, a.t / S / 60)
            ta = lags[ga, gc]
            tb = lags[gb, gc] + (b.t - a.t) / S
            tc = (c.t - a.t) / S
            margin = tc - np.maximum(ta, tb)
            finished = tc >= np.maximum(ta + a.duration / S, tb + b.duration / S)
            gap = tb - ta
            overlap = np.minimum(ta + a.duration / S, tb + b.duration / S) - np.maximum(ta, tb)
            near = (abs(gap) < 0.15) & (overlap >= 0.10)
            emission = (b.t - a.t) / S + (reach[ga] - reach[gb]) / method.SOUND
            shared = np.minimum(a.duration / S, b.duration / S + emission) - np.maximum(0, emission)
            together = (abs(emission) < 0.15) & (shared >= 0.10)
            limits = thresholds(a, b, c, arrays[n][0])
            regions = {
                "both": slice(None),
                "first": slice(None, len(draws) // 2),
                "second": slice(len(draws) // 2, None),
            }
            for chain, sub in regions.items():
                out.put(
                    "range_check",
                    "min_n case class heading_noise swim chain draws R_q025 R_median R_q975 P_radius P_allow250us P_broad emit_q025 emit_median emit_q975 P_joint_emission P_emit_in_time early_count joint_in_time",
                    n,
                    j,
                    k,
                    he,
                    swim,
                    chain,
                    len(draws[sub]),
                    *np.percentile(reach[gc][sub], [2.5, 50, 97.5]),
                    *(np.mean(reach[gc][sub] <= lim) for lim in [limits[2], limits[3], limits[5]]),
                    *np.percentile(emission[sub], [2.5, 50, 97.5]),
                    np.mean(together[sub]),
                    np.mean(together[sub] & (margin[sub] >= 0)),
                    int(sum(margin[sub] >= 0)),
                    int(sum(near[sub] & (margin[sub] >= 0))),
                )
            out.put(
                "propagation",
                "min_n case class heading_noise swim draws observed_gap_ms gap_q025 gap_median gap_q975 slack_q025 slack_median slack_q975 P_starts P_near P_near_starts P_near_ends",
                n,
                j,
                k,
                he,
                swim,
                len(draws),
                (b.t - a.t) / MS,
                *np.percentile(gap, [2.5, 50, 97.5]),
                *np.percentile(margin, [2.5, 50, 97.5]),
                np.mean(margin >= 0),
                np.mean(near),
                np.mean(near & (margin >= 0)),
                np.mean(near & finished),
            )


def schedule():
    """#1090 clock uses file order in 60 second units, discarding filename milliseconds."""
    names = []
    for row in reference("far-groups.sha256").read_text().splitlines():
        if row:
            sha, name, day = row.split(maxsplit=2)
            if day == "19 July":
                names.append((name, sha))
    names.sort()
    assert len(names) == 399
    start = datetime.strptime("_".join(names[0][0].split("_")[-3:-1]), "%Y%m%d_%H%M%S")
    base = int((start - datetime(2017, 7, 19)).total_seconds())
    return [(base + 60 * i, name, digest) for i, (name, digest) in enumerate(names)]


def targets(arrays):
    return [
        (i, [prior, a, b, c])
        for i, (a, b, prior, c, k, status) in enumerate(arrays[3][1], 1)
        if k == "near" and c
    ]


def needed(arrays):
    return [
        (t, name, digest)
        for t, name, digest in schedule()
        if any(t <= z / S < t + 60 for _, xs in targets(arrays) for x in xs for z in x.clicks)
    ]


def angle(x, y, err, speed):
    def axis(z):
        return acos(min(1, max(-1, -z * speed / 36.56)))

    u, v = sorted((x, y))
    return max(0, axis(v - err) - axis(u + err))


def radius(theta, time, speed, r=inf):
    excess = speed * time
    if isfinite(r):
        return excess * (excess + 2 * r) / (2 * (excess + r * (1 - cos(theta))))
    if cos(theta) == 1:
        return inf
    return excess / (1 - cos(theta))


def thresholds(a, b, c, measures):
    dc = measures[c][0]

    def bound(speed=1.538, err=0, slack=0, max_range=inf):
        return min(
            radius(angle(measures[t][0], dc, err, speed), (c.t - t.t) / S + slack, speed, max_range)
            for t in (a, b)
        )

    return (
        degrees(angle(measures[a][0], dc, 0, 1.538)),
        degrees(angle(measures[b][0], dc, 0, 1.538)),
        bound(),
        bound(err=0.25),
        bound(err=0.25, max_range=40),
        max(bound(v, 0.25, 0.10) for v in [1.48, 1.5, 1.52, 1.538, 1.56]),
    )


def joint_bound(alpha_lo, alpha_hi, beta_hi, t, c, dt=0.0, width=0.15):
    """Necessary upper bound in km on min(range A, range C). See direction.md."""
    if alpha_lo <= beta_hi:
        return inf
    k = max(1, 2 * sin(alpha_hi / 2)) + max(1, 2 * sin(beta_hi / 2))
    return c * (max(t + width, 3 * width - t) + dt) * k / (2 * (cos(beta_hi) - cos(alpha_lo)))


def joint_limits(out, measures, index, a, b, c):
    x, y, z = [measures[row][0] for row in [a, b, c]]
    gap = (b.t - a.t) / S
    for noise, delta, angle_error in [(0, 0, 0), (0.25, 0.001, 0), (0.25, 0.001, 5)]:
        bounds = []
        for speed in [1.538] if noise == 0 else [1.48, 1.50, 1.52, 1.538, 1.56]:
            extra = radians(angle_error * 2)
            low = max(0, angle(x, z, noise, speed) - extra)
            high = min(pi, angle(x, z, -noise, speed) + extra)
            other = min(pi, angle(y, z, -noise, speed) + extra)
            bounds.append(joint_bound(low, high, other, gap, speed, delta))
        q = max(bounds)
        out.put(
            "double_coincidence",
            "case delay_error_ms time_error_s ray_error_deg speed_grid max_min_range_km",
            index,
            noise,
            delta,
            angle_error,
            len(bounds),
            q if isfinite(q) else None,
        )


def excess(x, z, theta):
    # Stable cosine-rule distance in km.
    return np.sqrt((x - z) ** 2 + 4 * x * z * sin(theta / 2) ** 2) + z - x


def ray_audit(out, delays, j, he, a, b, c, series, ga, gb, gc):
    for km in (0, 2, 5):
        scenarios = []
        if all([ga, gb, gc]):
            z = np.maximum(0, series[gc] - km)
            for speed in [1.538] if km == 0 else [1.48, 1.50, 1.52, 1.538, 1.56]:
                worst = np.maximum.reduce(
                    [
                        excess(
                            series[who] + km,
                            z,
                            angle(delays[x][0], delays[c][0], 0.25 if km else 0, speed),
                        )
                        / speed
                        - (c.t - x.t) / S
                        - (0.10 if km else 0)
                        for x, who in [(a, ga), (b, gb)]
                    ]
                )
                scenarios.append(worst)
        for chain, sub in (
            ("both", slice(None)),
            ("first", slice(None, 6399)),
            ("second", slice(6399, None)),
        ):
            values = [None] * 5
            if scenarios:
                errs = np.minimum.reduce(scenarios)[sub]
                values = [len(errs), np.mean(errs <= 0), *np.percentile(errs, [2.5, 50, 97.5])]
            out.put(
                "reach",
                "case heading_noise groups radial_km chain draws compatible excess_q025 excess_median excess_q975",
                j,
                he,
                "-".join(g or "?" for g in [ga, gb, gc]),
                km,
                chain,
                *values,
            )
