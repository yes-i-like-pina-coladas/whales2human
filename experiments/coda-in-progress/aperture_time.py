"""Use full short-baseline spans and bound orientation change from sensor speeds."""

from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import acos, asin, cos, degrees, radians
from pathlib import Path
import sys
import numpy as np

from pacific import SPEEDS, inflate
from pending import write
from reversal import MODELS, radial, budget, compatible, frames, observations, load

POINTS = ((2, 3, 0), (3, 2, 5))


def lower_term(d, x):
    return max(0.0, (d * d - x * x) / (2 * d))


def limits(long, short, t, v, model):
    analytic = radial(long, short, t, v, model)
    if analytic is None:
        return None
    err, dl, db, tilt = model
    alpha = radians(tilt)
    long_lo = long - dl
    near_lo = short - db
    A = lower_term(long_lo, max(SPEEDS) * (abs(t) + err) / 1000)
    B = lower_term(near_lo, max(SPEEDS) * (abs(v) + err) / 1000)
    U = min(-c * (t + err) / 1000 / d for c, d in product(SPEEDS, (long_lo, long + dl)))
    V = max(c * (v + err) / 1000 / d for c, d in product(SPEEDS, (near_lo, short + db)))
    if U > 1 or V < -1:
        return None
    left = max(0.0, acos(min(1.0, V)) - alpha)
    right = acos(max(-1.0, U))
    if left > right:
        return None

    def possible(inverse):
        u = U + A * inverse
        w = V - B * inverse
        if u > 1.0 or w < -1.0:
            return False
        return acos(min(1.0, w)) - acos(max(-1.0, u)) <= alpha

    best = analytic[0]
    if A + B > 0:
        lo, hi = 0.0, 1.0
        while possible(hi):
            hi *= 2
        for _ in range(60):
            mid = (lo + hi) / 2
            if possible(mid):
                lo = mid
            else:
                hi = mid
        best = max(best, 1 / hi)
    return best, left, right


@lru_cache(maxsize=50000)
def site(pos, t, p0, p1, params):
    L = pos[3] - pos[2]
    first = limits(L, pos[2] - pos[0], t, p0, params)
    last = limits(L, pos[5] - pos[3], -t, p1, params)
    if first is None or last is None:
        return None
    low = min(c * (t - params[0]) / 1000 for c in SPEEDS)
    high = max(c * (t + params[0]) / 1000 for c in SPEEDS)
    a = max(first[0], last[0] - high)
    b = max(last[0], first[0] + low)
    q = np.array([p0, 0.0, 0.0, t, 0.0, t + p1]) * 500
    plane, point = compatible(pos, q, POINTS, params)
    return ((a, *first[1:]), (b, *last[1:])), plane, point


def change(g, h, length, params):
    d = 12 * (inflate(abs(g)) + inflate(abs(h))) / 1000
    return min(radians(params[-1]), 2 * asin(min(1, d / (2 * (length - params[1])))))


def bound(x, y, beta):
    theta = max(0.0, x[1] - y[2] - beta, y[1] - x[2] - beta)
    return theta, y[0] * (1 - cos(theta))


def compare(params, dt, site_x, site_y, pos):
    size = pos[3] - pos[2]
    beta = change(dt[2], dt[3], size, params)
    line = dict(turn_deg=degrees(beta))
    ceilings = [budget(min(dt))[0]]
    needs = [budget(min(dt))[1]]
    for i, x, y in zip((2, 3), site_x[0], site_y[0], strict=True):
        theta, diff = bound(x, y, beta)
        value, minimum = budget(dt[i], loss=diff)
        ceilings.append(value)
        needs.append(minimum)
        line.update(
            {f"angle_{i}": degrees(theta), f"r_{i}": y[0], f"loss_{i}": diff, f"limit_{i}": value}
        )
    line.update(
        plane=int(site_x[1] and site_y[1]),
        point=int(site_x[2] and site_y[2]),
        cap=min(ceilings),
        required=max(needs),
    )
    return line


def run(root, out):
    ps, runs, stations, times = observations(root, out)
    readings = defaultdict(dict)
    for r in load(out / "aperture_measurements.tsv"):
        key = r["band"], int(r["frames"]), r["mode"]
        if int(r["usable"]) and int(r["passed"]):
            i, j = int(r["line"]), int(r["mark"])
            readings[key][i, j] = tuple(float(r[z]) for z in ("q", "p0", "p1"))
    totals = []
    details = []
    for (band, framesize, method), rows in sorted(readings.items()):
        for model, params in MODELS.items():
            group = dict(band=band, frames=framesize, search=method, model=model)
            samples = []
            for info, name, mid, nxt in frames(ps, times):
                flag = (info["recipient"], info["k"]) in rows
                if mid not in rows or nxt not in rows:
                    continue
                pos = stations[name].pos
                x, y = [site(pos, *rows[p], params) for p in (mid, nxt)]
                dt = (times[*nxt, "rival", "main"] - times[*mid, "rival", "main"]) / 500
                if x is None or y is None:
                    samples.append(None)
                    continue
                a, b = compare(params, dt, x, y, pos), compare(params, -dt, y, x, pos)
                samples.append((a, b, flag))
                if (
                    min(dt) < 0 < max(dt)
                    or a["cap"] < 0
                    or (band, framesize, method, model) == ("main", 800, "free", "base")
                ):
                    for side, r in (("forward", a), ("reverse", b)):
                        details.append(
                            dict(
                                **group,
                                cue=mid[0],
                                mark=mid[1],
                                recipient=nxt[0],
                                next=nxt[1],
                                previous=int(flag),
                                side=side,
                                **r,
                            )
                        )
            good = [r for r in samples if r is not None]
            for previous in (False, True):
                selected = [(a, b) for a, b, v in good if v or not previous]

                def excluded(y, side):
                    return sum(pair[side]["cap"] < y for pair in selected)

                totals.append(
                    dict(
                        **group,
                        passed=len(rows),
                        pairs=len(samples),
                        consistent=len(good),
                        prior=int(previous),
                        n=len(selected),
                        plane=sum(x["plane"] for x, y in selected),
                        point=sum(x["point"] for x, y in selected),
                        forward=excluded(0, 0),
                        reverse=excluded(0, 1),
                        both=sum(max(x["cap"], y["cap"]) < 0 for x, y in selected),
                        under_50=excluded(50, 0),
                        under_100=excluded(100, 0),
                    )
                )
    write(out, "aperture_counts", totals)
    write(out, "aperture_limits", details)


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
