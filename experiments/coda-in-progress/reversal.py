"""Identify reversed arrivals and bound possible two-way reactions without known range."""

from collections import defaultdict
import csv
from itertools import product
from math import acos, cos, degrees, radians, sin, sqrt
from pathlib import Path
import sys
import numpy as np
from archive import files
from pending import MS, write
from pacific import annotate, pairs, bridges, SPEEDS
from pacific_sound import hardware

MODELS = {
    "base": (0.05, 1, 0.03, 5),
    "fine": (0.02, 1, 0.03, 5),
    "coarse": (0.1, 1, 0.03, 5),
    "wide": (0.1, 2, 0.10, 15),
    "loose": (0.25, 2, 0.10, 15),
}
VERTEX = {"2017-07-19": ((3, 2, 4), (1, 5, 0)), "2017-09-18": ((1, 3, 0), (4, 2, 5))}


def load(path):
    with path.open(newline="") as src:
        return list(csv.DictReader(src, delimiter="\t"))


def observations(root, out):
    ps = [p for p in pairs(annotate()[0]) if p.main or p.loud]
    runs = {x.line: x for p in ps for x in (p.c, p.b)}
    settings = hardware(next(p for p in files(root, "HICEAS") if p.stem == "survey"), runs.values())
    seen = {}
    pulses = {}
    for name in ("pacific", "rival"):
        good = {
            (int(r["line"]), r["set"], r["band"])
            for r in load(out / (name + "_rows.tsv"))
            if int(r["passing"])
        }
        for r in load(out / (name + "_pulses.tsv")):
            i, j = int(r["line"]), int(r["mark"])
            h, b = r["set"], r["band"]
            if r["status"] != "hit" or (i, h, b) not in good:
                continue
            key = (i, j, name, b)
            x = runs[i]
            w = settings[x.name]
            ref, m1, m2 = w.setup(h)
            origin = x.marks[j - 1] / MS
            fitted = x.delay + float(r["delay_error"])
            stamp = origin + float(r["peak_minus_mark"]) + fitted * w.scale(ref, w.a)
            # Absolute clock at 500 kHz, lags at 100 kHz.
            rounded = round(stamp * 500)
            assert abs(rounded / 500 - stamp) < 1.0e-6
            channel = seen.setdefault(key, {})
            for sensor, d in zip((ref, m1, m2), (0, float(r["lagA"]), float(r["lagB"]))):
                channel[sensor] = rounded + round(d * 500)
    for k, data in seen.items():
        if len(data) == 6:
            pulses[k] = np.array([data[i] for i in range(6)], dtype=np.int64)
    return ps, runs, settings, pulses


def axis(pos, times, vertex):
    a, f, n = vertex
    return (
        abs(pos[f] - pos[a]),
        abs(pos[n] - pos[a]),
        (times[f] - times[a]) / 500,
        (times[n] - times[a]) / 500,
    )


def radial(length, short, delay, local, params):
    margin, long_err, short_err, tilt = params
    L = (length - long_err, length + long_err)
    B = (short - short_err, short + short_err)
    width = 2 * sin(radians(tilt) / 2)
    num = 0.0
    for size, lag in [(L, delay), (B, local)]:
        least = max(abs(lag) - margin, 0) * min(SPEEDS) / 1000
        if least > size[1]:
            return None
        big = (abs(lag) + margin) * max(SPEEDS) / 1000
        num += max(0.0, (size[0] ** 2 - big**2) / (2 * size[0]))
    den = width + max(
        c / 1000 * ((delay + margin) / d + (local + margin) / b)
        for c, d, b in product(SPEEDS, L, B)
    )
    if den < 0 or (num > 0 and den == 0):
        return None
    low = max(-1.0, min(-c * (delay + margin) / (1000 * d) for c, d in product(SPEEDS, L)))
    high = min(1.0, width + max(c * (local + margin) / (1000 * b) for c, b in product(SPEEDS, B)))
    if low > high:
        return None
    return (num / den if den > 0 else 0.0), acos(high), acos(low)


def proof(x, y, params):
    # x is the cue. y is the proposed reaction, hence its range is needed.
    if x is None or y is None:
        return None, None
    theta = max(0.0, x[1] - y[2] - radians(params[3]), y[1] - x[2] - radians(params[3]))
    return degrees(theta), y[0] * (1 - cos(theta))


def compatible(pos, stamps, vertices, params):
    limits = [-1.0, 1.0]
    e = params[0]
    for a, f, n in vertices:
        for i in (f, n):
            diff = (stamps[i] - stamps[a]) / 500
            z = sorted(-1.538 * (diff + s * e) / (pos[i] - pos[a]) for s in (-1, 1))
            limits[0] = max(limits[0], z[0])
            limits[1] = min(limits[1], z[1])
    if limits[0] > limits[1]:
        return False, False
    point = 10000.0
    angle = sum(limits) / 2
    distance = [sqrt(point**2 + (v - pos[0]) ** 2 - 2 * (v - pos[0]) * angle * point) for v in pos]
    successful = all(
        abs((distance[i] - distance[a]) / 1.538 - (stamps[i] - stamps[a]) / 500) <= e
        for a, f, n in vertices
        for i in (f, n)
    )
    return True, successful


def budget(signed, err=5, ear=20, loss=0):
    t = max(signed / 0.9999, signed / 1.0001) + 2 * err
    need = min(loss - (c * t + 12 * abs(t)) / 1000 for c in SPEEDS)
    upper = max((c * t + 12 * abs(t) + 1000 * (ear - loss)) / (c - 15) for c in SPEEDS)
    return upper, max(need, 0.0)


def tolerance(minimum):
    return max(0.0, (-20000 / (min(SPEEDS) - 12) - max(minimum / 0.9999, minimum / 1.0001)) / 2)


def frames(ps, times):
    for p in ps:
        for r, q, k, j, u, g in bridges(p):
            first = (r.line, k)
            middle = (q.line, j)
            following = (r.line, k + 1)

            def available(name, band):
                return all((*pt, name, band) in times for pt in (first, middle, following))

            if not available("rival", "main"):
                continue
            base = dict(
                field=r.field,
                recipient=r.line,
                cue=q.line,
                k=k,
                j=j,
                opening=int(q == p.b and j == 1),
                main=int(p.main),
                independent=int(available("pacific", "main")),
                other=int(available("rival", "other")),
                all_methods=int(
                    available("pacific", "main")
                    and available("rival", "other")
                    and available("pacific", "other")
                ),
            )
            yield base, r.name, middle, following


def sites(runs, settings, times, data):
    results = {}
    for (i, j, method, band), stamps in sorted(times.items()):
        if method != "rival" or band != "main":
            continue
        row = runs[i]
        vertices = VERTEX[row.name]
        pos = settings[row.name].pos
        for key, params in MODELS.items():
            plane, point = compatible(pos, stamps, vertices, params)
            fits = [radial(*axis(pos, stamps, tree), params) for tree in vertices]
            results[i, j, key] = (fits, plane, point)
            line = dict(
                line=i,
                mark=j,
                model=key,
                consistent=int(None not in fits),
                plane=int(plane),
                point=int(point),
            )
            for u, fit in enumerate(fits):
                for v, s in enumerate(("radius", "low", "high")):
                    line[s + str(u)] = None if fit is None else fit[0] if not v else degrees(fit[v])
            data["positions"].append(line)
    return results


def row_models(data, base, dt, vertices, a, b, results):
    for name, params in MODELS.items():
        fx, p1, t1 = results[*a, name]
        fy, p2, t2 = results[*b, name]
        line = dict(
            **base,
            model=name,
            consistent=int(None not in (*fx, *fy)),
            plane=int(p1 and p2),
            point=int(t1 and t2),
        )
        ceilings = [budget(min(dt))[0]]
        needs = [budget(min(dt))[1]]
        for k, (vertex, u, v) in enumerate(zip(vertices, fx, fy, strict=True)):
            angle, excess = proof(u, v, params)
            limit, need = budget(dt[vertex[0]], loss=excess) if excess is not None else (None, None)
            line["angle" + str(k)] = angle
            line["extra" + str(k)] = excess
            line["bound" + str(k)] = limit
            ceilings.append(limit)
            needs.append(need)
        line["cap_ms"] = min(ceilings) if line["consistent"] else None
        line["requires_m"] = max(needs) if line["consistent"] else None
        data["geometry"].append(line)


def run(root, out):
    ps, runs, settings, times = observations(root, out)
    result = defaultdict(list)
    positions = sites(runs, settings, times, result)
    for info, name, mid, nxt in frames(ps, times):
        earlier = times[*mid, "rival", "main"]
        later = times[*nxt, "rival", "main"]
        gaps = (later - earlier) / 500
        reverse = int(min(gaps) < 0 < max(gaps))
        details = dict(**info, reverses=reverse)
        result["sensors"].append(
            dict(
                **details,
                **{f"g{i}": g for i, g in enumerate(gaps)},
                shortest=min(gaps),
                longest=max(gaps),
            )
        )
        for direction, a, b, dt in [("forward", mid, nxt, gaps), ("reverse", nxt, mid, -gaps)]:
            row = dict(**details, direction=direction)
            for err in (0.5, 2, 5, 10):
                answer = dict(
                    **row,
                    error=err,
                    required_m=budget(min(dt), err)[1],
                    max_error_20=tolerance(min(dt)),
                )
                for allowance in (0, 10, 20):
                    answer["bound_" + str(allowance)] = budget(min(dt), err, allowance)[0]
                result["limits"].append(answer)
            row_models(result, row, dt, VERTEX[name], a, b, positions)
    for mode, cases in [("time", [x for x in result["limits"] if x["error"] == 5])] + [
        (key, [x for x in result["geometry"] if x["model"] == key]) for key in MODELS
    ]:
        for label in ("all", "independent", "other", "all_methods", "opening", "main"):
            for decline in (0, 50, 100):
                chosen = [
                    (x, y)
                    for x, y in zip(cases[::2], cases[1::2])
                    if label == "all" or (x[label] and (label != "main" or x["opening"]))
                ]
                usable = [(x, y) for x, y in chosen if x.get("consistent", True)]
                col = "bound_20" if mode == "time" else "cap_ms"
                result["counts"].append(
                    dict(
                        model=mode,
                        screen=label,
                        latency=decline,
                        decisions=len(chosen),
                        consistent=len(usable),
                        plane=sum(x["plane"] for x, y in usable) if mode != "time" else None,
                        point=sum(x["point"] for x, y in usable) if mode != "time" else None,
                        reverses=sum(x["reverses"] for x, y in usable),
                        forward=sum(x[col] < decline for x, y in usable),
                        reverse=sum(y[col] < decline for x, y in usable),
                        either=sum(min(x[col], y[col]) < decline for x, y in usable),
                        both=sum(max(x[col], y[col]) < decline for x, y in usable),
                    )
                )
    for key, values in result.items():
        write(out, "reversal_" + key, values)


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
