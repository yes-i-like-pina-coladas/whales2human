"""Recheck sensor clocks, lags and spatial ceilings without importing estimators."""

import math
from decimal import Decimal as D
from itertools import product, permutations
from collections import defaultdict
from pathlib import Path
import sys
import numpy as np
from scipy.signal import butter, sosfiltfilt
from scipy.optimize import brentq
import soundfile as sf

from verify_pacific import rows, load
from verify_pacific_sound import SETS

BUDGETS = {
    "fine": (0.02, 1, 0.03, 5),
    "base": (0.05, 1, 0.03, 5),
    "coarse": (0.1, 1, 0.03, 5),
    "wide": (0.1, 2, 0.10, 15),
    "loose": (0.25, 2, 0.10, 15),
}


def eq(d, k, y, err=3.0e-7):
    assert abs(float(d[k]) - y) < err, (k, d[k], y)


def sensors(base, out):
    groups = rows(base)
    meta = {i: (tag, info) for tag, pool in groups.items() for i, info in pool.items()}
    coords = defaultdict(dict)
    for r in load(out / "rival_pulses.tsv"):
        if r["band"] != "main":
            continue
        i, j = int(r["line"]), int(r["mark"])
        day, (t, d, _, _) = meta[i]
        p, main, extra = SETS[day]
        a, f, b = main
        w, m, n = extra if r["set"] == "spare" else main
        x = (
            t[j - 1]
            + D(r["peak_minus_mark"])
            + (d + D(r["delay_error"])) * (p[w] - p[a]) / (p[f] - p[a])
        )
        samples = round(500 * x)
        for k, lag in [(w, 0), (m, D(r["lagA"])), (n, D(r["lagB"]))]:
            coords[i, j][k] = samples + round(lag * 500)
    return meta, {k: np.array([d[h] for h in range(6)]) for k, d in coords.items()}


def acoustic(root, base, out, meta, stamps):
    minutes = load(base / "hawaii-codas-minutes.csv")
    trials = defaultdict(dict)
    for r in load(out / "aperture_detail.tsv"):
        trials[int(r["line"]), int(r["mark"]), r["band"], int(r["frames"])][
            int(r["source"]), int(r["target"]), r["method"]
        ] = r
    checks = 0
    for (i, j, band, size), tests in trials.items():
        name, (times, *_) = meta[i]
        at = times[j - 1]
        (m,) = [
            r
            for r in minutes
            if r["encounter"] == name
            and D(r["start"]) <= at / 1000 < D(r["start"]) + D(r["seconds"])
        ]
        base_time = round(500000 * D(m["start"]))
        start = round(500 * at) - base_time - 40000
        indices = stamps[i, j] - base_time - start
        path = root / "HICEAS" / (m["file"] + ".flac")
        raw, rate = sf.read(path, start=start, frames=80000)
        assert rate == 500000
        edges = (0.01, 0.06) if band == "main" else (0.02, 0.088)
        filtered = sosfiltfilt(butter(4, edges, btype="bandpass", output="sos"), raw.T)
        for p, q in permutations(range(6), 2):
            lo = indices[p] - size // 2
            hi = lo + size
            span = 800 if p // 3 == q // 3 else 17000
            a = filtered[p, lo:hi]
            b = filtered[q, lo - span : hi + span]
            den = np.sqrt((a @ a) * np.convolve(b * b, np.ones(size), "valid"))
            curve = np.correlate(b, a, "valid") / den
            for label in ("free",) if span == 800 else ("free", "local"):
                mask = abs(np.arange(-span, span + 1) - (indices[q] - indices[p])) <= 125
                top = int(np.argmax(curve if label == "free" else np.where(mask, curve, -100)))
                result = tests[p, q, label]
                eq(result, "score", curve[top])
                eq(result, "delay", (top - span) / 500)
                checks += 1
    print(checks, "direct estimates on the original samples agree")


def endpoints(length, local, far, near, budget, improve):
    # Units throughout this check are metres and ms.
    epsilon, dl, ds, angle = budget
    width = math.radians(angle)
    fn = (length - dl, length + dl)
    sn = (local - ds, local + ds)

    def estimates(v, t):
        out = [
            (c * (t + e) / d, (d**2 - (c * (t + e)) ** 2) / (2 * d))
            for d, c, e in product(v, (1.45, 1.56), (-epsilon, epsilon))
        ]
        return max(slope for slope, _ in out), max(0, min(w for _, w in out))

    f, a = estimates(fn, far)
    s, b = estimates(sn, near)
    denominator = max(
        rate * ((far + epsilon) / d + (near + epsilon) / k) + 2 * math.sin(width / 2)
        for rate, d, k in product((1.45, 1.56), fn, sn)
    )
    assert denominator > 0
    minimum = (a + b) / denominator

    def ac(z):
        return math.acos(min(1, max(-1, z)))

    low = ac(s + 2 * math.sin(width / 2))
    if improve:
        low = max(0, ac(s) - width)

        # Find the point at which the two permitted directions first intersect.
        def objective(d):
            u, v = -f + a / d, s - b / d
            return max(u - 1, -1 - v, ac(v) - ac(u) - width)

        assert objective(1.0e7) < 0
        if objective(0.00001) > 0:
            minimum = max(minimum, brentq(objective, 0.00001, 1.0e7))
    return minimum, low, ac(-f)


def clock(dt, mark=5, ear=20, excess=0):
    # Compute the required delay inequality at all permitted speed extremes.
    t = dt * 10000 / (9999 if dt >= 0 else 10001) + mark * 2
    distance = ear + 0.012 * abs(t) - excess
    return max((distance + c * t) / (c - 0.015) for c in (1.45, 1.56))


def report(out, meta, stamps):
    base = {}
    for r in load(out / "reversal_sensors.tsv"):
        a, b, j, k = [int(r[u]) for u in ("cue", "recipient", "j", "k")]
        dt = (stamps[b, k + 1] - stamps[a, j]) / 500
        for n in range(6):
            eq(r, "g" + str(n), dt[n])
        base[b, a, k, j] = dt
    for r in load(out / "reversal_limits.tsv"):
        x = tuple(int(r[u]) for u in ("recipient", "cue", "k", "j"))
        dt = base[x] * (1 if r["direction"] == "forward" else -1)
        for length in (0, 10, 20):
            eq(r, f"bound_{length}", clock(min(dt), float(r["error"]), length))
    tested = 0
    for r in load(out / "reversal_geometry.tsv"):
        a, b, j, k = [int(r[u]) for u in ("cue", "recipient", "j", "k")]
        s, t = (a, j), (b, k + 1)
        if r["direction"] == "reverse":
            s, t = t, s
        tag = meta[a][0]
        p = np.array(SETS[tag][0]) / 100
        dt = (stamps[t] - stamps[s]) / 500
        instructions = BUDGETS[r["model"]]
        ans = clock(min(dt))
        for idx, (v, z, u) in enumerate(
            ((3, 2, 4), (1, 5, 0)) if tag == "2017-07-19" else ((1, 3, 0), (4, 2, 5))
        ):
            terms = []
            for key in (s, t):
                times = stamps[key] / 500
                terms.append(
                    endpoints(
                        abs(p[z] - p[v]),
                        abs(p[u] - p[v]),
                        times[z] - times[v],
                        times[u] - times[v],
                        instructions,
                        False,
                    )
                )
            x, y = terms
            angle = max(0, max(x[1] - y[2], y[1] - x[2]) - math.radians(instructions[-1]))
            loss = y[0] * 2 * math.sin(angle / 2) ** 2
            eq(r, "extra" + str(idx), loss, 0.0002)
            ans = min(ans, clock(dt[v], excess=loss))
        eq(r, "cap_ms", ans, 0.0002)
        tested += 1
    print(tested, "first geometry limits agree")


def recheck(out, meta, stamps):
    measures = {
        (r["band"], r["frames"], r["mode"], int(r["line"]), int(r["mark"])): r
        for r in load(out / "aperture_measurements.tsv")
        if int(r["passed"])
    }
    trials = load(out / "aperture_limits.tsv")
    for r in trials:
        rows = [(int(r["cue"]), int(r["mark"])), (int(r["recipient"]), int(r["next"]))]
        if r["side"] == "reverse":
            rows.reverse()
        lags = []
        epsilon, dl, ds, deg = BUDGETS[r["model"]]
        p = np.array(SETS[meta[rows[0][0]][0]][0]) / 100
        span = p[3] - p[2]
        for i, j in rows:
            h = measures[r["band"], r["frames"], r["search"], i, j]
            v, q, k = map(float, (h["q"], h["p0"], h["p1"]))
            x = endpoints(span, p[2] - p[0], v, q, BUDGETS[r["model"]], True)
            y = endpoints(span, p[5] - p[3], -v, k, BUDGETS[r["model"]], True)
            low = min(rate * (v - epsilon) for rate in (1.45, 1.56))
            upper = max(rate * (v + epsilon) for rate in (1.45, 1.56))
            lags.append(((max(x[0], y[0] - upper), *x[1:]), (max(y[0], x[0] + low), *y[1:])))
        dt = (stamps[rows[1]] - stamps[rows[0]]) / 500
        needed = 0.012 * (20 + (abs(dt[2]) + abs(dt[3])) * 10000 / 9999)
        rot = min(math.radians(deg), 2 * math.asin(min(1, needed / (2 * (span - dl)))))
        final = clock(min(dt))
        for index, (left, right) in enumerate(zip(*lags), 2):
            angle = max(0, max(left[1] - right[2], right[1] - left[2]) - rot)
            eq(r, "angle_" + str(index), math.degrees(angle))
            eq(r, "r_" + str(index), right[0])
            loss = right[0] * (1 - math.cos(angle))
            final = min(final, clock(dt[index], excess=loss))
        eq(r, "cap", final)
    print(len(trials), "selected full-aperture bounds agree")


if __name__ == "__main__":
    root, out = map(Path, sys.argv[1:])
    base = Path(__file__).resolve().parents[1]
    meta, stamps = sensors(base, out)
    report(out, meta, stamps)
    recheck(out, meta, stamps)
    acoustic(root, base, out, meta, stamps)
