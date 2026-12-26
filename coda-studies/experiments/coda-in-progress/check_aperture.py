"""Construct feasible alternative geometries and test range bounds on moving arrays."""

from math import sin, cos, radians, degrees, acos
from pathlib import Path
import random
import sys
import numpy as np

from aperture_time import site, change, bound
from check_geometry import random_vector, arrival, dist, plus, norm
from pending import write
from reversal import MODELS, observations, load, budget


def example(out, settings, stamps):
    prints = {
        (int(r["line"]), int(r["mark"])): r
        for r in load(out / "aperture_measurements.tsv")
        if r["frames"] == "800" and r["mode"] == "free" and r["band"] == "main" and int(r["passed"])
    }
    pos = settings["2017-07-19"].pos
    out_rows = []
    for scope in ("row", "mark"):
        for i, seq in ((417, [2, 3, 4]), (418, [1, 2, 3])):
            for group in [seq] if scope == "row" else [[j] for j in seq]:
                lo, hi = -1.0, 1.0
                lags = {}
                for j in group:
                    data = prints[i, j]
                    lags[j] = [
                        (2, 3, float(data["q"])),
                        (2, 0, float(data["p0"])),
                        (3, 5, float(data["p1"])),
                    ]
                    for a, b, d in lags[j]:
                        x = pos[b] - pos[a]
                        a0, a1 = sorted(-1.538 * (d + v) / x for v in (-0.05, 0.05))
                        lo = max(lo, a0)
                        hi = min(hi, a1)
                mu = (lo + hi) / 2
                h = np.array(pos) - pos[0]
                z = np.sqrt((h - 10000 * mu) ** 2 + 1.0e8 * (1 - mu**2)) / 1.538
                for j in group:
                    residual = stamps[i, j, "rival", "main"] / 500 - z
                    origin = (max(residual) + min(residual)) / 2
                    absolute = max(abs(residual - origin))
                    relative = max(abs(z[b] - z[a] - d) for a, b, d in lags[j])
                    out_rows.append(
                        dict(
                            scope=scope,
                            line=i,
                            mark=j,
                            minimum=lo,
                            maximum=hi,
                            cosine=mu,
                            error_ms=absolute,
                            lag_error_ms=relative,
                            plausible=int(lo <= hi and absolute <= 5 and relative <= 0.05),
                        )
                    )
    write(out, "aperture_examples", out_rows)


def test(n=5000, seed=226411):
    # Moving array, each short baseline can be physically bent relative to the long.
    rng = random.Random(seed)
    passed = 0
    side = 0
    for i in range(n):
        pos = (348.33, 349.31, 350.31, 386.87, 387.83, 388.83)
        c = rng.choice([1450.0, 1560.0, rng.uniform(1450, 1560)])
        h = pos[3] - pos[2]
        model = rng.choice(list(MODELS.values()))
        dt, dl, db, alpha = model
        tilt = radians(alpha - 1.6)
        height = h + rng.uniform(-dl + 0.4, dl - 0.4)
        l0 = pos[2] - pos[0] + rng.uniform(-db + 0.02, db - 0.02)
        l1 = pos[5] - pos[3] + rng.uniform(-db + 0.02, db - 0.02)
        locations = (
            (-l0 * cos(tilt), -l0 * sin(tilt), 0),
            (0, 0, 0),
            (height, 0, 0),
            (height + l1 * cos(tilt), 0, l1 * sin(tilt)),
        )
        vel = random_vector(rng, 12)
        x = random_vector(rng, 10 ** rng.uniform(0.5, 4.4))
        h0 = random_vector(rng, 10 ** rng.uniform(0.5, 4.4))
        listener = random_vector(rng, 15)
        w = rng.choice([0, 0.05, 0.1, rng.uniform(0, 0.6)])
        t = -norm(x) / c
        u = t + dist(h0, x) / c + w
        y = plus(plus(h0, listener, w), random_vector(rng, 20))
        estimates = []
        actual = []
        moments = []
        for origin, when in [(x, t), (y, u)]:
            times = np.array([arrival(origin, when, vel, p, c) for p in locations])
            moments.append(times)
            points = [plus(base, vel, d) for base, d in zip(locations, times)]
            check = []
            for a, f, r in [(1, 2, 0), (2, 1, 3)]:
                long = dist(points[a], points[f])
                short = dist(points[a], points[r])
                assert (
                    abs(long - h) <= dl
                    and abs(short - abs(pos[3 if a == 2 else 2] - pos[5 if a == 2 else 0])) <= db
                )
                vectors = [
                    np.subtract(points[f], points[a]) / long,
                    np.subtract(points[a], points[r]) / short,
                ]
                assert degrees(acos(np.clip(vectors[0] @ vectors[1], -1, 1))) <= alpha
                check.append((np.subtract(origin, points[a]), vectors[0]))
            actual.append(check)
            q, p0, p1 = [
                (times[b] - times[a]) * 1000 + rng.choice([-dt, dt])
                for a, b in ((1, 2), (1, 0), (2, 3))
            ]
            estimates.append(site(pos, q, p0, p1, model))
        assert all(z is not None for z in estimates)
        delay = (moments[1] - moments[0]) * 1000
        printed = (delay + rng.choice([-10, 10])) * rng.choice([0.9999, 1.0001])
        turn = change(printed[1], printed[2], h, model)
        for k in (0, 1):
            X, A = actual[0][k]
            Y, B = actual[1][k]
            assert acos(np.clip(A @ B, -1, 1)) <= turn + 1.0e-7
            for z, cue, direction in zip(estimates, (X, Y), (A, B)):
                low, left, right = z[0][k]
                angle = acos(np.clip(cue @ direction / norm(cue), -1, 1))
                assert norm(cue) + 1.0e-6 >= low and left - 1.0e-7 <= angle <= right + 1.0e-7
            theta, excess = bound(*[z[0][k] for z in estimates], turn)
            assert theta <= acos(np.clip(X @ Y / norm(X) / norm(Y), -1, 1)) + 1.0e-7
            assert excess <= dist(X, Y) + norm(Y) - norm(X) + 1.0e-6
            assert budget(printed[k + 1], loss=excess)[0] + 1.0e-6 >= w * 1000
            passed += 1
            side += int(excess > 0)
    print(n, "3D scenes,", passed, "vertices,", side, "positive lower bounds on excess path")


if __name__ == "__main__":
    root, out = map(Path, sys.argv[1:])
    _, _, settings, times = observations(root, out)
    example(out, settings, times)
    test()
