"""Try to falsify the receiver-time inequality with known moving 3D sources."""

from math import acos, degrees, sqrt
import random
from pacific import BUDGETS, RANGES, cap, inflate, separation


def plus(x, y, scale=1):
    return tuple(a + scale * b for a, b in zip(x, y))


def norm(z):
    return sqrt(sum(t * t for t in z))


def dist(a, b):
    return norm(plus(a, b, -1))


def random_vector(r, length):
    z = [r.gauss(0, 1) for _ in range(3)]
    d = norm(z)
    return tuple(x * length / d for x in z)


def arrival(position, time, velocity, origin, speed):
    z = plus(plus(position, origin, -1), velocity, -time)
    p = sum(x * y for x, y in zip(z, velocity))
    a = speed**2 - norm(velocity) ** 2
    tau = (sqrt(p * p + a * norm(z) ** 2) - p) / a
    at = time + tau
    assert abs(dist(position, plus(origin, velocity, at)) - speed * tau) < 1e-6
    return at


def run(n=10000, seed=25122677):
    rng = random.Random(seed)
    o = (0, 0, 0)
    count = 0
    cases = 0
    for i in range(n):
        c = rng.choice([1450.0, 1560.0, rng.uniform(1450, 1560)])
        h = rng.choice((28.13, 36.56, 42.86))
        axis = (h, 0.0, 0.0)
        V = random_vector(rng, rng.choice([12.0, rng.uniform(0, 12)]))
        u = random_vector(rng, rng.choice([15.0, rng.uniform(0, 15)]))

        # The cue crosses the first hydrophone at time zero. Some sources
        # are exactly on the axis, including opposite sides of the array.
        def point():
            r = 10 ** rng.uniform(0, 4.55)
            return random_vector(rng, r) if i % 7 else (rng.choice([-r, r]), 0.0, 0.0)

        x, z = point(), point()
        t = -norm(x) / c
        w = rng.choice([0, 0.05, 0.1, rng.uniform(0, 0.8)])
        at = t + dist(x, z) / c + w
        y = plus(plus(z, u, w), random_vector(rng, rng.choice([20.0, rng.uniform(0, 20)])))
        g = arrival(y, at, V, o, c)
        # Exact delay to a second sensor and effective baseline at both events.
        a = arrival(x, t, V, axis, c)
        b = arrival(y, at, V, axis, c) - g
        p, q = plus(axis, V, a), plus(axis, V, b)
        assert abs(norm(p) - h) <= 1 and abs(norm(q) - h) <= 1
        angle = sum(j * k for j, k in zip(p, q)) / (norm(p) * norm(q))
        assert degrees(acos(max(-1, min(angle, 1)))) <= 5
        yy = plus(y, V, -g)
        r = norm(yy)
        excess = dist(x, yy) + r - norm(x)
        assert cap(1000 * g, excess) + 1e-7 >= 1000 * w
        # Include clock and annotation errors at the tested limits.
        rate = rng.choice([0.9999, 1.0001])
        annotation = rng.choice([-10.0, 10.0, rng.uniform(-10, 10)])
        stamped = (g * 1000 + annotation) * rate
        assert inflate(stamped) >= 1000 * g - 1e-7
        for err in BUDGETS.values():
            # Effective range conditions must be applied at the response arrival,
            # including instances with an emitter closer than half the threshold.
            delay1 = a * 1000 + rng.choice([-1, 1]) * err[0]
            delay2 = b * 1000 + rng.choice([-1, 1]) * err[0]
            for minimum in RANGES:
                if minimum > r:
                    continue
                term = separation(delay2, delay1, h, minimum, err)
                assert term is not None and term <= excess + 1e-7
                assert cap(inflate(stamped), term) + 1.0e-7 >= 1000 * w
                cases += 1
                count += int(norm(x) < minimum / 2)
    print(
        n, "3D scenes,", cases, "range checks,", count, "with a cue nearer than half the threshold"
    )


if __name__ == "__main__":
    run()
