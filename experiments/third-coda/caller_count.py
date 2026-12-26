"""Identical recorded times from different numbers of emitters on 31 March.

Only a construction. Distances are relative to a hypothetical baseline.
All proposed sources share one path length difference, not one location.
"""

from collections import defaultdict
from dataclasses import dataclass
from itertools import combinations, pairwise, product
from math import ceil, dist, floor, hypot, isfinite, sqrt

from scipy.io import loadmat

from records import S
from timing_precision import per_train, precision, trains

DELAY = -14496689 * (S // 10000)
D = DELAY / S
PRIMARY = 50, 5, 1500
SUBSETS = {"four": (0, 2, 3, 5), "six": tuple(range(6))}
EXAMPLES = {
    # scenario: assignment for six lines, range of U, range of V (metres)
    "three": ("CVUVVC", 30, 30),
    "two_b": ("CVCVCC", 30, 30),
    "merge_A": ("CVCVVC", 30, 30),
    "merge_B": ("CVVCVC", 30, 30),
    "distant_A": ("CVUVVC", 300, 30),
    "distant_B": ("CVUVVC", 30, 450),
    "one": ("CCCCCC", 30, 30),
}
CONFIGS = tuple(product([25, 50, 100], [2.5, 5, 10], [1450, 1500, 1550]))
BUDGETS = (0.5, 1, 2, 3, 5, 10)


@dataclass(frozen=True)
class Depth:
    depth: object
    rate: float

    @classmethod
    def load(cls, files, tag):
        (path,) = [f for f in files if f.name == f"sw15_{tag}prh10.mat"]
        data = loadmat(path, variable_names=["p", "fs"])
        return cls(data["p"].ravel(), float(data["fs"].item()))

    def sample(self, i):
        if not 0 <= i < len(self.depth):
            raise ValueError("outside tag")
        p = float(self.depth[i])
        if not isfinite(p) or not -5 <= p <= 1300:
            raise ValueError("missing depth")
        return max(0.0, p)

    def at(self, t):
        k = t * self.rate
        i = floor(k)
        return self.sample(i) * (1 - (k - i)) + self.sample(i + 1) * (k - i)

    def speed(self, lo, hi):
        js = range(floor(lo * self.rate), ceil(hi * self.rate) + 1)
        return max(abs(self.sample(i) - self.sample(j)) for i, j in pairwise(js)) * self.rate


def meet(h, extra, r, z, a, b, side):
    """Choose one of the two intersections of the horizontal range circles."""
    ra2 = r * r - (z - a) ** 2
    if r + extra <= 0:
        return None
    rb2 = (r + extra) ** 2 - (z - b) ** 2
    x = (h * h + ra2 - rb2) / (2 * h)
    y2 = ra2 - x * x
    if min(ra2, rb2, y2) < 0:
        return None
    return x, side * sqrt(y2), z


def interpolate(path, t):
    if t <= path[0][0]:
        return path[0][1]
    for (lo, p), (hi, q) in pairwise(path):
        if t <= hi:
            return tuple(x + (y - x) * (t - lo) / (hi - lo) for x, y in zip(p, q))
    return path[-1][1]


def closest(p, q):
    """Distance of the origin to the segment traversed by the relative position."""
    dx, dy = q[0] - p[0], q[1] - p[1]
    size = dx * dx + dy * dy
    u = min(1.0, max(0.0, -(p[0] * dx + p[1] * dy) / size)) if size else 0.0
    return hypot(p[0] + u * dx, p[1] + u * dy)


def clearance(paths):
    knots = sorted({t for path in paths.values() for t, _ in path})
    low = float("inf")
    for p, q in combinations(paths, 2):
        if {p, q} == {"C", "a"}:
            continue

        def relative(t):
            return tuple(x - y for x, y in zip(interpolate(paths[p], t), interpolate(paths[q], t)))

        low = min(low, min(closest(relative(t), relative(s)) for t, s in pairwise(knots)))
    return low


def schedule(rows):
    by_role = defaultdict(list)
    by_line = defaultdict(list)
    for line, i, role, start, point in rows:
        by_line[line].append(start)
        by_role[role].append((start, line))
    if any(len(ts) != 5 or any(p >= q for p, q in pairwise(ts)) for ts in by_line.values()):
        return False
    return all(
        len({line for _, line in events})
        == 1 + sum(i != j for (_, i), (_, j) in pairwise(sorted(events)))
        for events in by_role.values()
    )


def timing(times):
    a, b = times[2], times[3]
    gap = b[0] - a[0]
    early, late = (a, b) if gap >= 0 else (b, a)
    common = max(0.0, min(early[-1], late[-1]) - late[0])
    kind = "other"
    if 0 < abs(gap) < 0.150 and common >= 0.1:
        kind = "near"
    elif 0.150 <= late[0] - early[-1] <= 0.500:
        kind = "stagger"
    elif 0.150 <= abs(gap) <= 0.500 and common >= 0.1:
        kind = "offset"
    return 1000 * gap, 1000 * common, kind


def corrected(out, tags, name, include):
    actual = {}
    differences = {}
    for j in include:
        a, b = trains(tags, j)
        assert a.full and b.full and a.n == b.n == 5
        assert (a.who, b.who) == ((1, 2, 3, 2, 2, 1)[j], (2, 3, 2, 3, 2, 2)[j])
        actual[j] = [(u + w - DELAY) / (2 * S) for u, w in zip(a.clicks, b.clicks)]
        differences[j] = [(w - u - DELAY) * 1000 for u, w in zip(a.clicks, b.clicks)]
    for j in [*include, None]:
        diff = differences[j] if j is not None else sum(differences.values(), [])
        out.put(
            "voice_budget",
            "subset a_line pairs peak_ms best_constant_ms "
            + " ".join(f"above_{int(2 * e)}_half_ms" for e in BUDGETS),
            name,
            2180 + j if j is not None else "all",
            len(diff),
            max(map(abs, diff)) / (2 * S),
            (max(diff) - min(diff)) / (4 * S),
            *(sum(abs(d) > int(2 * e) * S for d in diff) for e in BUDGETS),
        )
    return (
        actual,
        dict.fromkeys(include, D),
        max(abs(d) for row in differences.values() for d in row) / (2 * S),
    )


def build(times, delays, sensors, setting, example):
    a, b = sensors
    h, L, v = setting
    k = (max(delays.values()) + min(delays.values())) / 2 - (h - L) / v
    roles, ru, rv = EXAMPLES[example]
    rows = []
    for j, marks in times.items():
        who = roles[j]
        r = {"C": L, "U": ru, "V": rv}[who]
        for i, t in enumerate(marks):
            emit = t - r / v
            depth = a.at(emit) if who == "C" else 5
            xyz = meet(
                h,
                v * (delays[j] - k),
                r,
                depth,
                a.at(t),
                b.at(t + delays[j]),
                -1 if who == "V" else 1,
            )
            rows.append((j, i, who, emit, xyz))
    return k, rows


def assess(out, subset, times, delays, budget, sensors, setting, example):
    h, L, v = setting
    main = setting == PRIMARY
    a, b = sensors
    k, rows = build(times, delays, sensors, setting, example)
    missed = sum(xyz is None for *_, xyz in rows)
    common = [subset, example, h, L, v, main]
    out.put(
        "voice_roots", "subset scenario H L speed main marks infeasible", *common, len(rows), missed
    )
    if missed:
        return False
    paths = defaultdict(list)
    emissions = defaultdict(list)
    err = 0.0
    for j, i, who, emit, xyz in rows:
        t = times[j][i]
        paths[who].append((emit, xyz[:2]))
        emissions[j].append(emit)
        t1 = emit + dist(xyz, (0, 0, a.at(t))) / v
        t2 = emit + dist(xyz, (h, 0, b.at(t + delays[j]))) / v + k
        err = max(err, abs(t1 - t), abs(t2 - (t + delays[j])))
        if subset != "four" and (main or (h, L, v) == (50, 10, 1500)):
            out.put(
                "voice_locations",
                "subset L scenario a_line click source emitted_rel_s X_m Y_m Z_m",
                subset,
                L,
                example,
                2180 + j,
                1 + i,
                who,
                f"{emit - times[0][0]:.10f}",
                *xyz,
            )
    assert err < 1e-8
    ordered = schedule(rows)
    lo = min(t for *_, t, xyz in rows)
    hi = max(ts[-1] + max(0.0, delays[j] - k) for j, ts in times.items())
    za, zb = a.speed(lo, hi), b.speed(lo + k, hi + k)
    paths.update(a=[(lo, (0, 0)), (hi, (0, 0))], b=[(lo, (h, 0)), (hi, (h, 0))])
    peak = 0
    for who, path in paths.items():
        path.sort()
        vertical = {"a": za, "b": zb, "C": za}.get(who, 0)
        horizontal = max(
            (dist(p, q) / (s - t) if t != s else float("inf") for (t, p), (s, q) in pairwise(path)),
            default=0,
        )
        peak = max(peak, hypot(horizontal, vertical))
    far = clearance(paths)
    if any(i == j for (i, p), (j, q) in pairwise(paths["C"])):
        raise ValueError("simultaneous positions for C")
    close = max(hypot(*p) for _, p in paths["C"])
    assert close <= L + 1e-8
    gain = 1000 * ((emissions[5][-1] - emissions[5][0]) - (emissions[0][-1] - emissions[0][0]))
    ok = ordered and peak <= 5 and far >= 10 and budget <= 5
    out.put(
        "voice_models",
        "subset scenario H L speed main offset_s n_callers peak_m_s clearance_m local_m "
        "ordered error_ms residual_us feasible arrival_ms arrival_share_ms arrival "
        "emission_ms emission_share_ms emission gain_ms",
        *common,
        f"{k:.10f}",
        len(paths) - 2,
        peak,
        far,
        close,
        ordered,
        budget,
        err * 1e6,
        ok,
        *timing(times),
        *timing(emissions),
        gain,
    )
    return ok


def analyze(out, tags, files):
    sensors = Depth.load(files, "090a"), Depth.load(files, "090b")
    precision(out, tags)
    for subset in [*SUBSETS, "onset", "balanced"]:
        if subset in SUBSETS:
            times, delays, budget = corrected(out, tags, subset, SUBSETS[subset])
        else:
            times, delays, budget = per_train(out, tags, subset)
        for example in EXAMPLES:
            passes = [
                assess(out, subset, times, delays, budget, sensors, c, example) for c in CONFIGS
            ]
            out.put(
                "voice_feasible",
                "subset scenario settings passed main",
                subset,
                example,
                len(passes),
                sum(passes),
                passes[CONFIGS.index(PRIMARY)],
            )
