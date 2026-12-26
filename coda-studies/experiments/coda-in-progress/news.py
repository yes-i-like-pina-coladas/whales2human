"""Can newly observed information improve a forecast within an opening gap?"""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from statistics import mean
from typing import NamedTuple

from flags import contact, second
from pending import Call, MS, S, TAGS, GROUP, read, scenes, summary, wear, write

U = 4 * MS
EXAMPLES = (423, 560, 584, 964, 1168, 1171)


class Opening(NamedTuple):
    c: Call
    b: Call
    h_c: tuple
    h_b: tuple
    a: tuple

    @property
    def lag(self):
        return self.c.start - self.b.start

    @property
    def through(self):
        return len(self.b.marks) > 1 and self.b.marks[1] <= self.c.start + 200 * MS

    @property
    def involved(self):
        return {x.line for x in (self.c, self.b, *self.h_c, *self.h_b)}


def earlier(seq, x, t):
    ok = [
        v
        for v in seq
        if v.role == x.role
        and v.focal == x.focal
        and v.start >= t - 60 * S
        and len(v.marks) > 1
        and v.marks[1] < t
    ]
    return tuple(sorted(ok, key=lambda v: (-v.start, v.line))[:3])


def open_case(seq, c, bounds, anonymous=False, onsets=False):
    if c.focal is None or (not anonymous and not c.focal):
        return "C status"
    if any(v != c and c.start in v.marks for v in seq):
        return "C tie"
    prev = [
        (t, x)
        for x in seq
        if x.role != c.role
        for t in (x.marks[:1] if onsets else x.marks)
        if t <= c.start
    ]
    if not prev:
        return "no earlier other"
    t = max(t for t, x in prev)
    choices = [x for q, x in prev if q == t]
    if len(choices) > 1:
        return "latest tied"
    b = choices[0]
    if b.start != t:
        return "latest interior"
    if b.focal is None or (b.focal and not anonymous):
        return "B status"
    if not 35 * MS <= c.start - b.start <= 400 * MS:
        return "lag"
    if len(b.marks) > 1 and b.marks[1] <= c.start + 35 * MS:
        return "B2 too early"
    if len(c.marks) > 1 and c.marks[1] <= c.start + 200 * MS:
        return "C2 observed"
    if b.start < bounds[0] or c.start + 550 * MS > bounds[1]:
        return "mask"
    a = tuple(
        x
        for x in seq
        if x.focal is False
        and x.role not in (b.role, c.role)
        and x.start < c.start
        and abs(x.start - b.start) <= 150 * MS
    )
    return Opening(c, b, earlier(seq, c, b.start), earlier(seq, b, b.start), a)


def history(o):
    if o.h_c and o.h_b:
        return "eligible"
    return "no " + ("B" if o.h_c else "C" if o.h_b else "B or C") + " history"


def select(by, masks, log, **opts):
    for scene, seq in by.items():
        for c in seq:
            o = open_case(seq, c, masks[scene[0]], **opts)
            if isinstance(o, str):
                log[c.line] = o
            else:
                log[c.line] = history(o)
                yield o


def gap(x):
    return x.marks[1] - x.start


def median4(seq):
    v = sorted(gap(x) for x in seq)
    return 2 * (v[(len(v) - 1) // 2] + v[len(v) // 2])


def clip(x, a=200 * U, b=550 * U):
    return min(b, max(a, x))


class Forecast(NamedTuple):
    group: str
    m: int
    innovation: int
    y: int
    direct: int
    last: int


def forecast(o, groups=GROUP, guard=0):
    """Use ticks multiplied by four, including for the exact half step."""
    m = clip(median4(o.h_c))
    if not 0 <= guard <= 165:
        raise ValueError("guard outside [0,165] ms")
    low, high = 4 * o.lag + 35 * U, 4 * o.lag + (200 - guard) * U
    h = clip(median4(o.h_b), low, high)
    arrived = len(o.b.marks) > 1 and o.b.marks[1] <= o.c.start + (200 - guard) * MS
    x = 4 * gap(o.b) if arrived else high
    return Forecast(
        groups[o.c.tag],
        m,
        x - h,
        min(4 * gap(o.c), 550 * U) if len(o.c.marks) > 1 else 550 * U,
        clip((m + x) // 2),
        clip(4 * gap(o.h_c[0])),
    )


def losses(v, floor=200):
    a = clip(v.m + v.innovation // 2)
    r = clip(v.m - v.innovation // 2)
    return [abs(max(floor * U, p) - max(floor * U, v.y)) for p in (v.m, a, r, v.direct, v.last)]


def hindsight(values, floor=200):
    """Check all slope changes, using rational arithmetic throughout."""
    lo, hi = floor * U, 550 * U
    sizes = Counter(v.group for v in values)
    den = 1
    from math import lcm

    for n in sizes.values():
        den = lcm(den, n)
    data = [(v.m, v.innovation, max(lo, v.y), den // sizes[v.group]) for v in values]
    knots = {Fraction(0), Fraction(1)}
    for m, d, y, _ in data:
        if d:
            for t in (lo, hi, y):
                if min(m, m + d) < t < max(m, m + d):
                    knots.add(Fraction(t - m, d))

    def total(w):
        p, q = w.numerator, w.denominator
        e = sum(abs(max(lo * q, min(hi * q, m * q + d * p)) - y * q) * a for m, d, y, a in data)
        return Fraction(e, q)

    optimum, w = min((total(x), x) for x in knots)
    best = (total(Fraction(0)) - optimum) / (den * len(sizes) * U)
    return float(best), float(w)


def compare(name, values, floor=200):
    gains = defaultdict(list)
    errors = defaultdict(list)
    for v in values:
        e = losses(v, floor)
        errors[v.group].append(e)
        gains[v.group].append((e[0] - e[1]) * 60)
    s = summary(gains, U, 5)
    result = {
        k: None for k in ("own", "update", "reverse", "direct", "last", "best_gain", "weight")
    }
    if values:
        for i, k in enumerate(("own", "update", "reverse", "direct", "last")):
            result[k] = mean(mean(x[i] for x in group) for group in errors.values()) / U
        result["best_gain"], result["weight"] = hindsight(values, floor)
        if s["verdict"] == "lead" and result["update"] >= min(
            result[k] for k in ("reverse", "direct", "last")
        ):
            s["verdict"] = "inconclusive"
    return dict(panel=name, **s, **result)


def rotated(name, rows, groups=GROUP):
    strata = defaultdict(list)
    for o in rows:
        strata[o.c.scene, o.c.role, o.b.role].append(forecast(o, groups))
    errs = defaultdict(list)
    for seq in strata.values():
        if len(seq) < 2:
            continue
        for i, v in enumerate(seq):
            e = losses(v)
            decoy = mean(
                losses(v._replace(innovation=w.innovation))[1] for j, w in enumerate(seq) if i != j
            )
            errs[v.group].append((e[0], e[1], decoy))
    n = sum(map(len, errs.values()))
    costs = [
        mean(mean(x[i] for x in group) for group in errs.values()) / U if n else None
        for i in range(3)
    ]
    return dict(
        panel=name, cases=n, groups=len(errs), own=costs[0], update=costs[1], reassigned=costs[2]
    )


def outputs(name, options, affected=(), cross=(), groups=GROUP, tags=TAGS):
    ok = [o for o in options if history(o) == "eligible"]
    subsets = {
        "base": ok,
        "available": [o for o in ok if o.through],
        "pending": [o for o in ok if not o.through],
        "prior_A": [o for o in ok if any(x.start <= o.b.start for x in o.a)],
        "any_A": [o for o in ok if o.a],
        "separate": [o for o in ok if o.involved.isdisjoint(affected)],
        "single": [o for o in ok if o.involved.isdisjoint(set(affected) | set(cross))],
    }
    for k, sub in subsets.items():
        yield compare(name + "_" + k, [forecast(o, groups) for o in sub])
    f = [forecast(o, groups) for o in ok]
    yield compare(name + "_300", f, 300)
    yield compare(name + "_pooled", [v._replace(group=0) for v in f])
    if tags is TAGS:
        yield compare(name + "_early", [v for o, v in zip(ok, f) if o.c.tag in TAGS[:7]])
        yield compare(name + "_later", [v for o, v in zip(ok, f) if o.c.tag in TAGS[7:]])
    for g in dict.fromkeys(groups.values()):
        yield compare(name + "_omit_" + str(g), [v for v in f if v.group != g])
    for t in tags:
        yield compare(name + "_date_" + str(t), [v for o, v in zip(ok, f) if o.c.tag == t])


def ids(seq):
    return ",".join(str(x.line) for x in seq)


def detail(name, o, affected, cross, groups=GROUP):
    v = forecast(o, groups) if history(o) == "eligible" else None
    gain = losses(v)[0] - losses(v)[1] if v else None
    return dict(
        panel=name,
        tag=o.c.tag,
        B=o.b.line,
        C=o.c.line,
        A=ids(o.a),
        prior_A=ids(x for x in o.a if x.start <= o.b.start),
        status=history(o),
        C_history=ids(o.h_c),
        B_history=ids(o.h_b),
        B2_200=int(o.through),
        B2_550=int(len(o.b.marks) > 1 and o.b.marks[1] <= o.c.start + 550 * MS),
        C2_550=int(len(o.c.marks) > 1 and gap(o.c) <= 550 * MS),
        shared=int(not o.involved.isdisjoint(affected)),
        repeat=int(not o.involved.isdisjoint(cross)),
        surprise_ms=v.innovation / U if v else None,
        savings_ms=gain / U if v else None,
    )


def timing(name, b, c, case, shared, dup):
    full = len(b.marks) > 1 and len(c.marks) > 1

    def bound(d):
        return d / MS / 1.0001 - 15 - 30 / 1.435

    early = bound(b.marks[1] - c.start) if full else None
    late = bound(c.marks[1] - b.marks[1]) if full else None
    return dict(
        panel=name,
        tag=c.tag,
        B=b.line,
        C=c.line,
        status=case,
        mismatch_ms=(gap(c) - gap(b)) / MS if full else None,
        shared=int(b.line in shared or c.line in shared),
        repeat=int(b.line in dup or c.line in dup),
        after_C1_min_ms=early if early is not None and early >= 0 else None,
        before_C2_min_ms=late if late is not None and late >= 0 else None,
        margins=",".join(
            str(x) for x in (0, 50, 100, 150, 200) if full and early >= 0 and late >= x
        ),
    )


def run(root, out):
    calls, _ = read(root)
    lines = {c.line: c for c in calls}
    by = scenes(calls)
    masks = wear()
    affected = set(contact(calls)[0])
    cross = set(second(root))
    results, funnel, detail_rows, times, decoys = [], [], [], [], []
    for name, args in [("wearer", {}), ("all", dict(anonymous=True)), ("onset", dict(onsets=True))]:
        log = {}
        options = list(select(by, masks, log, **args))
        print(name, len(options), Counter(log.values()))
        for reason, n in Counter(log.values()).items():
            funnel.append(dict(panel=name, status=reason, count=n))
        eligible = [o for o in options if history(o) == "eligible"]
        detail_rows.extend(detail(name, o, affected, cross) for o in options)
        for o in options:
            if o.a:
                times.append(timing(name, o.b, o.c, log[o.c.line], affected, cross))
        if name != "all":
            for i in EXAMPLES:
                times.append(
                    timing("prior_" + name, lines[i - 1], lines[i], log.get(i), affected, cross)
                )
        if name == "onset":
            continue
        decoys.append(rotated(name, eligible))
        z = list(outputs(name, options, affected, cross))
        results.extend(z)
        print(z[0])
    for file, rows in [
        ("news", results),
        ("news_funnel", funnel),
        ("news_cases", detail_rows),
        ("news_clock", times),
        ("news_decoy", decoys),
    ]:
        write(out, file, rows)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
