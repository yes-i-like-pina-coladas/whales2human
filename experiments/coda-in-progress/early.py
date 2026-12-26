"""Does hearing a further mark before a prompt return is possible help a forecast?"""

from argparse import ArgumentParser
from collections import defaultdict, Counter
from fractions import Fraction as F
from pathlib import Path
from statistics import mean
from typing import NamedTuple

import numpy as np
from archive import sheets, scene_set
from flags import contact
from inside import Window, flow, distance, prefix
from pending import MS, GROUP, read, scenes, summary, wear, write
from tiny import alter

SCALE = 10**6
PRIMARY = (205, 550, 1)
BEFORE = (69, 105, 1)


def cases(by, masks, minimum=2):
    return [
        w
        for w in flow(by, masks, decision=69, require_b=False, minimum=minimum)
        if isinstance(w, Window)
    ]


def event(w):
    return int(len(w.b.marks) > w.j and w.b.marks[w.j] <= w.t + 69 * MS)


def clamp(t, a, b):
    return min(b, max(a, t))


def outcome(w, window, delay):
    lower, upper, which = window
    i = w.k - 1 + which
    # k is a count. The first unobserved mark is at index k.
    if i >= len(w.c.marks):
        return upper * MS
    d = w.c.marks[i] - w.t
    if delay and event(w) and d >= 205 * MS:
        d += delay * MS
    return clamp(d, lower * MS, upper * MS)


def selection(history, targets, folds=GROUP, external=False):
    """Vectorized shortlist, exact Python order including every tie near the cut."""
    if not history:
        return []

    def gaps(w):
        a, b = prefix(w.c, w.k), prefix(w.b, w.j)
        return [
            [w.lag / MS],
            list(q / MS for q in a[::-1]) + [np.nan] * (3 - len(a)),
            list(q / MS for q in b[::-1]) + [np.nan] * (4 - len(b)),
        ]

    def vector(w):
        a, b, c = gaps(w)
        return a + b + c

    matrix = np.log(np.asarray([vector(w) for w in history]))
    k = np.array([w.k for w in history])
    j = np.array([w.j for w in history])
    g = np.array([folds[w.c.tag] for w in history])
    items = []
    for w in targets:
        diff = matrix - np.log(vector(w))
        scores = np.nansum(diff * diff, axis=1) + abs(k - w.k) + abs(j - w.j)
        if not external:
            scores[g == folds[w.c.tag]] = np.inf
        cut = np.partition(scores, min(len(history), 41) - 1)[min(len(history), 41) - 1]
        ok = np.flatnonzero((scores <= cut + 1.0e-7) & np.isfinite(scores))
        pool = tuple(sorted((history[i] for i in ok), key=lambda q: distance(w, q))[:41])
        if pool:
            items.append((w, pool))
    return items


class Test(NamedTuple):
    w: Window
    n: int
    target: int
    prediction: int
    arrival: int
    updated: int
    group: str
    low: int
    high: int

    @property
    def coefficient(self):
        return event(self.w) * self.n - self.arrival

    @property
    def gain(self):
        return (self.prediction - self.target) ** 2 - (self.updated - self.target) ** 2


def forecast(w, pool, window=PRIMARY, amount=20, added=0, folds=GROUP):
    low, high, which = window
    n = len(pool)
    m = sum(outcome(q, window, added) for q in pool)
    p = sum(map(event, pool))
    v = clamp(m + amount * MS * (n * event(w) - p), low * MS * n, high * MS * n)
    return Test(
        w, n, outcome(w, window, added) * n, m, p, v, folds[w.c.tag], low * MS * n, high * MS * n
    )


def fraction(num, den):
    return round(F(num * SCALE, den)) * 60


def result(trials):
    a = defaultdict(list)
    b = defaultdict(list)
    by = Counter()
    for x in trials:
        den = MS * x.n
        a[x.group].append(fraction(x.gain, den**2))
        b[x.group].append(fraction(abs(x.prediction - x.target) - abs(x.updated - x.target), den))
        by[x.group] += event(x.w)
    report = summary(a, unit=SCALE, threshold=10)
    report.pop("verdict")
    return dict(
        present=sum(by.values()),
        with_positive=sum(n > 0 for n in by.values()),
        mae_gain=summary(b, unit=SCALE)["mean"],
        **report,
    )


def best(trials):
    """Maximize group-weighted clipped squared-error saving, exactly on two rays."""
    counts = Counter(x.group for x in trials)
    best_gain, theta = F(0), F(0)
    for sign in (-1, 1):
        a = b = c = F(0)
        breaks = defaultdict(list)
        for x in trials:
            d = sign * MS * x.coefficient
            if not d:
                continue
            base = x.prediction - x.target
            den = (x.n * MS) ** 2 * counts[x.group] * len(counts)
            u, v = F(-2 * base * d, den), F(-d * d, den)
            hit = F((x.high if d > 0 else x.low) - x.prediction, d)
            assert hit >= 0
            a += u
            b += v
            if hit < 100:
                breaks[hit].append((u, v))
        pos = F(0)
        breaks[F(100)]
        for t in sorted(breaks):
            candidates = [pos, t]
            if b:
                candidates.append(clamp(-a / (2 * b), pos, t))
            for z in candidates:
                y = c + z * (a + z * b)
                if y > best_gain:
                    best_gain, theta = y, sign * z
            for u, v in breaks[t]:
                a -= u
                b -= v
                c += t * (u + t * v)
            pos = t
    return theta, best_gain


def diagnostics(trials):
    if not trials:
        return dict(slope=None, weight=None, best=None, old_mse=None, new_mse=None)
    counts = Counter(x.group for x in trials)
    xy = xx = F(0)
    standard = updated = F(0)
    for x in trials:
        centered = x.prediction - x.target
        n = x.n
        g = counts[x.group]
        xy -= F(x.coefficient * centered, n * n * g * MS)
        xx += F(x.coefficient * x.coefficient, n * n * g)
        standard += F(centered**2, (n * MS) ** 2 * g)
        updated += F((x.updated - x.target) ** 2, (n * MS) ** 2 * g)
    theta, gain = best(trials)
    return dict(
        slope=float(xy / xx) if xx else None,
        weight=float(theta),
        best=float(gain),
        old_mse=float(standard / len(counts)),
        new_mse=float(updated / len(counts)),
    )


def gate(main, pre, screen):
    for passed, why in [
        (main["present"] >= 30 and main["with_positive"] >= 6, "coverage"),
        (main["mean"] is not None and main["mean"] >= 10, "effect"),
        (main["lower"] is not None and main["lower"] > 0, "lower"),
        (main["tail"] <= 0.05, "signs"),
        (main["omit_min"] is not None and main["omit_min"] > 0, "omissions"),
        (pre["mean"] <= 0, "prior"),
        (screen["mean"] is not None and screen["mean"] > 0, "assignment"),
    ]:
        if not passed:
            return why
    return "passes"


def report(name, pairs, near, data, folds=GROUP):
    plus = earlier = veto = None
    for goal, win in (
        ("primary", PRIMARY),
        ("full", (69, 550, 1)),
        ("second", (205, 550, 2)),
        ("earliest", BEFORE),
    ):
        for amount in (20, -20):
            trials = [forecast(w, xs, win, amount, folds=folds) for w, xs in pairs]
            for clean in (0, 1):
                group = [
                    x
                    for x in trials
                    if not clean or (x.w.c.line not in near and x.w.b.line not in near)
                ]
                stats = result(group)
                data["scores"].append(
                    dict(
                        panel=name,
                        goal=goal,
                        amount=amount,
                        clear=clean,
                        **stats,
                        **diagnostics(group),
                    )
                )
                if amount == 20 and goal == "primary":
                    if clean:
                        veto = stats
                    else:
                        plus = stats
                if amount == 20 and goal == "earliest" and not clean:
                    earlier = stats
            if amount != 20 or name != "main" or goal != "primary":
                continue
            groups = defaultdict(list)
            for x in trials:
                groups[x.group].append(x)
                w = x.w
                data["cases"].append(
                    dict(
                        group=x.group,
                        C=w.c.line,
                        k=w.k,
                        B=w.b.line,
                        j=w.j,
                        E=event(w),
                        observed=x.target / (MS * x.n),
                        base=x.prediction / (MS * x.n),
                        predicted_E=x.arrival / x.n,
                        update=x.updated / (MS * x.n),
                        saving=x.gain / (MS * x.n) ** 2,
                        clear=int(w.c.line not in near and w.b.line not in near),
                    )
                )
            for key, grp in sorted(groups.items()):
                data["groups"].append(
                    dict(
                        group=key,
                        cases=len(grp),
                        E=sum(event(x.w) for x in grp),
                        effect=mean(x.gain / (MS * x.n) ** 2 for x in grp),
                        **diagnostics(grp),
                    )
                )
    if name == "main":
        data["gates"].append(dict(main=gate(plus, earlier, veto)))
        for amount in (0, 20, 80):
            tests = [forecast(w, xs, added=amount) for w, xs in pairs]
            data["injected"].append(dict(added=amount, **result(tests), **diagnostics(tests)))


def run(root, out):
    original = read(root)[0]
    seq = [alter(x, "first") for x in original]
    masks = wear()
    data = defaultdict(list)
    main = cases(scenes(seq), masks)
    for title, rows, points in (
        ("main", seq, main),
        ("raw", original, cases(scenes(original), masks)),
        ("extra", seq, cases(scenes(seq), masks, 1)),
    ):
        print(title, len(points))
        report(title, selection(points, points), contact(rows, 10)[0], data)
    core = {
        info["name"]: (xs, lims)
        for info, xs, lims in sheets(root, "S04")
        if info["panel"] == "core"
    }
    by, limits = scene_set(core, False)
    windows = cases(by, limits)
    report(
        "May",
        selection(main, windows, external=True),
        contact([x for r in by.values() for x in r], 10)[0],
        data,
        {k: "May" for k in limits},
    )
    for key, items in data.items():
        write(out, "early_" + key, items)


if __name__ == "__main__":
    cmd = ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
