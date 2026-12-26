"""Eligible intervals and leave-group-out forecasts. See inside-plan.md."""

from bisect import bisect_left
from collections import Counter, defaultdict
from functools import lru_cache
from math import fsum, log
from typing import NamedTuple

from news import Forecast, U
from pending import Call, MS


class Window(NamedTuple):
    c: Call
    k: int
    b: Call
    j: int

    @property
    def t(self):
        return self.c.marks[self.k - 1]

    @property
    def lag(self):
        return self.t - self.b.marks[self.j - 1]

    @property
    def x(self):
        return self.b.marks[self.j] - self.t

    @property
    def y(self):
        return outcome(self.c, self.k)


class Estimate(NamedTuple):
    w: Window
    nc: int
    nb: int
    v: Forecast


def outcome(c, k):
    return min(c.marks[k] - c.marks[k - 1], 550 * MS) if len(c.marks) > k else 550 * MS


def flow(rows, masks, decision=150, require_b=True, minimum=2):
    """Output either an exclusion reason or an eligible decision, without accessing Y."""
    for scene, seq in rows.items():
        low, high = masks[scene[0]]
        marks = Counter(t for x in seq for t in x.marks)
        other = sorted(
            (t, x.line, j, x) for x in seq if x.role != 1 for j, t in enumerate(x.marks, 1)
        )
        times = [r[0] for r in other]
        for c in seq:
            if c.focal is not True:
                continue
            assert c.role == 1
            for k, t in enumerate(c.marks[:4], 1):
                if k == 1:
                    continue
                loc = bisect_left(times, t)
                if marks[t] != 1:
                    yield "C tied"
                elif not loc:
                    yield "no preceding other"
                elif loc > 1 and times[loc - 1] == times[loc - 2]:
                    yield "other tied"
                else:
                    q, _, j, b = other[loc - 1]
                    if b.focal is not False:
                        yield "B status"
                    elif j < minimum or j > 5:
                        yield "B ordinal"
                    elif not 35 * MS <= t - q <= 400 * MS:
                        yield "lag"
                    elif min(b.start, c.start) < low or t + 550 * MS > high:
                        yield "outside mask"
                    elif len(c.marks) > k and c.marks[k] <= t + decision * MS:
                        yield "C already marked"
                    elif require_b and (len(b.marks) <= j or b.marks[j] > t + decision * MS):
                        yield "B pending"
                    elif len(b.marks) > j and b.marks[j] <= t + 35 * MS:
                        yield "B too early"
                    else:
                        yield Window(c, k, b, j)


@lru_cache(maxsize=40000)
def prefix(x, k):
    return tuple(b - a for a, b in zip(x.marks[: k - 1], x.marks[1:k]))


def order(a, b):
    return round(fsum(log(x / y) ** 2 for x, y in zip(a, b, strict=True)), 12)


def distance(a, b):
    parts = [log(a.lag / b.lag) ** 2, abs(a.j - b.j), abs(a.k - b.k)]
    for p, q in [(prefix(a.c, a.k), prefix(b.c, b.k)), (prefix(a.b, a.j), prefix(b.b, b.j))]:
        parts.extend(log(x / y) ** 2 for x, y in zip(reversed(p), reversed(q)))
    return round(fsum(parts), 12), b.c.line, b.k, b.b.line, b.j


def mid(seq):
    v = sorted(seq)
    return 2 * (v[(len(v) - 1) // 2] + v[len(v) // 2])


def clip(t):
    return min(550 * U, max(150 * U, t))


def prediction(w, m, h, nc, nb, group):
    v = Forecast(
        group,
        m,
        4 * w.x - h,
        4 * w.y,
        clip((m + 4 * (w.lag + w.x)) // 2),
        clip(4 * prefix(w.c, w.k)[-1]),
    )
    return Estimate(w, nc, nb, v)


class Library:
    def __init__(self, by, masks, windows, holdout):
        self.base = defaultdict(list)
        self.windows = windows
        self.skip = holdout
        for seq in by.values():
            for x in seq:
                left, right = masks[x.tag]
                if x.focal is None or x.start < left:
                    continue
                for k in range(2, 5 if x.focal else 6):
                    if len(x.marks) < k:
                        continue
                    v = prefix(x, k)
                    room = right - x.marks[k - 1]
                    if x.focal:
                        y = outcome(x, k)
                        if room >= 550 * MS and y > 150 * MS:
                            self.base[True, k].append((x, v, y, room))
                    elif len(x.marks) > k:
                        self.base[False, k].append((x, v, x.marks[k] - x.marks[k - 1], room))

    def eligible(self, w, q):
        return w.c.tag not in self.skip or self.skip[w.c.tag] != self.skip[q.tag]

    def separate(self, w, group):
        cset, bset = [], []
        pc = prefix(w.c, w.k)
        pb = prefix(w.b, w.j)
        for c, v, y, _ in self.base[True, w.k]:
            if self.eligible(w, c):
                cset.append((order(pc, v), c.line, y))
        for b, v, y, room in self.base[False, w.j]:
            if room >= w.lag + 150 * MS and 35 * MS < y - w.lag <= 150 * MS and self.eligible(w, b):
                bset.append((order(pb, v), b.line, y - w.lag))
        if not cset or not bset:
            return None
        a, b = sorted(cset)[:21], sorted(bset)[:21]
        return prediction(
            w, mid(v for _, _, v in a), mid(v for _, _, v in b), len(a), len(b), group
        )

    def shared(self, w, group):
        refs = sorted(
            (q for q in self.windows if self.eligible(w, q.c)), key=lambda q: distance(w, q)
        )[:21]
        if not refs:
            return None
        return prediction(
            w, mid(v.y for v in refs), mid(v.x for v in refs), len(refs), len(refs), group
        )

    def score(self, targets, groups, joint=False):
        fit = self.shared if joint else self.separate
        return [v for w in targets if (v := fit(w, groups[w.c.tag])) is not None]
