"""Build opportunities before reading later outcomes, then label first C onsets."""

from collections import Counter
from dataclasses import dataclass
from itertools import pairwise

from records import DAYINDEX, GROUP, MS, PRIMARY, S, Train

ARMS = ("near", "stagger", "offset")
ROLES = ("wearer", "prior")


def arm(a, b, delta=0):
    lag = b.t - a.t + delta
    shared = min(a.end - b.t - delta, b.duration)
    if 0 < lag < 150 * MS and shared >= 100 * MS:
        return "near"
    if 150 * MS <= b.t + delta - a.end <= 500 * MS:
        return "stagger"
    if 150 * MS <= lag <= 500 * MS and shared >= 100 * MS:
        return "offset"


def copy_or_share(a, b):
    if (
        abs(a.t - b.t) <= 2 * S
        and a.n == b.n
        and a.full
        and b.full
        and all(abs(dx - dy) <= 10 * MS for dx, dy in zip(a.gaps, b.gaps))
    ):
        return "copy"
    if any(abs(x - y) <= 2 * MS for x in a.clicks for y in b.clicks):
        return "shared"


def recent(rows):
    if rows:
        last = rows[-1]
        if len(rows) < 2 or rows[-2].t != last.t:
            return last


def past_form(tl, a, who, seconds=10):
    c = recent([x for x in tl.before(a, seconds) if x.who == who])
    if c and c.full and c.end < a.t:
        return c


def pair_failure(tl, a, b):
    if a.scene != b.scene:
        return "boundary"
    if tl.tied(a) or tl.tied(b):
        return "tied"
    if a.focal is None or b.focal is None or a.who == b.who:
        return "role"
    if not a.full or not b.full:
        return "partial"


@dataclass(frozen=True)
class Window:
    a: Train
    b: Train
    who: int
    kind: str
    time: int
    span: int

    @property
    def tag(self):
        return self.a.tag

    @property
    def group(self):
        return next(GROUP[t] for t in PRIMARY if t[:3] == self.tag[:3])

    @property
    def order(self):
        return (DAYINDEX[self.tag[:3]], self.tag, self.time, self.a.t, self.a.line)

    @property
    def stop(self):
        return self.time + self.span


def role_at(tl, a, b, role):
    if role == "wearer":
        if not (a.focal or b.focal):
            return 1
    elif role == "prior":
        c = recent([x for x in tl.before(a) if x.who not in (a.who, b.who) and x.focal is not None])
        if c:
            return c.who
    else:
        raise ValueError(role)


def guard(tl, w):
    a, b = w.a, w.b
    for x in tl.segment(a.t - max(10 * S, tl.longest), w.time):
        if x.who != w.who or (w.who != 1 and x.scene != a.scene):
            continue
        if x.t < a.t:
            if x.end >= a.t or (not x.full and x.t >= a.t - 10 * S):
                return "prior_active"
            continue
        if x.t <= b.t:
            return "through_b"
        if x.t <= max(a.end, b.end):
            return "during"
        return "guard"


def fits(w, wear):
    on, off = wear[w.tag]
    return on + 30 * S <= w.a.t and w.stop + 4 * S <= off


def opportunities(tags, wear, role, margin=1, horizon=10, roster=PRIMARY):
    kept = []
    flow = Counter()
    for tag in roster:
        tl = tags[tag]
        for a, b in pairwise(tl.calls):
            reason = pair_failure(tl, a, b)
            if reason:
                flow["all", reason] += 1
                continue
            k = arm(a, b)
            if not k:
                flow["all", "different_time"] += 1
                continue
            who = role_at(tl, a, b, role)
            if who is None:
                flow[k, "no_C"] += 1
                continue
            time = b.t + 200 * MS if margin == "fast" else max(a.end, b.end) + margin * S
            w = Window(a, b, who, k, time, horizon * S)
            reason = "attachment" if not fits(w, wear) else copy_or_share(a, b) or guard(tl, w)
            flow[k, reason or "kept"] += 1
            if reason is None:
                kept.append(w)
    return sorted(kept, key=lambda w: w.order), flow


def first_windows(ws, control=None):
    limit = {}
    out = []
    for w in sorted(ws, key=lambda w: w.order):
        if control and w.kind not in ("near", control):
            continue
        if w.tag not in limit or w.a.t > limit[w.tag]:
            out.append(w)
            limit[w.tag] = w.stop
    return out


@dataclass(frozen=True)
class Label:
    status: str
    c: Train | None = None
    next_at_cutoff: bool = False
    next_after_b: bool = False

    @property
    def five(self):
        return int(self.c.n == 5) if self.c is not None else None


def read_answer(tl, wear, w):
    later = tl.segment(w.time + 1, w.stop)
    for i, x in enumerate(later):
        if x.scene != w.a.scene:
            return Label("boundary")
        if x.who != w.who:
            continue
        if tl.tied(x):
            return Label("tied")
        if not x.full:
            return Label("partial")
        if x.end > wear[w.tag][1]:
            return Label("off")
        return Label(
            "five" if x.n == 5 else "other", x, i == 0, tl.pos[x.line] == tl.pos[w.b.line] + 1
        )
    return Label("unlisted")


def isolated(tags, wear, pairs):
    out = []
    for tag in PRIMARY:
        tl = tags[tag]
        block = [w for w in pairs if w.tag == tag]
        for x in tl.calls:
            if x.focal is not False or not x.full or tl.tied(x):
                continue
            w = Window(x, x, 1, "solo", x.end + S, 10 * S)
            if not fits(w, wear) or guard(tl, w):
                continue
            if any(
                y != x and (y.t >= x.t - S or y.end >= x.t)
                for y in tl.segment(x.t - max(tl.longest, S), w.time)
            ):
                continue
            if any(w.stop >= z.a.t and z.stop >= w.a.t for z in block):
                continue
            out.append(w)
    return first_windows(out)


def nearest(near, controls, can_use):
    """Match without replacement. Never use follow-up information."""
    used = set()
    out = []
    possible = 0
    for x in near:
        eligible = [y for y in controls if can_use(x, y)]
        possible += bool(eligible)
        pool = [y for y in eligible if y not in used]
        if pool:
            y = min(pool, key=lambda z: (abs(x.a.t - z.a.t), z.a.line))
            out.append((x, y))
            used.add(y)
    return possible, out
