"""Can two starting intervals help predict the next interval made by C?

Usage: python3 -S first_interval.py CODAS_CSV DEPLOYMENTS_CSV
See first-interval-plan.md. Pinned inputs. Decimal clocks in milliseconds.
"""

import sys
from dataclasses import dataclass
from decimal import Decimal as D
from itertools import product
from pathlib import Path

import credit
import first_weight

V = D("1.45")
Q = credit.Q


def display(value):
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return str(int(value))
    if isinstance(value, D):
        return f"{value:.6f}"
    return str(value)


def show(*items):
    print(*map(display, items), sep="\t")


def bounds(mark, issue):
    """Time before an emission at issue, allowing location and marking uncertainty."""
    return issue - mark - 15 - 30 / V, issue - mark + 15 + 20 / V


def available(a2, b2, c1, elapsed, lag):
    # Avoid division at the eligibility boundary.
    return (c1 + elapsed - max(a2, b2) - lag - 15) * V > 30


def assured(c_gap, elapsed):
    return (c_gap - elapsed - 15) * V > 10


@dataclass(frozen=True)
class Case:
    arm: str
    a: object
    b: object
    c: object
    prev: object
    clean: bool
    direct: bool

    def qualifies(self, t, lag):
        return self.c.gaps[0] > t and available(
            self.a.times[1], self.b.times[1], self.c.start, t, lag
        )

    def errors(self, t, back=False):
        a, b = self.a.gaps[0], self.b.gaps[0]
        prior = self.prev.gaps[0] if self.prev else None
        guesses = (a, b, (a + b) / 2, prior)
        obs = self.c.gaps[0]
        if back:
            if prior is None:
                raise ValueError("no prior")
            guesses = guesses[:3] + (None,)
            t = 0
            obs = prior
        return tuple(abs(max(t, g) - obs) if g is not None else None for g in guesses)


def earlier(data, a):
    rows = sorted(
        (
            r
            for r in data
            if r.tag == a.tag and r.scene == a.scene and r.wearer and 0 < a.start - r.start <= 10000
        ),
        key=lambda r: r.start,
    )
    if not rows or len(rows) >= 2 and rows[-2].start == rows[-1].start:
        return None
    if rows[-1].complete and rows[-1].end < a.start:
        return rows[-1]


def errors(cases, t, back=False):
    if not cases:
        return (None,) * 8
    values = [c.errors(t, back) for c in cases]
    avgs = tuple(sum(col) / len(col) if None not in col else None for col in zip(*values))
    a, b, m, h = avgs
    gains = (a - m, b - m, None if h is None else h - m)
    wins = sum(m < min(a, b) for a, b, m, _ in values)
    return (*avgs, *gains, wins)


def summary(name, cohort, t, lag):
    ready = {}
    for arm in ("near", name):
        n, listed, post = cohort[arm]
        waiting = [q for q in post if q.c.gaps[0] > t]
        keep = ready[arm] = [q for q in waiting if q.qualifies(t, lag)]
        show(
            "FLOW",
            name,
            arm,
            t,
            lag,
            n,
            listed,
            len(post),
            len(waiting),
            len(keep),
            sum(assured(q.c.gaps[0], t) for q in keep),
        )
    for label, test in (
        ("all", lambda q: True),
        ("061b", lambda q: q.a.tag == "061b"),
        ("immediate", lambda q: q.direct),
        ("clean", lambda q: q.clean),
        ("omit", lambda q: q.a.line not in (558, 582)),
        ("assured", lambda q: assured(q.c.gaps[0], t)),
        ("prior", lambda q: bool(q.prev)),
        ("earlier_target", lambda q: bool(q.prev)),
    ):
        sub = {k: [q for q in v if test(q)] for k, v in ready.items()}
        days = {k: {q.a.tag for q in v} for k, v in sub.items()}
        common = days["near"] & days[name]
        for k, selected in sub.items():
            show(
                "MAE",
                name,
                k,
                t,
                lag,
                label,
                len(selected),
                len(days[k]),
                len(common),
                *errors(selected, t, label == "earlier_target"),
            )
            if label != "earlier_target":
                estimates = first_weight.optimize(
                    [(q.a.gaps[0], q.b.gaps[0], q.c.gaps[0]) for q in selected], t
                )
                show(
                    "WEIGHT",
                    name,
                    k,
                    t,
                    lag,
                    label,
                    len(selected),
                    estimates[0],
                    *(f"{float(z):.6f}" if z is not None else None for z in estimates[1:5]),
                    estimates[5],
                )


def reports(data, wear):
    shared = {(i, k) for group in credit.components(data, 2) for i, k in group}
    show(
        "CASE",
        "panel",
        "arm",
        "tag",
        "A",
        "B",
        "C",
        "direct",
        "clean",
        "prev",
        "A_gap",
        "B_gap",
        "C_gap",
        "prev_gap",
        "latest_of_A2_B2_min_before_C1",
        "at_start",
        "at_200",
        "at_start_lag100",
        "at_200_lag100",
        "C2_ahead_200",
    )
    show(
        "FLOW",
        "panel",
        "arm",
        "elapsed",
        "lag",
        "windows",
        "listed",
        "post",
        "waiting",
        "ready",
        "C2_ahead",
    )
    show(
        "MAE",
        "panel",
        "arm",
        "elapsed",
        "lag",
        "subset",
        "n",
        "dates",
        "shared",
        "A",
        "B",
        "midpoint",
        "prior",
        "gain_A",
        "gain_B",
        "gain_prior",
        "beats_both",
    )
    show(
        "WEIGHT",
        "panel",
        "arm",
        "elapsed",
        "lag",
        "subset",
        "n",
        "fraction_A",
        "best",
        "gain_A",
        "gain_B",
        "individual",
        "knots",
    )
    for panel in ("stagger", "offset"):
        rows = list(Q.panel(data.values(), wear, panel, True))
        cohort = {}
        for arm in ("near", panel):
            group = [r for r in rows if r[0] == arm]
            listed = [r for r in group if r[3]]
            selected = []
            for _, a, b, c, k in listed:
                if c.start <= b.start:
                    continue
                prev = earlier(data.values(), a)
                clean = not any((row.line, j) in shared for row in (a, b, c) for j in (1, 2))
                q = Case(arm, a, b, c, prev, clean, k == 0)
                selected.append(q)
                show(
                    "CASE",
                    panel,
                    arm,
                    a.tag,
                    a.line,
                    b.line,
                    c.line,
                    q.direct,
                    q.clean,
                    prev.line if prev else None,
                    *(r.gaps[0] if r else None for r in (a, b, c, prev)),
                    bounds(max(a.times[1], b.times[1]), c.start)[0],
                    *(q.qualifies(t, lag) for lag in (0, 100) for t in (0, 200)),
                    assured(c.gaps[0], 200),
                )
            cohort[arm] = (len(group), len(listed), selected)
        for t, lag in product((200, 0), (0, 100)):
            summary(panel, cohort, t, lag)


def triple_edits(data):
    """Vary the six local groups of trains. Never move a mark in time."""
    possible = {i for group in credit.components(data, 10) for i in group}
    show(
        "EARLY",
        "A",
        "lost",
        "A_gap",
        "B_gap",
        "C_gap",
        "C_minus_A",
        "C_minus_B",
        "B2_before_C1_low",
        "B2_before_C1_high",
        "B2_before_C2_low",
        "B2_before_C2_high",
        "both2_before_C1_low",
        "both2_before_C1_high",
        "both2_before_C2_low",
        "both2_before_C2_high",
    )
    for line in credit.TRIPLES:
        contested = sorted(k for k in possible if line <= k[0] <= line + 2)
        for bits in product((0, 1), repeat=len(contested)):
            removed = [k for k, flag in zip(contested, bits) if flag]
            sub = credit.award(data, removed, None)
            if sub is None:
                raise ValueError("unsupported subset")
            a, b, c = (sub[line + j] for j in range(3))
            note = ",".join(f"{r}.{j}" for r, j in removed) or "-"
            intervals = [
                bounds(mark, t)
                for mark in (b.times[1], max(a.times[1], b.times[1]))
                for t in c.times[:2]
            ]
            x, y, z = (r.gaps[0] for r in (a, b, c))
            show(
                "EARLY",
                line,
                note,
                x,
                y,
                z,
                z - x,
                z - y,
                *(v for lo, hi in intervals for v in (lo, hi)),
            )


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    data, wear = credit.read(*map(Path, sys.argv[1:]))
    reports(data, wear)
    triple_edits(data)
