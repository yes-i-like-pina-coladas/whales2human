"""Conditional negative timing test independent of caller position. See causal-path-plan.md."""

import sys
from decimal import Decimal as D
from pathlib import Path

import credit
import paths061 as water

Q = credit.Q
PAIR = "A1_B1 A2_B1 Aend_B1 B1_A1 B2_A1 Bend_A1".split()
RESPONSE = "starts_C1 gaps_C1 ends_C1 starts_C2 gaps_C2 ends_C2 Aend_C1 Bend_C1 B2_C1".split()
KEYS = PAIR + RESPONSE
DELAYS = (0, 50, 100, 150, 200, 250)
ARMS = ("near", "stagger", "offset")


def cap(t, stim, d, echo=D(0)):
    """Maximum feasible latency in ms. A negative value excludes this edge."""
    u = echo - water.span_limit(stim, t)
    # Sound at >=1.45 m/ms. Responder and recorder speed <=0.015 m/ms.
    return (D("1.45") * u + D("0.015") * abs(u) + d) / D("1.435")


def limits(a, b, c, d, echo=D(0)):
    def at(t, train):
        return [cap(t, train[j], d, echo) for j in (0, 1, -1)]

    values = at(b[0], a) + at(a[0], b)
    if c is not None:
        for t in c[:2]:
            values.extend(min(x, y) for x, y in zip(at(t, a), at(t, b)))
        values.extend(cap(c[0], x, d, echo) for x in (a[-1], b[-1], b[1]))
    return dict(zip(KEYS, values))


def pool(data, wear):
    for tag in Q.PRIMARY:
        tape = sorted([x for x in data.values() if x.tag == tag], key=lambda x: (x.start, x.line))
        for cut, a, b, arm in Q.eligible(tape, wear[tag], True):
            yield arm, a, b, Q.first_c(tape, wear[tag][1], a, cut, True)


def totals(d, arm, phase, items):
    keys = PAIR if phase == "pairs" else RESPONSE
    negatives = [sum(r[k] < 0 for r in items) for k in keys]
    if phase == "pairs":
        negatives.append(sum(r["A2_B1"] < 0 and r["B2_A1"] < 0 for r in items))
    print("NEG", d, arm, phase, len(items), *negatives, sep="\t")
    key = "A1_B1" if phase == "pairs" else "starts_C1"
    print(
        "LAGS",
        d,
        arm,
        phase,
        len(items),
        *(sum(r[key] < k for r in items) for k in DELAYS),
        sep="\t",
    )


def report(root):
    data, wear, p, _ = water.read(root)
    cases = list(pool(data, wear))
    optional = {u for group in credit.components(data, 10) for u in group}
    print("FIRST", "d", "arm", "tag", "A", "B", "C", "phase", "active_at_B", *KEYS, sep="\t")
    print("NEG", "d", "arm", "pairs", "n", *PAIR, "neither_interval", sep="\t")
    print("NEG", "d", "arm", "before_or_after", "n", *RESPONSE, sep="\t")
    print("LAGS", "d", "arm", "phase", "n", *DELAYS, sep="\t")
    print("WORST", "d", "A", "guard", "sets", *KEYS, sep="\t")
    for d in (20, 0, 30):
        groups = {(k, s): [] for k in ARMS for s in ("pairs", "before", "after")}
        for arm, a, b, c in cases:
            vals = limits(a.times, b.times, c.times if c else None, d)
            groups[arm, "pairs"].append(vals)
            phase = active = reply = "NA"
            if c is not None:
                phase = "before" if c.start < b.start else "after"
                groups[arm, phase].append(vals)
                reply = c.line
                if phase == "before":
                    active = int(c.end >= b.start)
            water.put(
                "FIRST",
                d,
                arm,
                a.tag,
                a.line,
                b.line,
                reply,
                phase,
                active,
                *(vals.get(k, "NA") for k in KEYS),
            )
        for (arm, phase), items in groups.items():
            totals(d, arm, phase, items)
        for low, high in water.BLOCKS:
            if low not in water.STARTS:
                continue
            line = water.STARTS[low]
            calls = [data[i] for i in range(low, high + 1)]
            for h in (0, 1, 10, 30, 60):
                if h:
                    _, bb, _, _ = water.windows(calls, h)
                    if not water.covered("061b", bb, wear):
                        raise ValueError("outside recording limits")
                    echo = 2 * water.depths(p, bb)[1] / water.EFFECTIVE
                else:
                    echo = D(0)
                changes = [
                    limits(*trains, d, echo) for trains in water.scenarios(data, line, optional)
                ]
                water.put(
                    "WORST", d, line, h, len(changes), *(max(r[k] for r in changes) for k in KEYS)
                )


if __name__ == "__main__":
    report(Path(sys.argv[1]))
