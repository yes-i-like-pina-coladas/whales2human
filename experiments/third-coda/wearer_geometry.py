"""Conditional test of the b+c -> a wearer assignment, with moving receivers."""

from dataclasses import dataclass
from itertools import product
from statistics import median

import numpy as np

from detections import OTHERS
from records import S
from second_view import delays

GUARDS = (10, 30, 60, 120, 300, 600)


@dataclass(frozen=True)
class Envelope:
    local: float = 10
    depth_error: float = 5
    mark: float = 5
    drift: float = 5
    low: float = 1450
    high: float = 1550


def bounds(D, initial, deep, shallow, b):
    """Seconds in and out, except where specified. D is the sum of two elapsed times."""
    error = b.mark / 1000
    drift = b.drift / 1000
    own = 2 * b.local / b.low
    # Covers both the time of production at c and the direct arrival at a.
    lower = initial + D - own - 3 * error - 2 * drift - 0.15
    upper = initial + error + drift
    assert min(lower, initial - error - drift) >= -1 and max(upper, lower) <= 1
    vertical = max(0.0, deep - shallow - 2 * b.depth_error - b.local)
    earliest = D + vertical / b.high - own
    smallest = earliest - 4 * error - drift
    error_budget = earliest - 0.15
    critical = max(0.0, (0.15 - D + own + 4 * error + drift) * b.high)
    return dict(
        local_low=lower,
        local_high=upper,
        min_vertical_m=vertical,
        lower_ms=smallest * 1000,
        excludes=smallest >= 0.15,
        total_error_limit_ms=1000 * error_budget,
        mark_limit_ms=1000 * (error_budget - drift) / 4,
        vertical_needed_m=critical,
    )


def extremes(raw, t, g):
    """Outward rounding in 0.1 s bins for both sensors."""
    assert raw["fs"].item() == 10
    p = raw["p"].ravel()
    lo = (t - g * S) * 10 // S
    hi = ((t + g * S) * 10 + S - 1) // S
    assert 0 <= lo <= hi < len(p)
    v = p[lo : hi + 1]
    if not (np.isfinite(v) & (v >= -5) & (v <= 1300)).all():
        raise ValueError(f"unusable depth inside {lo}:{hi}")
    return len(v), float(v.min()), float(v.max())


def pressure(out, source, line, at, raw):
    spans = {}
    for g in GUARDS:
        a = extremes(raw["090a"], at, g)
        c = extremes(raw["090c"], at + S * OTHERS["090a"]["090c"], g)
        out.put(
            "wearer_guard",
            "source line half_s samples_a shallow_min shallow_max samples_c deep_min deep_max",
            source,
            line,
            g,
            *a,
            *c,
        )
        spans[g] = (c[1], a[2])
    return spans


def observed(a, b, mode, x):
    """No b offset needed. Use differences on each recorder separately."""
    d = [delays(i, j) for i, j in zip(a, b, strict=True)]
    r = [v[0] if mode == "first" else median(v) for v in d]
    y = 1 - x
    return ((a[x].t - a[y].t) + (r[x] - r[2])) / S, (a[y].t - a[0].t) / S


def rows_for(a, b, mode, deep, shallow, budget):
    for x, name in enumerate(("A", "B")):
        D, initial = observed(a, b, mode, x)
        yield name, D, bounds(D, initial, deep, shallow, budget)


def analyze(out, source, pairs, raw):
    grid = [
        Envelope(e, d, mark, k, *v)
        for mark, e, d, k, v in product(
            (0, 2, 5, 10, 15, 25), (5, 10, 20), (5, 20), (5, 20), ((1450, 1550), (1400, 1600))
        )
    ]
    for line, (a, b, _, _) in pairs.items():
        spans = pressure(out, source, line, a[0].t, raw)
        for mode in ("first", "center"):
            for guard, (deep, shallow) in spans.items():
                for x, D, values in rows_for(a, b, mode, deep, shallow, Envelope()):
                    out.put(
                        "wearer_bound",
                        "source line mode half_s b_sender D_ms deep_min shallow_max "
                        + " ".join(values),
                        source,
                        line,
                        mode,
                        guard,
                        x,
                        1000 * D,
                        deep,
                        shallow,
                        *values.values(),
                    )
                wins = []
                for cfg in grid:
                    results = list(rows_for(a, b, mode, deep, shallow, cfg))
                    weakest, _, r = min(results, key=lambda t: t[2]["lower_ms"])
                    wins.append((r["excludes"], r["lower_ms"]))
                    out.put(
                        "wearer_grid",
                        "source line mode half_s local_m depth_error_m mark_ms drift_ms low high "
                        + "weaker_b_sender bound_A_ms bound_B_ms excludes_both",
                        source,
                        line,
                        mode,
                        guard,
                        cfg.local,
                        cfg.depth_error,
                        cfg.mark,
                        cfg.drift,
                        cfg.low,
                        cfg.high,
                        weakest,
                        results[0][2]["lower_ms"],
                        results[1][2]["lower_ms"],
                        r["excludes"],
                    )
                out.put(
                    "wearer_grid_totals",
                    "source line mode half_s scenarios excluded min_ms max_ms",
                    source,
                    line,
                    mode,
                    guard,
                    len(wins),
                    sum(t[0] for t in wins),
                    min(t[1] for t in wins),
                    max(t[1] for t in wins),
                )
