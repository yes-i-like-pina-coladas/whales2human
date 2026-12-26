"""Two marks on one sensor. Does not use any C answer time or form."""

from itertools import product
from statistics import median

from records import S
from second_view import delays
from wearer_geometry import GUARDS, Envelope, extremes


def measure(signed, deep, shallow, b):
    """Output in seconds where not otherwise labeled. X is local, Y deep."""
    local = b.local / b.low
    eps = b.mark / 1000
    drift = b.drift / 1000
    # Under a close start, Y cannot be more than .15 s before/after X.
    assert 0.15 + abs(signed) + local + eps + 2 * drift < 1
    vmin = max(0.0, deep - shallow - b.local - 2 * b.depth_error)
    weak = signed + vmin / b.high - local - 2 * eps - drift
    bhat = (signed + vmin / b.high - local - 0.15 - drift) / 2
    distance = max(0.0, signed + vmin / b.high - 0.15 - 2 * eps - drift) * b.low
    return dict(
        bound_ms=weak * 1000, excluded=weak >= 0.15, limit_ms=1000 * bhat, other_path_m=distance
    )


def paired(g, deep, shallow, b):
    return [measure(signed, deep, shallow, b) for signed in (-g, g)]


def analyze(out, source, pairs, raw):
    configs = [
        Envelope(e, d, mark, k, *v)
        for mark, e, d, k, v in product(
            (0, 2, 5, 10, 15, 25), (5, 10, 20), (5, 20), (5, 20), ((1450, 1550), (1400, 1600))
        )
    ]
    for line, (a, b, _, _) in pairs.items():
        first = a[:2]
        second = b[:2]
        for tag, cue, shift in [("090a", first, -4789), ("090b", second, -3340)]:
            gap = (cue[1].t - cue[0].t) / S
            compare = {"first": gap}
            if tag == "090b":
                delay = [median(delays(x, y)) for x, y in zip(first, second)]
                compare["center"] = (first[1].t - first[0].t + delay[1] - delay[0]) / S
            for half in GUARDS:
                n, _, hi = extremes(raw[tag], cue[0].t, half)
                m, lo, _ = extremes(raw["090c"], cue[0].t + shift * S, half)
                for mode, g in compare.items():
                    key = "source line tag timing half_s"
                    data = (source, line, tag, mode, half)
                    xa, xb = paired(g, lo, hi, Envelope())
                    out.put(
                        "depth_gap",
                        key
                        + " gap_ms shallow_n deep_n shallow_max deep_min "
                        + "A_local_ms B_local_ms excludes_both limit_ms other_path_m",
                        *data,
                        g * 1000,
                        n,
                        m,
                        hi,
                        lo,
                        xa["bound_ms"],
                        xb["bound_ms"],
                        xa["excluded"] and xb["excluded"],
                        min(xa["limit_ms"], xb["limit_ms"]),
                        min(xa["other_path_m"], xb["other_path_m"]),
                    )
                    count = 0
                    bounds = []
                    for cfg in configs:
                        x, y = paired(g, lo, hi, cfg)
                        both = x["excluded"] and y["excluded"]
                        bounds.append(min(x["bound_ms"], y["bound_ms"]))
                        count += both
                        out.put(
                            "depth_alternates",
                            key
                            + " local_m depth_error_m mark_ms drift_ms low high "
                            + "A_local_ms B_local_ms excludes_both",
                            *data,
                            cfg.local,
                            cfg.depth_error,
                            cfg.mark,
                            cfg.drift,
                            cfg.low,
                            cfg.high,
                            x["bound_ms"],
                            y["bound_ms"],
                            both,
                        )
                    out.put(
                        "depth_grid",
                        key + " settings exclusions min_ms max_ms",
                        *data,
                        len(bounds),
                        count,
                        min(bounds),
                        max(bounds),
                    )
