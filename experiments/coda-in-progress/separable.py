"""Pre-response screen for a joint forecast distinct from four simpler forecasts.

Use --check results to replay the saved prefixes, or --arrivals for a new one.
All times are in milliseconds. There is deliberately no third-whale outcome input.
"""

import argparse
import csv
from fractions import Fraction as Q
import io
from itertools import combinations
from pathlib import Path

HALF = Q(1, 2)
RIVALS = ("own", "A", "B", "add")


def distances(a0, b0, a, b):
    return abs(a0 - b0), abs(a - b0), abs(a0 - b), abs(a - b)


def moves(ds, w):
    """Signed changes before multiplication by the weight."""
    p, a, b, t = ds if w is None else [max(0, w - d) for d in ds]
    return (0, a - p, b - p, a + b - 2 * p, t - p)


def differences(ds, w):
    *others, joint = moves(ds, w)
    return [joint - r for r in others]


def best(ds):
    """Earliest maximum of the minimum absolute linear pieces, without clipping."""
    points = sorted(set([Q(0), *ds]))
    widths = set(points)
    for left, right in zip(points, points[1:]):
        vals = list(zip(differences(ds, left), differences(ds, right)))
        signed = vals + [(-u, -v) for u, v in vals]
        for (u, v), (x, y) in combinations(signed, 2):
            f = u - x
            g = v - y
            if f * g < 0:
                widths.add(left + (right - left) * Q(f, f - g))
    result, negative = max((min(map(abs, differences(ds, w))), -w) for w in widths)
    return result, -negative


def show(v):
    return f"{float(v):.8f}"


def ties(ds):
    return ",".join(name for name, v in zip(RIVALS, ds) if not v) or "-"


def screen(times, base, floor, cap, width=Q(150), weight=HALF, h=Q(5), u=Q(5)):
    if not (
        0 <= floor <= cap
        and 0 <= weight <= 1
        and h >= 0
        and u >= 0
        and (width is None or width >= 0)
    ):
        raise ValueError("Check limits, gain or uncertainties.")
    if max(times[2:]) > 0:
        raise ValueError("Both measured partner clicks must have occurred by the decision.")
    ds = distances(*times)
    moves_ms = [weight * d for d in moves(ds, width)]
    pred = [base + m for m in moves_ms]
    scored = [min(cap, max(floor, v)) for v in pred]
    raw = [abs(x - pred[-1]) for x in pred[:-1]]
    sep = [abs(x - scored[-1]) for x in scored[:-1]]
    # Each feature can move by <= 2u. Before clipping, terms in common cancel.
    raw_guards = [weight * n * u for n in (4, 4, 4, 8)]
    radii = [weight * n * u for n in (0, 4, 4, 8, 4)]
    safe = [floor + e <= v <= cap - e for v, e in zip(pred, radii)]
    guards = [r if safe[i] and safe[-1] else radii[i] + radii[-1] for i, r in enumerate(raw_guards)]
    lower = max(Q(0), min(x - r for x, r in zip(sep, guards)))
    return dict(
        feature="separation" if width is None else "overlap",
        width_ms="-" if width is None else show(width),
        weight=show(weight),
        **{key + "_ms": show(v) for key, v in zip((*RIVALS, "joint"), scored)},
        raw_ties=ties(raw),
        ties=ties(sep),
        raw_gap_ms=show(min(raw)),
        gap_ms=show(min(sep)),
        distinct=int(min(sep) > 0),
        center_safe=int(min(sep) > 2 * h),
        arrival_lower_ms=show(lower),
        certified=int(lower > 2 * h),
    )


def series(folder):
    with (folder / "opportunities.tsv").open() as fp:
        for r in csv.DictReader(fp, delimiter="\t"):
            if r["scorable"] != "1":
                continue
            times = tuple(Q(r[name + "_ms"]) for name in ("prior_A", "prior_B", "now_A", "now_B"))
            for width in (None, Q(150)):
                row = screen(times, Q(r["own_ms"]), Q(r["floor_ms"]), Q(r["cap_ms"]), width)
                yield dict(**{k: r[k] for k in ("source", "tag", "A", "B", "C", "starts")}, **row)


def limits(folder):
    with (folder / "opportunities.tsv").open() as fp:
        for r in csv.DictReader(fp, delimiter="\t"):
            if r["scorable"] != "1":
                continue
            ds = distances(
                *(Q(r[name + "_ms"]) for name in ("prior_A", "prior_B", "now_A", "now_B"))
            )
            v, w = best(ds)
            yield dict(
                **{k: r[k] for k in ("source", "tag", "A", "B", "C", "starts")},
                width_ms=show(w),
                max_half_ms=show(v * HALF),
                max_unit_ms=show(v),
                half_above_10=int(v * HALF > 10),
                unit_above_10=int(v > 10),
            )


def audit(folder, check):
    for name, run in (("separable", series), ("width_limits", limits)):
        rows = list(run(folder))
        body = io.StringIO()
        out = csv.DictWriter(body, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
        out.writeheader()
        out.writerows(rows)
        path = folder / (name + ".tsv")
        if check:
            if path.read_text() != body.getvalue():
                raise ValueError(name + " mismatch")
        else:
            with path.open("w", newline="") as dst:
                dst.write(body.getvalue())
        print(name, len(rows), "checked" if check else "written")
        if name == "separable":
            for source in ("S19A", "S01"):
                for feature in ("separation", "overlap"):
                    p = [x for x in rows if x["source"] == source and x["feature"] == feature]
                    print(source, feature, sum(x["distinct"] for x in p), "distinct of", len(p))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument(
        "--arrivals",
        type=Q,
        nargs=4,
        metavar=("A0", "B0", "A", "B"),
        help="predicted then measured second arrivals, relative to decision",
    )
    mode.add_argument("--check", type=Path, help="read-only replay from saved prefixes")
    mode.add_argument("--write", type=Path, help="generate the two result tables")
    cli.add_argument("--base", type=Q, help="prior C forecast, required with --arrivals")
    cli.add_argument("--floor", type=Q, default=0)
    cli.add_argument("--cap", type=Q, default=1000)
    cli.add_argument("--width", type=Q, default=150)
    cli.add_argument("--weight", type=Q, default=HALF)
    cli.add_argument("--mark-error", type=Q, default=5)
    cli.add_argument("--arrival-error", type=Q, default=5)
    args = cli.parse_args()
    if args.arrivals:
        if args.base is None:
            cli.error("--base required with --arrivals")
        output = screen(
            args.arrivals,
            args.base,
            args.floor,
            args.cap,
            args.width,
            args.weight,
            args.mark_error,
            args.arrival_error,
        )
        print("Times in ms. The rule must be fixed before scoring a response.")
        for k, v in output.items():
            print(k, v)
        v, w = best(distances(*args.arrivals))
        print("Upper bound on the gap across widths, before clipping", show(v * args.weight))
    else:
        audit(args.check or args.write, args.check is not None)
