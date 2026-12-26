"""Independent receiver bounds by direct arrival-time enumeration on the quick inputs."""

import runpy
import sys
from collections import defaultdict
from decimal import Decimal as D
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
separate = runpy.run_path(str(HERE / "verify_three.py"))
read = separate["reader"]
check = separate["check"]
indexes = separate["indexes"]


def opportunities(tape, bounds):
    unthinned = list(separate["candidates"](tape, bounds))
    for k in ("pool", "stagger", "offset", "joint"):
        last = bounds[0]
        for kind, a, b, c in unthinned:
            if k in ("stagger", "offset") and kind not in ("near", k):
                continue
            if k != "pool" and a.ts <= last:
                continue
            last = a.ts + 10
            yield "common", k, kind, a, b, c
    for k in ("stagger", "offset"):
        for a, b, who, kind, end, cut in read["choose"](tape, bounds, "wearer", k):
            c, status = read["label"](tape, bounds[1], a, b, who, end, cut)
            yield "wait", k, kind, a, b, c


def endpoints(a, b, c, radius):
    # Split the extra 5 ms equally across the two ends of each difference.
    # Work in seconds. Use every high/low combination for all four incoming marks.
    offset = D(0) if radius == "marks" else D(".0075") + D(radius) / 1450
    err = sorted({-offset, offset})

    def timing(ax, az, bx, bz):
        overlap = min(az, bz) - max(ax, bx)
        if overlap >= D(".100"):
            if abs(bx - ax) < D(".150"):
                return "near"
            if abs(bx - ax) <= D(".500"):
                return "offset"
        if D(".150") <= bx - az <= D(".500"):
            return "stagger"
        return "outside"

    possibilities = set()
    orders = set()
    for i, j, k, m in product(err, repeat=4):
        possibilities.add(timing(a.ts + i, a.stop + j, b.ts + k, b.stop + m))
        orders.add(a.ts + i < b.ts + k)
    intervals = {}
    if c is not None:
        local = (
            [c.ts] if radius == "marks" else [c.ts - D(".0075") - D(10) / 1450, c.ts + D(".0075")]
        )
        for feature, idx in zip(("starts", "thirds", "ends"), (0, 2, -1)):
            times = [
                (t - max(a.marks[idx] + u, b.marks[idx] + v)) * 1000
                for u, v, t in product(err, err, local)
            ]
            intervals[feature] = (min(times), max(times))
    return possibilities, all(orders), intervals


def run(root, results):
    saved = indexes(results, "delivery_windows", "clock", "panel", "A")
    counts = indexes(
        results, "delivery_counts", "clock", "panel", "R_m", "feature", "delay_ms", "arm"
    )
    paired = indexes(
        results, "delivery_dates", "clock", "panel", "R_m", "feature", "delay_ms", "control"
    )
    n, m, k = map(len, (saved, counts, paired))
    totals = defaultdict(list)
    for tape, bounds in separate["records"](root):
        for clock, panel, arm, a, b, c in opportunities(tape, bounds):
            row = saved.pop((clock, panel, str(a.id)))
            check(
                row,
                arm=arm,
                B=b.id,
                C=c.id if c else None,
                tag=a.tag,
                immediate=int(tape.index(c) == tape.index(b) + 1) if c else None,
                five=int(c.n == 5) if c else None,
            )
            for radius in ("marks", "0", "5", "10", "20", "30"):
                allowed, first, leads = endpoints(a, b, c, radius)
                ok = allowed == {arm}
                if radius == "20":
                    check(row, stable=int(ok), A_first=int(first))
                    for f in ("starts", "thirds", "ends"):
                        lo, hi = leads.get(f, (None, None))
                        check(row, **{f + "_min_ms": lo, f + "_max_ms": hi})
                for f, delay in product(("starts", "thirds", "ends"), ("0", "100", "250")):
                    s = "missing"
                    if c:
                        lo, hi = leads[f]
                        s = "yes" if lo > D(delay) else "no" if hi <= D(delay) else "uncertain"
                    totals[clock, panel, radius, f, delay, arm].append((ok, first, s, row))
    dates = {}
    for key, entries in totals.items():
        out = counts.pop(key)
        all_cases = [r for ok, first, s, r in entries if s != "missing"]
        kept = [r for ok, first, s, r in entries if ok and s == "yes"]
        robust = [r for r in kept if r["robust"] == "1"]
        # Recount the supplied switches and quality flags. These columns are
        # conditional on the original labels and the original quality screen.
        dates[key] = [{r["tag"] for r in group} for group in (all_cases, kept, robust)]
        check(
            out,
            n=len(entries),
            stable=sum(ok for ok, _, _, _ in entries),
            A_first=sum(ok and first for ok, first, _, _ in entries),
            stable_known=sum(ok and s != "missing" for ok, _, s, _ in entries),
            listed=len(all_cases),
            guaranteed=sum(s == "yes" for _, _, s, _ in entries),
            uncertain=sum(s == "uncertain" for _, _, s, _ in entries),
            ruled_out=sum(s == "no" for _, _, s, _ in entries),
            retained=len(kept),
            robust=len(robust),
        )
        for suffix, group in [("", kept), ("_r", robust)]:
            check(out, **{"previous" + suffix: sum(r["change"] != "NA" for r in group)})
            for field, column in zip(
                ("immediate", "five", "switches", "new_match", "different_ipi"),
                ("immediate", "five", "change", "gain", "ipi"),
            ):
                check(out, **{field + suffix: sum(r[column] == "1" for r in group)})
    for key, group in dates.items():
        if key[-1] == "near":
            continue
        overlap = [len(a & b) for a, b in zip(group, dates[key[:-1] + ("near",)])]
        check(paired.pop(key), listed=overlap[0], retained=overlap[1], robust=overlap[2])
    if saved or counts or paired:
        raise AssertionError("Extra rows")
    print(
        f"Verified the timing of {n} panel rows at all six settings, {m} summaries and {k} paired date counts."
    )


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]) if len(sys.argv) > 2 else HERE / "results")
