"""Which marked examples survive uncertain travel time to the proposed listener?"""

from dataclasses import dataclass
from itertools import product

import fixed
from quality import audit
from records import MS, S
from rhythm import reader
from windows import ARMS, first_windows, past_form

SPEED = 1450
CUES = ("starts", "thirds", "ends")


def timing(a, b, kind, radius):
    """Sufficient margins for the original class, allowing near starts in either order."""
    delta = b.t - a.t
    share = min(a.end, b.end) - b.t
    if kind == "near":
        strict = 150 * MS - delta
        inclusive = share - 100 * MS
    elif kind == "offset":
        strict = None
        inclusive = min(share - 100 * MS, delta - 150 * MS, 500 * MS - delta)
    elif kind == "stagger":
        silence = b.t - a.end
        strict = None
        inclusive = min(silence - 150 * MS, 500 * MS - silence)
    else:
        raise ValueError(kind)
    limit = min(inclusive, strict) if strict is not None else inclusive
    radius_limit = (limit - 15 * MS) * SPEED / (2 * S)
    tolerance = 0 if radius is None else 15 * MS * SPEED + 2 * radius * S
    ok = inclusive * SPEED >= tolerance and (strict is None or strict * SPEED > tolerance)
    return ok, delta * SPEED > tolerance, radius_limit


def lead(a, b, c, feature, radius):
    """Return exact numerator bounds in ticks times sound speed for comparison."""
    if c is None:
        return None
    j = CUES.index(feature)
    observed = c.t - max(a.clicks[(0, 2, -1)[j]], b.clicks[(0, 2, -1)[j]])
    if radius is None:
        return observed * SPEED, observed * SPEED
    return (observed - 15 * MS) * SPEED - (radius + 10) * S, (
        observed + 15 * MS
    ) * SPEED + radius * S


def state(interval, delay):
    if interval is None:
        return "missing"
    lo, hi = interval
    if lo > delay * MS * SPEED:
        return "yes"
    return "no" if hi <= delay * MS * SPEED else "uncertain"


@dataclass
class Entry:
    tag: str
    arm: str
    stable: bool
    first: bool
    status: str
    immediate: bool | None
    five: int | None
    change: bool | None
    gain: bool | None
    clean: bool
    separate: bool | None


def survey(out, p, path, other):
    codes = reader(path)
    screen = audit(p.tags, other)
    pool = fixed.choose(p.tags, p.wear)
    panels = {("common", "pool"): pool}
    for control in ARMS[1:]:
        panels["common", control] = first_windows(pool, control)
        panels["wait", control] = p.retained["wearer", control]
    panels["common", "joint"] = first_windows(pool)
    labels = {w: fixed.label(p.tags[w.tag], p.wear, w) for w in pool}
    detail = {}
    for clock, control in panels:
        for w in panels[clock, control]:
            if w in detail:
                continue
            hit = labels[w] if clock == "common" else p.answers[w]
            flags, _ = screen(w, hit)
            prev = past_form(p.tags[w.tag], w.a, 1)
            z, t, x, y = map(codes, (prev, hit.c, w.a, w.b))
            changed = z != t if z and t else None
            gained = (z not in (x, y) and t in (x, y)) if z and t and x and y else None
            detail[w] = hit, prev, changed, gained, flags["robust"], flags["ipi_ABC"]
    for (clock, control), ws in panels.items():
        arms = ARMS if control in ("joint", "pool") else ("near", control)
        for radius, feature, delay in product((None, 0, 5, 10, 20, 30), CUES, (0, 100, 250)):
            entries = []
            for w in ws:
                hit, prev, changed, gained, quality, ipi = detail[w]
                a, b, c = w.a, w.b, hit.c
                ok, first, rmax = timing(a, b, w.kind, radius)
                verdict = state(lead(a, b, c, feature, radius), delay)
                immediate = hit.next_after_b if c else None
                entries.append(
                    Entry(
                        w.tag,
                        w.kind,
                        ok,
                        first,
                        verdict,
                        immediate,
                        hit.five,
                        changed,
                        gained,
                        quality,
                        ipi,
                    )
                )
                if radius == 20 and feature == "starts" and delay == 0:
                    out.put(
                        "delivery_windows",
                        "clock panel arm tag A B C prior gap_ms class_margin_m stable A_first "
                        "starts_min_ms starts_max_ms thirds_min_ms thirds_max_ms ends_min_ms ends_max_ms "
                        "immediate five change gain robust ipi",
                        clock,
                        control,
                        w.kind,
                        w.tag,
                        a.line,
                        b.line,
                        c.line if c else None,
                        prev.line if prev else None,
                        (b.t - a.t) / MS,
                        rmax,
                        ok,
                        first,
                        *(
                            v / (SPEED * MS) if v is not None else None
                            for k in CUES
                            for v in (lead(a, b, c, k, radius) or (None, None))
                        ),
                        immediate,
                        hit.five,
                        changed,
                        gained,
                        quality if c else None,
                        ipi if c else None,
                    )
            meta = (clock, control, "marks" if radius is None else radius, feature, delay)
            dates = {}
            for arm in arms:
                all_rows = [r for r in entries if r.arm == arm]
                known = [r for r in all_rows if r.status != "missing"]
                stable = [r for r in all_rows if r.stable]
                kept = [r for r in stable if r.status == "yes"]
                clean = [r for r in kept if r.clean]
                dates[arm] = [{r.tag for r in group} for group in (known, kept, clean)]
                out.put(
                    "delivery_counts",
                    "clock panel R_m feature delay_ms arm n stable A_first stable_known "
                    "listed guaranteed uncertain ruled_out "
                    "retained immediate five previous switches new_match different_ipi "
                    "robust immediate_r five_r previous_r switches_r new_match_r different_ipi_r",
                    *meta,
                    arm,
                    len(all_rows),
                    len(stable),
                    sum(r.first for r in stable),
                    sum(r.status != "missing" for r in stable),
                    len(known),
                    *(
                        sum(r.status == status for r in known)
                        for status in ("yes", "uncertain", "no")
                    ),
                    *metrics(kept),
                    *metrics(clean),
                )
            for arm in arms[1:]:
                out.put(
                    "delivery_dates",
                    "clock panel R_m feature delay_ms control listed retained robust",
                    *meta,
                    arm,
                    *(len(left & right) for left, right in zip(dates["near"], dates[arm])),
                )


def metrics(items):
    return [
        len(items),
        sum(r.immediate for r in items),
        sum(r.five for r in items),
        sum(r.change is not None for r in items),
        *(sum(bool(getattr(r, k)) for r in items) for k in ("change", "gain", "separate")),
    ]
