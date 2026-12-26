"""How close together do codas start? Conditional rate ratios, by date."""

from pathlib import Path
import sys
import itertools
from collections import defaultdict
import numpy as np
from records import calls, check, Stages, roster, SEVEN

LIMIT = 0.150


def rigid(w, o, span, ranges):
    # For each possible other onset integrate the uniformly shifted onset
    # inside the wearer's near interval AND inside the observation window.
    y = np.zeros_like(w - o)
    for low, high in ranges:
        for turns in (-1, 0, 1):
            z = o + turns * span
            left = np.maximum(low, np.maximum(0.0, w - LIMIT) - z)
            right = np.minimum(high, np.minimum(span, w + LIMIT) - z)
            y += np.maximum(0.0, right - left)
    return y / sum(b - a for a, b in ranges)


def blocks(w, o, a, span, width, trim=False):
    """Mean over clock origins of exact uniform probability for each pair."""
    result = np.zeros_like(w - o)
    count = int(round(width * 10))
    for k in range(count):
        origin = k / 10
        start = np.floor(np.round((o + a - origin) / width, 9)) * width + origin - a
        end = start + width
        if trim:
            start = np.maximum(start, 0)
            end = np.minimum(end, span)
        intersect = np.maximum(
            0, np.minimum(end, w + LIMIT) - np.maximum(start, w - LIMIT)
        )
        denom = end - start
        # A mark precisely at the closed right edge would otherwise be pinned.
        frac = np.divide(
            intersect, denom, out=np.zeros_like(intersect), where=denom > 1e-10
        )
        result += np.where(denom > 1e-10, frac, abs(w - o) < LIMIT)
    return result / count


def exposures(s):
    w = np.array([c.start - s.a for c in s.wear])[:, None]
    o = np.array([c.start - s.a for c in s.other])[None, :]
    return dict(
        observed=(abs(w - o) < LIMIT).astype(float),
        published=rigid(w, o, s.span, [(-10.0, -2.0), (2.0, 10.0)]),
        block1=blocks(w, o, s.a, s.span, 1),
        block05=blocks(w, o, s.a, s.span, 0.5),
        block2=blocks(w, o, s.a, s.span, 2),
        trim=blocks(w, o, s.a, s.span, 1, True),
        rigid05=rigid(w, o, s.span, [(-0.5, 0.5)]),
    )


def row_data(ss, st, method=0):
    rows = []
    for s in ss:
        mats = exposures(s)
        for i, c in enumerate(s.wear):
            phase = st.stage(s.tag, c.start, method)
            if phase == "unknown":
                continue
            rows.append(
                dict(
                    tag=s.tag,
                    cluster=s.k,
                    group=st.group[s.tag],
                    line=c.line,
                    down=phase == "descent",
                    age=c.start - s.a,
                    **{k: float(v[i].sum()) for k, v in mats.items()},
                )
            )
    return rows


def by_date(rows, control, weight=lambda row: 1.0, tags=SEVEN):
    # Columns: descent count, other count, descent expectation, other expectation.
    table = defaultdict(lambda: np.zeros(4))
    for r in rows:
        tag = r["tag"]
        if tags is None or tag in tags:
            k = 0 if r["down"] else 1
            q = weight(r)
            table[tag][k] += q * r["observed"]
            table[tag][k + 2] += q * r[control]
    return {tag: z for tag, z in sorted(table.items()) if min(z[2:]) > 0}


def fit(z, weights=None):
    """Solve the fixed-date conditional binomial score equation."""
    z = np.asarray(z)
    if z.size == 0:
        return np.nan
    a, b, u, v = z.T
    scale = np.ones((1, len(a))) if weights is None else weights
    left = np.full(len(scale), -22.0)
    right = -left
    for _ in range(56):
        q = np.exp((left + right) * 0.5)[:, None]
        score = np.sum(scale * (a - (a + b) * (q * u) / (q * u + v)), axis=1)
        mid = (left + right) / 2
        left = np.where(score > 0, mid, left)
        right = np.where(score > 0, right, mid)
    out = np.exp((left + right) * 0.5)
    out[scale @ (a + b) == 0] = np.nan
    return float(out[0]) if weights is None else out


def grouping(table, st):
    labels = [st.group[k] for k in table]
    return (np.array(sorted(set(labels)))[:, None] == np.array(labels)).astype(float)


def summary(table, st, draws=19999):
    z = np.array(list(table.values()))
    gm = grouping(table, st)
    G = len(gm)
    rng = np.random.default_rng(15122026)
    weights = rng.multinomial(G, np.ones(G) / G, draws) @ gm
    estimates = fit(z, weights)
    lo, hi = np.nanpercentile(estimates, [2.5, 97.5])
    low = np.nanmin(fit(z, 1 - gm))
    a, b, u, v = z.T
    residual = gm @ (a - (a + b) * u / (u + v))
    signs = np.array(list(itertools.product([-1, 1], repeat=G)))
    tail = np.mean(signs @ residual >= sum(residual) - 1e-10)
    return fit(z), lo, hi, low, tail, G, np.sum(~np.isfinite(estimates))


def without_stretch(rows, control):
    table = by_date(rows, control)
    all_keys = sorted({(r["tag"], r["cluster"]) for r in rows if r["tag"] in table})
    out = []
    for key in all_keys:
        count = sum(
            r["observed"] for r in rows if (r["tag"], r["cluster"]) == key and r["down"]
        )
        trial = by_date([r for r in rows if (r["tag"], r["cluster"]) != key], control)
        out.append((fit(list(trial.values())), key, count))
    return sorted(out)


def main(root):
    check(root)
    st = Stages()
    ss = roster(calls(root))
    rows = row_data(ss, st)
    totals = np.sum(
        [np.array([np.sum(m) for m in exposures(s).values()]) for s in ss], axis=0
    )
    print(
        "All 14 tags, including outside labels:",
        dict(zip(exposures(ss[0]), map(float, np.round(totals, 6)))),
    )
    print("date tag down other published-down other block1-down other")
    dates = by_date(rows, "published", tags=None)
    assert set(dates) == set(SEVEN)
    local = by_date(rows, "block1")
    for tag in dates:
        print(st.date[tag], tag, *np.round(dates[tag], 5), *np.round(local[tag][2:], 5))
    assert np.allclose(totals[:2], [116, 48.351625], atol=0.00001, rtol=0.0)
    print(
        "7 dates. control, N down other, expected down other, adjusted ratio, percentile range,"
    )
    print("minimum leave-group-out, sign tail, groups, invalid bootstraps")
    for ctrl in list(exposures(ss[0]))[1:]:
        table = by_date(rows, ctrl)
        print(ctrl, *np.round(sum(table.values()), 5), *np.round(summary(table, st), 5))
        seq = without_stretch(rows, ctrl)
        low = min(seq, key=lambda x: x[0])
        big = max(seq, key=lambda x: x[2])
        print(
            " minimum delete",
            low[1],
            round(low[0], 5),
            "largest",
            big[1],
            int(big[2]),
            round(big[0], 5),
        )
    print("One group at a time deleted. published / block1")
    for group in sorted({st.group[k] for k in SEVEN}):
        keep = [x for x in rows if x["group"] != group]
        print(
            group,
            *(
                round(fit(list(by_date(keep, c).values())), 4)
                for c in ["published", "block1"]
            ),
        )
    print("Sensitivity to first seconds in a stretch and phase definition")
    for method in (0, 1):
        alt = row_data(ss, st, method)
        for age in [0, 1, 5, 10, 20]:
            t = by_date([r for r in alt if r["age"] >= age], "block1")
            print(
                method,
                age,
                len(t),
                *np.round(sum(t.values()), 4),
                round(fit(list(t.values())), 4),
            )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
