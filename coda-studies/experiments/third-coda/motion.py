"""Can a signed acceleration template recover a hidden wearer in an overlap?"""

from collections import Counter, defaultdict
from itertools import pairwise
from math import ceil, floor

import numpy as np
from scipy.io import loadmat

from quality import equal_gaps
from records import GROUP, MS, PRIMARY, S
from reports import avg
from windows import arm, copy_or_share

TARGET_DATES = ("061b", "085a", "090a")
LAGS = np.arange(-4, 5)
DIRECTION = np.array([1.0, -2.0, 2.0]) / 3


def conflict(x, tl, tags):
    if any(
        y != x and copy_or_share(x, y)
        for y in tl.segment(x.t - max(tl.longest + 2 * MS, 2 * S), x.end + 2 * S)
    ):
        return "copy_or_shared"
    if x.focal and any(
        y.focal is not False and equal_gaps(x, y)
        for k, tape in tags.items()
        if k != x.tag and k[:3] == x.tag[:3]
        for y in tape.calls
    ):
        return "double"
    return None


def screen(x, tags, wear, a, fs, include_old):
    tape = tags[x.tag]
    if not include_old and x.scene[1] == "sw061b00":
        return "old"
    if (
        not x.full
        or x.n > 20
        or x.duration > 3 * S
        or min(x.gaps) < 15 * MS
        or x.focal is None
        or tape.tied(x)
    ):
        return "train"
    start, stop = x.t - 6 * S, x.end + 6 * S
    lo, hi = wear[x.tag]
    if lo > start or stop > hi:
        return "wear"
    # Both supported rates are integer or half integer. Bracket exactly.
    rate2 = round(fs * 2)
    if rate2 / 2 != fs:
        raise ValueError(f"unrecognized sample rate {fs}")
    i, j = (rate2 * start) // (2 * S), -((-rate2 * stop) // (2 * S))
    if i < 0 or j >= len(a) or not np.isfinite(a[i : j + 1]).all():
        return "sensor"
    return conflict(x, tape, tags) or "eligible"


def isolated(tl, begin, end, keep):
    return not any(
        x.line not in keep and x.end >= begin for x in tl.segment(begin - tl.longest, end)
    )


def pools(tags, wear, tag, a, fs, old):
    tl = tags[tag]
    states = {x.line: screen(x, tags, wear, a, fs, old) for x in tl.calls}
    singles = [
        x
        for x in tl.calls
        if states[x.line] == "eligible" and isolated(tl, x.t - S // 2, x.end + S // 2, {x.line})
    ]
    pairs, reasons = [], {}
    for x, y in pairwise(tl.calls):
        if x.scene != y.scene or not 0 < y.t - x.t or min(x.end, y.end) - y.t < 100 * MS:
            continue
        if states[x.line] != "eligible":
            reason = states[x.line]
        elif states[y.line] != "eligible":
            reason = states[y.line]
        elif not isolated(tl, x.t, max(x.end, y.end), {x.line, y.line}):
            reason = "third"
        elif x.focal and y.focal:
            reason = "two"
        else:
            pairs.append((x, y))
            reason = "eligible"
        reasons[x.line] = reason
    flat = [x.line for row in pairs for x in row] + [x.line for x in singles]
    assert len(set(flat)) == len(flat)
    return singles, pairs, states, reasons


def references(singles, x, y):
    # Exclude an entire scene even if the other call is far away.
    return [
        r
        for r in singles
        if r.scene != x.scene and (r.end < x.t - 30 * S or r.t > max(x.end, y.end) + 30 * S)
    ]


def differences(a):
    d = np.empty_like(a)
    d[0] = d[-1] = np.nan
    d[1:-1] = a[:-2] - 2 * a[1:-1] + a[2:]
    return d


def feature(d, fs, x, shift=0):
    t = np.array([v / S for v in x.clicks]) + shift
    u = t[:, None] * fs + LAGS[None, :]
    i = np.floor(u).astype(int)
    q = (u - i)[:, :, None]
    v = (d[i] * (1 - q) + d[i + 1] * q).mean(axis=0).ravel()
    length = np.linalg.norm(v)
    if not np.isfinite(length):
        raise ValueError(f"unusable sample at line {x.line}")
    return v / length if length > 0 else v


def check_template(a, fs, x, shift):
    """Contract the original records with each fractional impulse explicitly."""
    u = np.array([v / S for v in x.clicks]) * fs + shift * fs
    base = floor(min(u)) - 6
    window = a[base : ceil(max(u)) + 7]
    h = np.zeros((len(LAGS), len(window)))
    for item in u:
        left = floor(item)
        part = item - left
        for tick, w in [(left, 1 - part), (left + 1, part)]:
            if w:
                for delta, coef in [(-1, 1), (0, -2), (1, 1)]:
                    h[np.arange(len(LAGS)), tick - base + LAGS + delta] += w * coef
    # Subtract a common origin before multiplication to limit cancellation.
    raw = (h @ (window - window[0])).ravel()
    mag = np.linalg.norm(raw)
    return raw / mag if mag > 0 else raw


def scale(a, fs, seq):
    d = differences(a)
    amps = []
    rate2 = round(2 * fs)
    for x in seq:
        i = -((-x.t * rate2) // (2 * S))
        j = x.end * rate2 // (2 * S)
        amps.extend(np.linalg.norm(d[i : j + 1], axis=1))
    return float(np.median(amps)) if amps else 0.0


def plant(a, fs, seq, size):
    raw = a.copy()
    for x in seq:
        if not x.focal:
            continue
        for v in x.clicks:
            u = v / S * fs
            i = floor(u)
            raw[i] += DIRECTION * (size * (1 - (u - i)))
            raw[i + 1] += DIRECTION * (size * (u - i))
    return raw


def scores(refs, x, y, fx, shift, alternate=False):
    pos = [fx(r, 0) for r in refs if r.focal]
    neg = [fx(r, 0) for r in refs if not r.focal]
    if min(len(pos), len(neg)) < 5:
        return None
    w, n = np.mean(pos, axis=0), np.mean(neg, axis=0)

    def score(r):
        v = fx(r, shift)
        if alternate:
            return float((np.linalg.norm(v - n) ** 2 - np.linalg.norm(v - w) ** 2) / 2)
        return float((v - (w + n) / 2) @ (w - n))

    return score(x), score(y)


def win(margin):
    return 0.5 if abs(margin) <= 1e-12 else float(margin > 0)


def metrics(x, y, q):
    u, v = q
    if not x.focal and not y.focal:
        return None, None, win(-max(q)), None, None
    assert x.focal != y.focal
    sign = 1 if x.focal else -1
    return (
        win(sign * (u - v)),
        win(max(q)),
        None,
        float(x.focal),
        win(sign * (x.duration - y.duration)),
    )


def rates(out, panel, records):
    fields = ["choice", "sensitivity", "specificity", "earlier", "longer"]
    for version in ("observed", "-4", "-2", "2", "4", "add0.5", "add2"):
        for timing in ("all", "near"):
            sub = [r for r in records if r[0] == version and (timing == "all" or r[2])]
            for j, metric in enumerate(fields):
                grouped = defaultdict(list)
                for _, tag, _, values in sub:
                    if values[j] is not None:
                        grouped[tag].append(values[j])
                perdate = [avg(values) for values in grouped.values()]
                folded = defaultdict(list)
                for tag, values in sorted(grouped.items()):
                    out.put(
                        "motion_dates",
                        "panel version timing tag metric n accuracy",
                        panel,
                        version,
                        timing,
                        tag,
                        metric,
                        len(values),
                        avg(values),
                    )
                    folded[GROUP[tag]].append(avg(values))
                groups = [avg(values) for values in folded.values()]

                def omit(xs):
                    if len(xs) > 1:
                        return min(avg(xs[:i] + xs[i + 1 :]) for i in range(len(xs)))

                out.put(
                    "motion_rates",
                    "panel version timing metric n dates mean omit_date groups group_mean omit_group",
                    panel,
                    version,
                    timing,
                    metric,
                    sum(map(len, grouped.values())),
                    len(perdate),
                    avg(perdate),
                    omit(perdate),
                    len(groups),
                    avg(groups),
                    omit(groups),
                )


def tag_test(out, p, tag, path, panel, targets):
    raw = loadmat(path, variable_names=["A", "fs"])
    fs = float(raw["fs"].item())
    a = raw["A"].astype(float)
    assert a.shape[1] == 3
    singles, pairs, states, reasons = pools(p.tags, p.wear, tag, a, fs, panel == "older")
    seq = singles + [z for row in pairs for z in row]
    amplitude = scale(a, fs, seq)
    expected = {x.line: references(singles, x, y) for x, y in pairs}
    obs = {}
    trials = []
    errors = []
    for factor in (0.0, 0.5, 2.0):
        if factor > 0 and not amplitude > 0:
            continue
        record = plant(a, fs, seq, factor * amplitude) if factor else a
        d = differences(record)
        vectors = {(r.line, 0): feature(d, fs, r) for r in seq}

        def vec(r, lag):
            return vectors[r.line, 0] if not lag else feature(d, fs, r, lag)

        if not factor:
            audit = {r.line: check_template(a, fs, r, 0) for r in seq}
        for x, y in pairs:
            refs = expected[x.line]
            for shift in [0] if factor else [0, -4, -2, 2, 4]:
                ver = (
                    ("add" + format(factor, "g"))
                    if factor
                    else (str(shift) if shift else "observed")
                )
                q = scores(refs, x, y, vec, shift)
                if q is None:
                    continue
                if not factor and not shift:
                    check = scores(refs, x, y, lambda r, t: audit[r.line], 0, alternate=True)
                    err = max(abs(v - u) for u, v in zip(q, check))
                    errors.append(err)
                    if err > 1e-9 or metrics(x, y, q) != metrics(x, y, check):
                        raise ArithmeticError(f"score check failed for {x.line}")
                    obs[x.line] = q
                m = metrics(x, y, q)
                trials.append((ver, tag, arm(x, y) == "near", m))
                out.put(
                    "motion_scores",
                    "panel tag version A B near first_wears second_wears references wearer_refs first_score second_score choice sensitivity specificity",
                    panel,
                    tag,
                    ver,
                    x.line,
                    y.line,
                    arm(x, y) == "near",
                    x.focal,
                    y.focal,
                    len(refs),
                    sum(r.focal for r in refs),
                    *q,
                    *m[:3],
                )
    for w in targets:
        if w.tag != tag:
            continue
        code = reasons[w.a.line]
        if code == "eligible" and w.a.line not in obs:
            code = "references"
        out.put(
            "motion_targets",
            "panel tag A B reason first_score second_score",
            panel,
            tag,
            w.a.line,
            w.b.line,
            code,
            *obs.get(w.a.line, (None, None)),
        )
    for unit, data in [("train", states), ("pair", reasons)]:
        for reason, n in sorted(Counter(data.values()).items()):
            out.put("motion_flow", "panel tag unit first_reason n", panel, tag, unit, reason, n)
    out.put(
        "motion_tags",
        "panel tag fs singles wearer_refs pairs near scored near_scored worst_error_below_1e9th",
        panel,
        tag,
        fs,
        len(singles),
        sum(r.focal for r in singles),
        len(pairs),
        sum(arm(x, y) == "near" for x, y in pairs),
        len(obs),
        sum(arm(x, y) == "near" and x.line in obs for x, y in pairs),
        max(errors) < 1e-9 if errors else None,
    )
    return trials


def analyze(out, p, paths):
    bytag = {f.name[5:9]: f for f in paths}
    targets = [w for w in p.retained["wearer", "stagger"] if w.kind == "near" and p.answers[w].c]
    for name, panel in [
        ("other", [t for t in PRIMARY if t not in (*TARGET_DATES, "091a")]),
        ("returns", TARGET_DATES),
        ("older", ["061b"]),
    ]:
        rec = []
        for tag in panel:
            rec.extend(tag_test(out, p, tag, bytag[tag], name, targets))
        rates(out, name, rec)
