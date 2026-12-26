"""Coverage and forecasts with two incoming roles, in both temporal orders."""

import argparse
from bisect import bisect_right
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean

from clock import lead
from flags import contact, second
from news import earlier, median4, clip, U
from pending import (
    S,
    MS,
    TAGS,
    GROUP,
    read,
    scenes,
    wear,
    Pair,
    match_key,
    controls,
    wait,
    difference,
    collect,
    summary,
    write,
)


def candidate(seq, ties, i, bounds, anonymous, first):
    c = seq[i]
    if c.role <= 0 or c.focal is None or (not anonymous and not c.focal):
        return "C status"
    if first:
        if i + 2 >= len(seq):
            return "no next two"
        a, b = seq[i + 1 : i + 3]
    else:
        if i < 2:
            return "no previous two"
        a, b = seq[i - 2 : i]
    if any(ties[v.start] > 1 for v in (a, b, c)):
        return "tie"
    if len({c.role, a.role, b.role}) < 3 or any(
        v.role <= 0 or v.focal is None or (not anonymous and v.focal) for v in (a, b)
    ):
        return "roles"
    if max(c.start, b.start) - min(a.start, c.start) > 2 * S:
        return "outside 2s"
    end = b.start + 400 * MS if first else c.start + 550 * MS
    if min(a.start, c.start) < bounds[0] or end > bounds[1]:
        return "mask"
    if b.start - a.start > 500 * MS:
        return "over 500 ms"
    return a, b, c


def rival(pair, a, seq, bounds):
    c, b, k, u, _ = pair
    eligible = []
    for j, x in enumerate(seq):
        if x.role != c.role or x.focal != c.focal or x.line == c.line or len(x.marks) < k:
            continue
        d = x.marks[k - 1] + u
        if d - x.start > 2 * S or x.start < bounds[0] or d + 400 * MS > bounds[1]:
            continue
        if j + 1 == len(seq) or (j and seq[j - 1].start == x.start):
            continue
        z = seq[j + 1]
        if z.start <= x.start or z.start > d or (j + 2 < len(seq) and seq[j + 2].start <= d):
            continue
        if (z.role, z.focal) != (a.role, a.focal) or abs(
            (d - z.start) - (b.start - a.start)
        ) > 50 * MS:
            continue
        if k < len(x.marks) and x.marks[k] <= d:
            continue
        score = match_key(c, x, k)
        if score is not None:
            eligible.append((score, x))
    return tuple(x for _, x in sorted(eligible)[:5])


def ear(a, b, c, k):
    lo = hi = after = last = before = None
    if c.focal:
        gap = (b.start - a.start) / MS
        lo = max(0, gap / 1.0001 - 15 - 40 / 1.435)
        hi = gap / 0.9999 + 15 + 40 / 1.435
        after = min(-lead(v.start, c.start)[1] for v in (a, b))
        last = min(-lead(v.start, c.marks[k - 1])[1] for v in (a, b))
        if k < len(c.marks):
            before = min(lead(v.start, c.marks[k])[0] for v in (a, b))
    return dict(ab_min=lo, ab_max=hi, after_open=after, after_current=last, before_next=before)


def surprise(x, c, h):
    low = 4 * (c.start - x.start) + 35 * U
    high = low + 165 * U
    if len(x.marks) > 1 and x.marks[1] <= c.start + 35 * MS:
        return 0
    heard = len(x.marks) > 1 and x.marks[1] <= c.start + 200 * MS
    observed = 4 * (x.marks[1] - x.start) if heard else high
    return observed - clip(median4(h), low, high)


def combined(a, b, c, seq):
    rows = [earlier(seq, x, a.start) for x in (a, b, c)]
    pending = [len(x.marks) < 2 or x.marks[1] > c.start + 35 * MS for x in (a, b)]
    ready = [len(x.marks) > 1 and x.marks[1] <= c.start + 200 * MS for x in (a, b)]
    info = dict(
        lag=(c.start - b.start) / MS,
        pending=sum(pending),
        present=sum(ready),
        history="".join(ch for ch, h in zip("ABC", rows, strict=True) if h),
    )
    for ch, x in zip("AB", (a, b), strict=True):
        info[ch + "_after"] = -lead(x.marks[1], c.start)[1] if len(x.marks) > 1 else None
        info[ch + "_before"] = (
            lead(x.marks[1], c.marks[1])[0] if min(len(x.marks), len(c.marks)) > 1 else None
        )
    if c.start - b.start < 35 * MS:
        reason = "lag"
    elif len(c.marks) > 1 and c.marks[1] <= c.start + 200 * MS:
        reason = "C2 observed"
    elif not any(pending):
        reason = "both too early"
    elif not all(rows):
        reason = "history"
    else:
        reason = "both" if all(pending) else "one"
    return dict(**info, status=reason), rows


def predict(a, b, c, h):
    # Units of eight ticks, so the double average also keeps half-tick medians.
    base = 2 * clip(median4(h[2]))
    x, y = surprise(a, c, h[0]), surprise(b, c, h[1])
    return [clip(v, 400 * U, 1100 * U) for v in (base, base + x, base + y, base + (x + y) // 2)]


def score(a, b, c, h):
    guesses = predict(a, b, c, h)
    target = 8 * min(550 * MS, c.marks[1] - c.start) if len(c.marks) >= 2 else 4400 * MS
    return [abs(z - target) for z in guesses]


def reports(views, role, arm, main, groups):
    for k in ("2-4", "1"):
        for comparison in ("one", "none"):
            ps = main[views, role, arm, k, comparison]
            yield dict(
                view=views,
                role=role,
                arm=arm,
                prefix=k,
                rival=comparison,
                eligible=len(ps),
                **summary(collect(ps, groups)),
            )


def improvements(views, arm, variants):
    for rule in ("both", "either"):
        scores = variants[views, arm, rule]
        by = defaultdict(list)
        for group, loss in scores:
            by[group].append(loss)
        vals = summary({g: [60 * (v[0] - v[3]) for v in seq] for g, seq in by.items()}, 8 * MS, 5)
        mae = (
            [mean(mean(s[j] for s in v) for v in by.values()) / (8 * MS) for j in range(4)]
            if by
            else [None] * 4
        )
        if vals["verdict"] == "lead" and mae[3] >= min(mae[1:3]):
            vals["verdict"] = "inconclusive"
        yield dict(
            view=views,
            arm=arm,
            rule=rule,
            **dict(zip(("base", "A", "B", "joint"), mae, strict=True)),
            **vals,
        )


def run(root, out):
    calls, _ = read(root)
    flags = contact(calls)[0]
    cross = second(root)
    groups = {t: GROUP[next(y for y in TAGS if y[:3] == t[:3])] for t in {v.tag for v in calls}}
    masks = wear()
    by = scenes(calls, None)
    forward, reverse, foot = [], [], Counter()
    main, variants = defaultdict(list), defaultdict(list)
    for scene, rows in by.items():
        tag = scene[0]
        view = "primary" if tag in TAGS else "alternate"
        seq = sorted(rows, key=lambda x: (x.start, x.line))
        ties = Counter(x.start for x in seq)
        for mode, anonymous, first in (
            ("wearer", False, True),
            ("all", True, True),
            ("update", False, False),
        ):
            for i, _ in enumerate(seq):
                item = candidate(seq, ties, i, masks[tag], anonymous, first)
                key = view, mode
                if isinstance(item, str):
                    foot[key + (item,)] += 1
                    continue
                a, b, c = item
                arm = "near" if b.start - a.start < 150 * MS else "offset"
                ids = {x.line for x in item}
                spec = dict(
                    view=view,
                    role=mode,
                    arm=arm,
                    tag=tag,
                    A=a.line,
                    B=b.line,
                    C=c.line,
                    apart=(b.start - a.start) / MS,
                    shared=int(bool(ids.intersection(flags))),
                    paired=int(bool(ids.intersection(cross))),
                )
                if not first:
                    info, h = combined(a, b, c, seq)
                    foot[key + (arm + " " + info["status"],)] += 1
                    err = [None] * 4
                    if info["status"] in ("both", "one"):
                        loss = score(a, b, c, h)
                        err = [z / (8 * MS) for z in loss]
                        for test in ("both", "either"):
                            if test == "either" or info["status"] == "both":
                                variants[view, arm, test].append((groups[tag], loss))
                    reverse.append(
                        dict(
                            **spec,
                            **info,
                            **dict(
                                zip(("base_err", "A_err", "B_err", "joint_err"), err, strict=True)
                            ),
                        )
                    )
                    continue
                k = bisect_right(c.marks, b.start)
                u = b.start - c.marks[k - 1]
                next_ms = wait(c, k, u)
                row = dict(
                    **spec,
                    k=k,
                    u=u / MS,
                    next_ms=next_ms / MS if next_ms is not None else None,
                    **ear(a, b, c, k),
                    one=None,
                    none=None,
                    vs_one=None,
                    vs_none=None,
                )
                if k > 4:
                    reason = "k>4"
                elif not 35 * MS <= u <= 350 * MS:
                    reason = "u"
                else:
                    reason = "1" if k == 1 else "2-4"
                    p = Pair(c, b, k, u, ())
                    for label, ctls in [
                        ("one", rival(p, a, seq, masks[tag])),
                        ("none", controls(p, seq, masks[tag])[:5]),
                    ]:
                        case = p._replace(controls=ctls)
                        main[view, mode, arm, reason, label].append(case)
                        row[label] = ",".join(str(x.line) for x in ctls)
                        row["vs_" + label] = difference(case) / (60 * MS) if ctls else None
                foot[key + (arm + " " + reason,)] += 1
                forward.append(dict(**row, status=reason))
    output, decisions = [], []
    for view in ("primary", "alternate"):
        for arm in ("near", "offset"):
            for mode in ("wearer", "all"):
                output.extend(reports(view, mode, arm, main, groups))
            decisions.extend(improvements(view, arm, variants))
    write(out, "three_pending", forward)
    write(out, "three_update", reverse)
    write(out, "three_summary", output)
    write(out, "three_errors", decisions)
    write(
        out,
        "three_funnel",
        [dict(view=v, mode=m, reason=r, n=n) for (v, m, r), n in sorted(foot.items())],
    )


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
