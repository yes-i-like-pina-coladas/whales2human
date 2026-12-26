"""Do the original recordings show other clicks in the returning direction?"""

from math import cos, radians

import numpy as np

from floor_context import ROLES


def degrees(dot):
    return np.degrees(np.arccos(np.clip(dot, -1, 1)))


def normalized(v):
    return v / np.linalg.norm(v)


def rotate(axis, angle):
    t = np.radians(angle)
    return np.array([[np.cos(t), -np.sin(t), 0], [np.sin(t), np.cos(t), 0], [0, 0, 1]]) @ axis


def confirmed(peaks, p, ori, center, cone, loud):
    """Match the two methods, favoring stronger peaks, then closest earlier match."""
    limit = cos(radians(cone))
    ids = np.flatnonzero((peaks.levels >= loud) & (peaks.directions @ center >= limit))
    directions = ori[p.ids]
    valid = directions @ center >= limit
    matches = []
    for i in ids[np.argsort(-peaks.levels[ids], kind="stable")]:
        t = peaks.times[i]
        if any(abs(peaks.times[k] - t) < 0.008 for k, j in matches):
            continue
        ii = np.flatnonzero(valid & (np.abs(p.t - t) <= 0.002))
        if not len(ii):
            continue
        same = ii[directions[ii] @ peaks.directions[i] >= cos(radians(10))]
        if len(same):
            j = same[np.argmin(np.abs(p.t[same] - t))]
            matches.append((i, j))
    assert len({j for i, j in matches}) == len(matches)
    return sorted(matches)


def sides(t, c):
    for g in [t[(c.t - 10 <= t) & (t < c.t - 0.008)], t[(t > c.end + 0.008) & (t <= c.end + 10)]]:
        yield len(g)
        yield np.median(np.diff(g)) if len(g) >= 2 else None


def timing(t, track, calls):
    z, a, b, q = calls
    marks = np.r_[a.ts, b.ts]
    middle = (
        (t > z.end + 0.008) & (t < q.t - 0.008) & (np.abs(t[:, None] - marks) > 0.008).all(axis=1)
    )
    cut = max(a.end, b.end) + 1
    during = middle & (t >= a.t) & (t <= cut)
    later = middle & (t > cut)
    active = middle & (t >= a.t)
    in_train = (
        middle
        | ((t >= z.t - 0.008) & (t <= z.end + 0.008))
        | ((t >= q.t - 0.008) & (t <= q.end + 0.008))
    )
    gaps = np.diff(t[in_train])
    return dict(
        pre=(middle & (t < a.t)).sum(),
        until_B=(during & (t < b.t)).sum(),
        through_cut=(during & (t >= b.t)).sum(),
        later=later.sum(),
        after_A=active.sum(),
        same_after=((track == z.track) & active).sum() if z.track >= 0 else None,
        during_same=((track == z.track) & during).sum() if z.track >= 0 else None,
        later_same=((track == z.track) & later).sum() if z.track >= 0 else None,
        intervals=len(gaps),
        median=np.median(gaps) if len(gaps) else None,
        longest=np.max(gaps) if len(gaps) else None,
        multiples=np.max(gaps) / np.median(np.diff(z.ts)) if len(gaps) else None,
        ordinary=np.mean((gaps >= 0.3) & (gaps <= 1.2)) if len(gaps) else None,
    )


def inspect(out, e, peaks, ori):
    p = e.sample
    ref = [normalized(ori[list(c.ids)].mean(axis=0)) for c in e.calls]
    z, a, b, q = e.calls
    head = "deployment recording arm start cone"
    for cone, db in [(10, 9.5), (8, 12)]:
        for name, c, center in zip(ROLES, e.calls, ref, strict=True):
            pairs = confirmed(peaks, p, ori, center, cone, db)
            t = np.array([peaks.times[i] for i, j in pairs])
            out.put(
                "floor_sides",
                head + " role left left_median right right_median",
                *e.anchor,
                cone,
                name,
                *sides(t, c),
            )
            if e.tracks and e.arm == "near" and cone == 10:
                for i, j in pairs:
                    time = peaks.times[i]
                    if z.t - 2 <= time <= q.end + 2:
                        label = next(
                            (x for x, y in zip(ROLES, e.calls) if p.ids[j] in y.ids), "other"
                        )
                        out.put(
                            "floor_timeline",
                            head + " direction relative_s angle peak_db track label",
                            *e.anchor,
                            cone,
                            name,
                            time - a.t,
                            degrees(peaks.directions[i] @ center),
                            peaks.levels[i],
                            int(p.track[j]) if p.track[j] >= 0 else None,
                            label,
                        )
        for turn in (0, -90, -60, -30, 30, 60, 90):
            center = rotate(ref[0], turn)
            if turn and any(center @ x > cos(radians(20)) for x in ref):
                continue
            pairs = confirmed(peaks, p, ori, center, cone, db)
            t = np.array([peaks.times[i] for i, j in pairs])
            track = np.array([p.track[j] for i, j in pairs])
            values = timing(t, track, e.calls)
            out.put(
                "floor_interposed",
                head + " rotation " + " ".join(values),
                *e.anchor,
                cone,
                turn,
                *values.values(),
            )
