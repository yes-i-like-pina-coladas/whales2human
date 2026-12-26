"""Internal pressure time check. Never a source of verified call detections."""

from collections import defaultdict

import numpy as np
from scipy.io import loadmat

from detections import OTHERS
from records import S, ticks

SHIFTS = (0, -100, 100, -1127, 1127, -3000, 3000)


def profiles(paths):
    data = {}
    for path in paths:
        tag = path.name[5:9]
        if tag in {"090a", "090b", "090c"}:
            m = loadmat(path, variable_names=["p", "fs"])
            assert m["fs"].item() == 10
            data[tag] = m["p"].astype(float).flatten()
    return data


def errors(t, z, p):
    ix = [(t + j * S // 100) * 10 // S for j in SHIFTS]
    if min(ix) < 0 or max(ix) >= len(p):
        return None
    h = p[ix]
    if np.isfinite(z) and np.isfinite(h).all() and (h >= -5).all() and (h <= 1300).all():
        return np.abs(h - z)


def radius(t, half, xs):
    if not xs:
        return None
    v = sorted(xs)
    return max(v[0] - t + half, t + half - v[-1], *(0.5 * (y - x) for x, y in zip(v, v[1:]))) / S


def analyze(out, p, path, pressure):
    actual = profiles(pressure)
    selected = defaultdict(list)
    with path.open("rb") as f:
        next(f)
        for line in f:
            if b"sw15_090" not in line:
                continue
            _, time, tag, z = line.split()
            tag = tag.strip(b'"').decode()[-4:]
            if tag in actual:
                selected[tag].append((ticks(time.decode()), float(z)))
    targets = [x for x in p.tags["090a"].calls if x.line in (2171, 2182)]
    for tag in sorted(actual):
        all_clicks = sorted(selected[tag])
        values = []
        minutes = {}
        for t, z in all_clicks:
            result = errors(t, z, actual[tag])
            if result is not None:
                values.append((t, z, result))
                minutes.setdefault(t // (60 * S), result)
        hours = {m // 60 for m in minutes}
        for omit in [None, *sorted(hours)]:
            use = np.stack([r for m, r in minutes.items() if m // 60 != omit])
            out.put(
                "pressure_minutes",
                "tag listed valid omitted_hour minutes gt5_m zero minus1 plus1 minus11_27 plus11_27",
                tag,
                len(all_clicks),
                len(values),
                omit,
                len(use),
                int((use[:, 0] > 5).sum()),
                *np.median(use[:, :5], axis=0),
            )
        for x in targets:
            center = x.t + S * OTHERS["090a"].get(tag, 0)
            local = [item for item in values if abs(item[0] - center) <= 30 * S]
            count = sum(abs(t - center) <= 30 * S for t, z in all_clicks)
            zs = [z for t, z, d in local]
            residual = np.stack([d for t, z, d in local]) if local else None
            out.put(
                "pressure_windows",
                "tag line listed valid farthest_s min_z max_z largest_error zero minus1 plus1 "
                + "minus11_27 plus11_27 minus30 plus30",
                tag,
                x.line,
                count,
                len(local),
                radius(center, 30 * S, [t for t, z, d in local]),
                min(zs, default=None),
                max(zs, default=None),
                np.max(residual[:, 0]) if local else None,
                *(np.median(residual, axis=0) if local else [None] * len(SHIFTS)),
            )
