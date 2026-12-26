"""Is the mixture a familiar coda or the rhythm B produces next?"""

import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from forecast import boot
from interlock import fit, pairs
from records import PANELS, read
from scipy.spatial.distance import cdist


def normalized(x):
    a = np.asarray(x)
    return (a - a[..., :1]) / (a[..., -1:] - a[..., :1])


def stretch(x):
    arr = normalized(x)
    n = arr.shape[-1]
    u = np.arange(101) * (n - 1)
    j = u // 100
    r = (u % 100) / 100
    s = arr[..., j] * (1 - r) + arr[..., np.minimum(j + 1, n - 1)] * r
    # Second implementation, including independent normalization.
    check = np.array(
        [
            np.interp(np.linspace(0, 1, 101), np.linspace(0, 1, n), row)
            for row in np.atleast_2d(x)
        ]
    )
    check = (check - check[..., :1]) / (check[..., -1:] - check[..., :1])
    assert np.max(np.abs(np.atleast_2d(s) - check)) < 1e-8
    return s


def library(inputs, bad):
    single = defaultdict(list)
    for view, (seq, stop, sensor) in inputs.items():
        valid = [x for x in seq if x not in bad]
        if seq[0].tag[:3] not in PANELS[0]:
            continue
        for c in valid:
            if not any(k != c and k.t < c.end and k.end > c.t for k in valid):
                single[len(c.clicks)].append((c.tag[:3], normalized(c.clicks)))
        check = [
            c
            for i, c in enumerate(valid)
            if max((k.end for k in valid[:i]), default=-1) <= c.t
            and (i == len(valid) - 1 or valid[i + 1].t >= c.end)
        ]
        assert set(check) == {
            c
            for c in valid
            if sum(min(c.end, k.end) > max(c.t, k.t) for k in valid) == 1
        }
    print("single library", sorted((k, len(v)) for k, v in single.items()))
    return single


def summary(label, results):
    for panel in PANELS:
        days = [d for d in panel if results[d]]
        print(label, panel[0], sum(len(results[d]) for d in days), "dates", len(days))
        if not days:
            continue
        vals = np.array([np.mean(results[d], 0) for d in days])
        m = vals.mean(0)
        o = vals.sum(0) - vals
        omit = 100 * (1 - o[:, 0] / o[:, 1]) if len(days) > 1 else [np.nan]
        print(
            "distances, gain %, omit %, bootstrap absolute difference",
            m.round(6).tolist(),
            round(float(100 * (1 - m[0] / m[1])), 5),
            np.round([min(omit), max(omit)], 4).tolist(),
            boot(vals[:, 1] - vals[:, 0]) if len(days) > 2 else "-",
        )


def evaluate(inputs, bad):
    lib = library(inputs, bad)
    fam = defaultdict(list)
    rep = defaultdict(list)
    used = Counter()
    for d, a, b, obs, control, n, h, y in pairs(inputs, bad):
        seq, stop, _ = inputs[b.view]
        rows = []
        for dt in range(-99000, 100000, 1000):
            if (a.t + dt - b.t) // 100000 != (a.t - b.t) // 100000:
                continue
            z = tuple(v + dt for v in a.clicks)
            if z[0] < 0 or z[-1] >= stop or fit(z, b.clicks, False) is None:
                continue
            if dt == 0:
                index = len(rows)
            rows.append(sorted(b.clicks + z))
        assert len(rows) == n and rows[index] == sorted(a.clicks + b.clicks)
        m = len(rows[0])
        refs = np.array([x for day, x in lib[m] if day != d])
        if len(refs) >= 5:
            query = normalized(rows)[:, 1:-1]
            dist = cdist(query, refs[:, 1:-1], "cityblock").min(1) / (m - 2)
            verify = np.min(
                np.abs(query[:, None, :] - refs[None, :, 1:-1]).mean(axis=2), axis=1
            )
            assert np.max(abs(dist - verify)) < 1e-10
            fam[d].append([dist[index], np.mean(dist)])
            used[m] += 1
        if y is None:
            continue
        target = next(c for c in seq if c.b and c.t > b.t and c not in bad)
        assert target.t == b.t + round(y * 1e6)
        answer = stretch(target.clicks)
        delta = np.mean(abs(stretch(rows) - answer), axis=1)
        rep[d].append(
            [
                delta[index],
                delta.mean(),
                np.abs(stretch(a.clicks) - answer).mean(),
                np.abs(stretch(b.clicks) - answer).mean(),
                int(len(target.clicks) == m),
            ]
        )
    print("familiar eligible by count", used)
    print(
        "exact count",
        sum(r[-1] for values in rep.values() for r in values),
        "of",
        sum(map(len, rep.values())),
    )
    summary("familiar", fam)
    summary("repeat", rep)


if __name__ == "__main__":
    series, bad, inputs = read(Path(sys.argv[1]))
    evaluate(inputs, bad)
