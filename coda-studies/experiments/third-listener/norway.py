"""Co-activity at minute resolution and a separate fine-scale audit of source clocks."""

import sys
import csv
import zipfile
import io
from collections import Counter
from itertools import combinations
from pathlib import Path
import numpy as np
import rdata
from common import verified, predict, fmt, gains, mean_score

PINS = [
    ("mtab.Rd", "966fe64865e55ed970cfd2e1cc54f271b9daa00dc8ae6b5764fcb9c5e06860bb"),
    (
        "Norway.Rdata",
        "aba021b76f73f759ac98bc435e85faaca4320812a3526502917365b6cbdbd7b8",
    ),
    ("buzz.zip", "2b11e1a81e552916a49a3a494ad588dddaa992a8d728b25bd2f1cdc9897b7be5"),
]
ORIGIN = {"sw05_199a": 39947, "sw05_199b": 45795, "sw05_199c": 53832}
MIN = 600


def read(root, later):
    f, h = PINS[later]
    d = rdata.read_rda(verified(root / f, h))
    m = d["mtab"]
    if later:
        id, time, buzz = "ind", "datetime", "BUZZ_pres"
        names = ["sw19_255" + s for s in "bcd"]
        m["valid"] = d["fitBool_baseline"]
    else:
        id, time, buzz = "Tag_ID", "Start_UTC", "nBUZZ"
        names = list(ORIGIN)
        m["valid"] = m.Session == "Baseline"
    out = {}
    for name in names:
        z = m[m[id] == name].sort_values(time)
        t, q, y = (
            z[[time, "depth_first", buzz]].to_numpy(dtype=float, na_value=np.nan).T
        )
        tick = np.rint(t * 10).astype(np.int64)
        assert np.max(abs(t * 10 - tick)) < 0.0001 and (np.diff(tick) == MIN).all()
        ok = z.valid.to_numpy(dtype=bool, na_value=False)
        out[name] = (
            tick,
            np.where(ok & np.isfinite(y), y > 0, np.nan),
            np.where(ok, q, np.nan) if name != "sw19_255d" else None,
        )
        print(
            name,
            len(tick),
            "baseline",
            ok.sum(),
            "flags available",
            sum(ok & np.isfinite(y)),
        )
    return out


def cases(tracks, guard, trim=0):
    data = []
    for c, (times, flags, depth) in tracks.items():
        if depth is None:
            continue
        loss = Counter()
        for i, t in enumerate(times):
            if (
                i < 5
                or i + 1 >= len(times)
                or not np.isfinite(
                    np.r_[flags[i - 5 : i + 1], depth[i - 5 : i + 2]]
                ).all()
            ):
                loss["C edge/mask/missing"] += 1
                continue
            sources = []
            for a, (ts, f, _) in tracks.items():
                if a == c:
                    continue
                # Select on bin ends, including the last complete donor minute.
                j = int((t - 10 * guard - ts[0]) // MIN)
                if j < 4 or j > len(ts):
                    break
                end = ts[j - 1] + MIN
                assert end <= t - 10 * guard < end + MIN
                if (
                    a == "sw19_255d"
                    and trim
                    and end > ts[np.flatnonzero(np.isfinite(f))[-1]] + MIN - trim * MIN
                ):
                    break
                if not np.isfinite(f[j - 4 : j]).all():
                    break
                sources.append(f[j - 4 : j])
            if len(sources) != 2:
                loss["donor edge/mask/missing"] += 1
                continue
            a, b = sources
            own = [
                *flags[i - 5 : i],
                depth[i],
                depth[i] - depth[i - 1],
                depth[i] - depth[i - 5],
            ]
            data.append(
                (
                    c,
                    t,
                    [*own, *(a + b)],
                    a[-1] * b[-1],
                    flags[i],
                    depth[i + 1] - depth[i],
                )
            )
            loss["kept"] += 1
        print(c, guard, trim, dict(loss))
    return data


def evaluate(train, test):
    tr = np.arange(len(train) + len(test)) < len(train)
    c, t, x, j, flag, change = map(np.asarray, zip(*(train + test)))
    assert np.ptp(j[tr]) == 1
    for name in sorted(set(c)):
        m = c == name
        print(
            "counts",
            name,
            [
                (k, int(sum(m & (x[:, -1] == k))), int(sum(flag[m & (x[:, -1] == k)])))
                for k in range(3)
            ],
        )
    for y, binary in [(flag, True), (change, False)]:
        pred = np.column_stack(
            [predict(z[tr], y[tr], z[~tr], binary) for z in [x[:, :-1], x, np.c_[x, j]]]
        )
        print("buzz" if binary else "depth", "history,additive,product")
        for name in sorted(set(c[~tr])):
            use = c[~tr] == name
            ans = y[~tr][use]
            s = mean_score(pred[use], ans, binary)
            print(name, fmt(s), "gains", fmt(gains(s, binary)))
            sub = use & (j[~tr] == 1)
            if sub.any():
                print("both", fmt(mean_score(pred[sub], y[~tr][sub], binary)))
            if np.ptp(j[~tr][use]) == 0:
                continue
            # Rotate outcome sequence within intact recipient stretches.
            idx = np.flatnonzero(use)
            cuts = np.where(np.diff(t[~tr][idx]) != MIN)[0] + 1
            r = np.random.default_rng(349)
            rotated = np.zeros((1999, len(ans)))
            for group in np.split(np.arange(len(ans)), cuts):
                k = len(group)
                rotated[:, group] = ans[
                    group[(np.arange(k) + r.integers(k, size=(1999, 1))) % k]
                ]
            loss = abs(rotated[:, :, None] - pred[use, 1:])
            scores = np.mean(loss**2 if binary else loss, axis=1)
            null = (
                (scores[:, 0] - scores[:, 1])
                if binary
                else 100 * (1 - scores[:, 1] / scores[:, 0])
            )
            print(
                "rotation median,tail",
                fmt(
                    [
                        np.median(null),
                        (1 + np.sum(null >= gains(s, binary)[-1] - 1e-10)) / 2000,
                    ]
                ),
            )


def precise(root, tr):
    f, h = PINS[2]
    with zipfile.ZipFile(verified(root / f, h)) as z:
        stream = io.StringIO(z.read("IsojunnoMiller_2018_btab.csv").decode())
    # Clock origins in UTC seconds on 18 July after the common correction.
    origin = int(np.datetime64("2005-07-18T00:00:00", "s").astype(int)) * 10
    spans = {k: [] for k in tr}
    for r in csv.DictReader(stream):
        tag = r["ind"]
        if tag in spans:
            start = round(float(r["sfromtot"]) * 10) + 10 * ORIGIN[tag]
            end = start + round(float(r["duration"]) * 10)
            assert end > start
            spans[tag].append((start, end))
    coverage = {}
    for k, (ticks, flags, _) in tr.items():
        bins = ticks - origin
        ok = np.flatnonzero(np.isfinite(flags))
        assert np.all(np.diff(ok) == 1)
        coverage[k] = (bins[ok[0]], bins[ok[-1]] + MIN)
        starts = np.array([a for a, b in spans[k]])
        flags2 = np.histogram(starts, np.r_[bins, bins[-1] + MIN])[0] > 0
        print(
            "cross-check",
            k,
            len(spans[k]),
            "flag mismatches",
            sum(flags[ok] != flags2[ok]),
            "of",
            len(ok),
        )
    lo = max(x for x, y in coverage.values()) + MIN
    hi = min(y for x, y in coverage.values()) - MIN
    print("common seconds", (hi - lo) / 10)
    total = Counter()
    for a, b in combinations(sorted(tr), 2):
        c = next(k for k in tr if k not in [a, b])
        count = Counter()
        for x, e in spans[a]:
            for y, f in spans[b]:
                if min(x, y - 20) < lo or max(e, f + 20) > hi:
                    continue
                gaps = [min(e, f + d) - max(x, y + d) for d in (-20, 0, 20)]
                for tag, over in zip(("minus", "nominal", "plus"), gaps):
                    count[tag] += int(over >= 10)
                count["any"] += int(max(gaps) >= 10)
                count["stable"] += int(min(gaps) >= 10)
                count["near"] += int(-100 <= gaps[1] <= 0)
        print("C", c, dict(count))
        total.update(count)
    print("fine-scale total", dict(total))
    if total["stable"] < 20:
        print("insufficient stable overlap, skip conditional response")
    else:
        print("stable threshold reached, response check required")


if __name__ == "__main__":
    root = Path(sys.argv[1])
    early, late = [read(root, k) for k in (0, 1)]
    precise(root, early)
    for guard in (30, 90):
        train = cases(early, guard)
        for trim in (0, 60):
            evaluate(train, cases(late, guard, trim))
