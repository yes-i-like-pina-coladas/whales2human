"""Run from this directory or pass an input directory path from the repo root."""

import sys
from collections import Counter
from itertools import combinations
from pathlib import Path

from records import S, read, same


def geometry(series, bad, inputs):
    # All views for calibration, only one version of each row on each recorder.
    seen = set()
    for v, w in combinations(sorted(series), 2):
        a, b = series[v], series[w]
        if a[0].tag == b[0].tag or a[0].tag[:3] != b[0].tag[:3]:
            continue
        links = [(x, y) for x in a if len(x.clicks) >= 4 for y in b if same(x, y)]
        if not links:
            continue
        offset, votes = Counter(round((y.t - x.t) / S) for x, y in links).most_common(
            1
        )[0]
        if votes < 5:
            continue

        def at(shift):
            return [
                (x, y)
                for x, y in links
                if abs(y.t - x.t - (offset + shift) * S) <= 1.5 * S
            ]

        close = at(0)
        freq = Counter(z for xy in close for z in xy)
        uniq = [(x, y) for x, y in close if freq[x] == freq[y] == 1]
        directed = [
            (x, y) for x, y in uniq if x.b != y.b and x not in bad and y not in bad
        ]
        print(
            "links",
            v,
            w,
            "votes,near,unique,opposite,decoys",
            votes,
            len(close),
            len(uniq),
            len(directed),
            len(at(-30)),
            len(at(30)),
        )
        for (x, y), (u, z) in combinations(directed, 2):
            if x.b == u.b or max(abs(x.t - u.t), abs(y.t - z.t)) > 1.5 * S:
                continue
            if (u.t - x.t) + (z.t - y.t) < 0:
                x, y, u, z = u, z, x, y
            if not x.b:
                x, y, u, z = y, x, z, u
            # x is early at source, y early at receiver, u late at first tag, z late at source.
            da, db = (u.t - x.t) / 1000, (z.t - y.t) / 1000
            tau, lag = (da - db) / 2, (da + db) / 2
            margin = (y.clicks[1] - z.t) / 1000
            print(
                "reciprocal",
                x.view,
                x.line,
                y.view,
                y.line,
                u.line,
                z.line,
                "lag,travel,B1 before A2 by (ms)",
                *(round(i, 4) for i in (lag, tau, margin)),
            )
            seen.add((x, y, u, z))
    print(
        "reciprocal pairs by day (potentially shared calls)",
        dict(sorted(Counter(x.tag[:3] for x, *_ in seen).items())),
    )


if __name__ == "__main__":
    root = Path(sys.argv[1])
    series, bad, inputs = read(root)
    geometry(series, bad, inputs)
    import csv

    from forecast import forecasts

    rows = forecasts(inputs, bad)
    if len(sys.argv) > 2:
        out = Path(sys.argv[2])
        with (out / "ticks.csv").open("w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow("view day t y flag p base augmented".split())
            writer.writerows(rows)
    forecasts(inputs, set(), "retain conflicts")
    from interlock import describe, pairs, timing, wavecheck

    primary = pairs(inputs, bad)
    describe(primary, True)
    timing(primary, True)
    wavecheck(primary, root)
    for width, shared, skip in [
        (50000, False, bad),
        (100000, True, bad),
        (100000, False, set()),
    ]:
        alt = pairs(inputs, skip, width, shared)
        describe(alt)
        timing(alt)
    if len(sys.argv) > 2:
        with (out / "pairs.csv").open("w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow("view A B actual control count seconds".split())
            for day, a, b, obs, ctrl, n, h, y in primary:
                writer.writerow([b.view, a.line, b.line, obs, ctrl, n, y])
