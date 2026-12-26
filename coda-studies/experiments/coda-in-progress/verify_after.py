"""Independent decimal census, pressure bounds and predictive scores at C2."""

import csv
from collections import defaultdict
from decimal import Decimal as D
from itertools import product
from pathlib import Path
from statistics import median
import sys

from scipy.io import loadmat

PRIMARY = "106a 114b 119a 061b 078a 085a 090a 091a 097a 100b 103a 115b 133a 134a".split()
FILES = {
    "S19A": "S19A/dswp-2014-2016-retagged-maor-2025.csv",
    "S01": "S01/sperm-whale-dialogues.csv",
}
INDEX = {
    "triples": "",
    "bounds": "reading path",
    "donors": "reading row",
    "forecast": "reading ordinal pool k",
    "pair": "reading ordinal feature",
}


def load(p):
    with p.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t" if p.suffix == ".tsv" else ","))


class Check:
    def __init__(self, out):
        self.rows = {}
        for report in INDEX:
            for r in load(out / ("after_" + report + ".tsv")):
                key = self.key(report, r)
                assert key not in self.rows
                self.rows[key] = r
        self.n = len(self.rows)

    def key(self, report, row):
        return (report, *(str(row[k]) for k in ("source A B C " + INDEX[report]).split()))

    def check(self, report, **values):
        key = self.key(report, values)
        row = self.rows.pop(key)
        assert row.keys() == values.keys(), (key, row.keys() ^ values.keys())
        for k, v in values.items():
            if isinstance(v, D):
                assert row[k] and abs(D(row[k]) - v) < D("0.00000008"), (key, k, v, row[k])
            else:
                assert row[k] == ("" if v is None else str(v)), (key, k, v, row[k])


def census(data, mask, source, check):
    bounds = {
        r["tag"][-4:]: [1000 * D(r[n]) for n in ("on_whale_s", "off_whale_s")] for r in load(mask)
    }
    by = defaultdict(list)
    role = {}
    times = {}
    tags = defaultdict(list)
    complete = set()
    for i, r in enumerate(load(data / FILES[source]), 2):
        tag = r["Tag"][-4:] if source == "S19A" else r["REC"][2:6]
        if tag not in PRIMARY:
            continue
        v = [D(r["TsTo"]) * 1000]
        n = int(D(r["nClicks"]))
        for j in range(1, n):
            gap = D(r.get("ICI" + str(j)) or "0") * 1000
            if gap <= 0:
                break
            v.append(v[-1] + gap)
        times[i] = v
        tags[tag].extend((t, i) for t in v)
        if len(v) == n:
            complete.add(i)
        if len(v) < 2:
            continue
        if source == "S19A" and not r["Focal"]:
            continue
        role[i] = int(r["Whale"] or 0)
        if role[i] > 0:
            by[tag, r["REC"], r.get("Bout") if source == "S19A" else None].append(i)
    for (tag, _, _), rows in by.items():
        low, high = bounds[tag]
        for c in rows:
            if role[c] != 1 or times[c][1] > high - 1000:
                continue
            t = times[c][1]
            others = [r for r in rows if role[r] > 1 and times[r][1] <= t]
            for a, b in product(others, repeat=2):

                def start(i):
                    return times[i][0]

                x, y = start(a), start(b)
                s = min(x, start(c))
                if (
                    role[a] == role[b]
                    or (y, b) < (x, a)
                    or y - x > 500
                    or s < low
                    or max(start(c), y) - s > 2000
                ):
                    continue
                old = [
                    i
                    for i in rows
                    if i in complete
                    and start(i) >= low
                    and s - start(i) <= 60000
                    and times[i][-1] < s
                ]

                def ratio(i):
                    z = (times[i][1] - start(i)) / (times[c][1] - start(c))
                    return max(z, 1 / z)

                def choose(i):
                    prior = sorted((start(j), j) for j in old if role[j] == role[i])
                    return [j for _, j in reversed(prior[-3:])]

                A, B = choose(a), choose(b)
                own = sorted(
                    (i for i in old if role[i] == 1 and ratio(i) <= D("1.2")),
                    key=lambda i: (ratio(i), -start(i), i),
                )
                solo = [
                    i
                    for i in own
                    if all(k == i or v < start(i) or v > times[i][-1] for v, k in tags[tag])
                ]

                def shared(i, j):
                    return any(k != i and abs(v - times[i][j]) <= 10 for v, k in tags[tag])

                pre = [
                    letter + str(j + 1)
                    for i, letter in zip((a, b, c), "ABC")
                    for j in (0, 1)
                    if shared(i, j)
                ]
                cut = [j + 1 for j in range(2, len(times[c])) if shared(c, j)]
                key = dict(
                    source=source,
                    tag=tag,
                    A=a,
                    B=b,
                    C=c,
                    starts="near" if y - x < 150 else "offset",
                )
                age = t - max(times[a][1], times[b][1])
                floor = max(D(0), 136 - age)

                def lines(indices):
                    return ",".join(map(str, indices))

                check(
                    "triples",
                    **key,
                    ab_ms=y - x,
                    cb_ms=start(c) - y,
                    first_C_ms=t - start(c),
                    age_ms=age,
                    floor_ms=floor,
                    prefix_contact=lines(pre),
                    suffix_contact=lines(cut),
                    history_A=lines(A),
                    history_B=lines(B),
                    isolated=lines(solo),
                    earlier=lines(own),
                    joint_forecast=int(bool(solo and A and B)),
                )

                def suffix(i):
                    return [v - times[i][1] for v in times[i][2:] if v <= times[i][1] + 1000]

                for reading in ("listed", "omit"):
                    sequence = [
                        v for j, v in enumerate(times[c], 1) if reading == "listed" or j not in cut
                    ]
                    z = [v - t for v in sequence[2:] if v <= t + 1000]
                    part = dict(**key, reading=reading)
                    check_clock(data, tag, times[a][:2], times[b][:2], sequence, part, check)
                    for k, i in enumerate(own, 1):
                        f = suffix(i)
                        check(
                            "donors",
                            **part,
                            rank=k,
                            row=i,
                            isolated_rank=solo.index(i) + 1 if i in solo else None,
                            ratio=ratio(i),
                            before_ms=s - start(i),
                            forecast_tail=len(f),
                            actual_tail=len(z),
                            same_count=int(len(f) == len(z)),
                            common_positions=min(len(f), len(z)),
                            largest_error_ms=max((abs(j - h) for j, h in zip(z, f)), default=None),
                        )
                    for j, cap in enumerate((D(550), D(1000))):

                        def censor(seq):
                            return min(seq[j], cap) if len(seq) > j else cap

                        def forecast(v):
                            return min(cap, max(floor, v))

                        u = forecast(censor(z))
                        scored = dict(**part, ordinal=j + 3, observed_ms=censor(z), scored_ms=u)
                        for k, pool in product((1, 3), ("isolated", "all")):
                            donors = (own if pool == "all" else solo)[:k]
                            if donors:
                                v = median(censor(suffix(r)) for r in donors)
                                check(
                                    "forecast",
                                    **scored,
                                    pool=pool,
                                    k=k,
                                    rows=lines(donors),
                                    raw_ms=v,
                                    forecast_ms=forecast(v),
                                    error_ms=forecast(v) - u,
                                )
                        if not (solo and A and B):
                            continue
                        prior = censor(suffix(solo[0]))

                        def pred(i, library):
                            return median(start(i) + times[k][1] - start(k) for k in library) - t

                        p, q = pred(a, A), pred(b, B)
                        X, Y = times[a][1] - t, times[b][1] - t
                        for kind in ("separation", "overlap150"):

                            def feature(d):
                                return abs(d) if kind == "separation" else max(D(0), 150 - abs(d))

                            base, one, two, both = map(feature, (p - q, X - q, p - Y, X - Y))
                            adjustments = [
                                D(0),
                                one - base,
                                two - base,
                                one + two - 2 * base,
                                both - base,
                            ]
                            guesses = {
                                n: forecast(prior + d / 2)
                                for n, d in zip(("own", "A", "B", "add", "joint"), adjustments)
                            }
                            scores = {n: v - u for n, v in guesses.items()}
                            advantage = min(abs(scores[n]) for n in ("own", "A", "B", "add")) - abs(
                                scores["joint"]
                            )
                            check(
                                "pair",
                                **scored,
                                feature=kind,
                                a_pred_rel_C2_ms=p,
                                b_pred_rel_C2_ms=q,
                                a_rel_C2_ms=X,
                                b_rel_C2_ms=Y,
                                expected_ms=base,
                                measured_feature_ms=both,
                                interaction_ms=adjustments[4] - adjustments[3],
                                **{n + "_ms": v for n, v in guesses.items()},
                                **{n + "_error_ms": e for n, e in scores.items()},
                                best_rival_minus_joint_ms=advantage,
                            )


def check_clock(data, tag, a, b, c, part, check):
    """Use the original pressure array. Only 061b contributes a scored combination."""
    if tag not in PRESSURE:
        raw = loadmat(next((data / "S06").glob("*" + tag + "prh*.mat")), variable_names=["p", "fs"])
        PRESSURE[tag] = (raw["p"].ravel(), D(str(raw["fs"].item())))
    p, hz = PRESSURE[tag]

    for path in ("direct", "surface"):

        def echo(t):
            if path == "direct":
                return D(0)
            end = int(t * hz / 1000)
            depths = [
                D(str(p[j]))
                for j in range(end - int(hz) - 2, end + 1)
                if 0 <= j < len(p) and t - 1000 <= j * 1000 / hz < t and -5 <= p[j] <= 1300
            ]
            assert len(depths) >= 5
            return (40000 + 2000 * max(0, median(depths))) / 1435

        def lead(mark, observed):
            q = [(observed - mark) * 10000 / n for n in (9999, 10001)]
            return (
                min(q) - 15 - D(30000) / 1435 - echo(observed),
                max(q) + 15 + D(20000) / 1435 + echo(mark),
            )

        def latest(train, v):
            return tuple(map(min, zip(*(lead(mark, v) for mark in train))))

        first = [latest(seq, c[0]) for seq in (a, b)]
        lo1, hi1 = map(max, zip(*first))
        lo2, hi2 = latest(a + b, c[1])
        new = hi1 < 0 <= lo2
        late = age = lo = hi = None
        for j, t in enumerate(c[2:], 3):
            u, v = latest(a + b, t)
            if t <= c[1] + 1000 and u >= 100:
                late, age, lo, hi = j, t - c[1], u, v
                break
        check(
            "bounds",
            **part,
            path=path,
            early_lo_C1_ms=lo1,
            early_hi_C1_ms=hi1,
            joint_lo_C2_ms=lo2,
            joint_hi_C2_ms=hi2,
            both_new=int(new),
            too_fast_at_100=int(hi2 < 100),
            first_late_ordinal=late,
            after_C2_ms=age,
            joint_lo_late_ms=lo,
            joint_hi_late_ms=hi,
            rejects_cancel=int(new and hi2 < 100 and late is not None),
        )


PRESSURE = {}
if __name__ == "__main__":
    data, mask, out = map(Path, sys.argv[1:])
    audit = Check(out)
    for version in FILES:
        census(data, mask, version, audit.check)
    assert not audit.rows, list(audit.rows)[:3]
    print(audit.n, "rows across five C2 tables checked, including the two arrival models")
