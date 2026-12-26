"""How much did C's own first two clicks predict before the entry?"""

import argparse
from collections import defaultdict
from math import log
from pathlib import Path
from statistics import mean
from typing import NamedTuple

import numpy as np
from scipy.signal import firwin
import soundfile as sf

from archive import sheets, scene_set
from choice import candidate, long, twin
from news import gap
from pending import MS, S, panel, write
from sound import features, sample


FIR = firwin(121, (2000, 25000), window="hamming", pass_zero=False, fs=60000)
METHODS = ["all", "timing", "recent", "spectral", "level", "joint"]


class Sound(NamedTuple):
    spectrum: tuple
    raw: tuple
    clipped: bool
    near: bool


def measure(c, seq, raw):
    spectrum = []
    loud = []
    near = False
    for t in c.marks[:2]:
        k = sample(t)
        clip = raw[k - 300 : k + 900]
        assert len(clip) == 1200
        y = np.convolve(clip, FIR, mode="same")
        j = 180 + int(abs(y[180:421]).argmax())
        spectrum.append(features(y[j - 120 : j + 600])[0])
        loud.append(float(abs(clip[180:421]).max()))
        near |= any(abs(q - t) <= 15 * MS for z in seq if z.line != c.line for q in z.marks)
    return Sound(tuple(spectrum), tuple(loud), max(loud) >= 0.999, near)


def status(x, stop):
    if not (x.focal and candidate(x)):
        return "outside"
    if len(x.marks) >= 3 and x.marks[2] <= x.marks[1] + 20 * MS:
        return "already"
    if x.start < 5 * MS or x.marks[1] + 700 * MS > stop:
        return "edge"
    return "available"


def scoreable(x):
    return len(x.marks) >= 3 and x.marks[2] <= x.marks[1] + 700 * MS


def metrics(x, y, cache):
    s, h = cache[x.line], cache[y.line]
    a, b = gap(x), gap(y)
    return dict(
        timing=max(a, b) / min(a, b),
        spectral=sum(1 - float(p @ q) for p, q in zip(s.spectrum, h.spectrum, strict=True)),
        level=sum(
            abs(log(max(1e-9, p)) - log(max(1e-9, q))) for p, q in zip(s.raw, h.raw, strict=True)
        ),
    )


def ordered(x, neighbors, cache):
    dist = {z.line: metrics(x, z, cache) for z in neighbors}

    def recent(z):
        return -z.start, z.line

    result = {"all": neighbors, "recent": sorted(neighbors, key=recent)}
    total = defaultdict(int)
    for k in ("timing", "spectral", "level"):
        order = sorted(neighbors, key=lambda z: (dist[z.line][k], recent(z)))
        result[k] = order
        for i, z in enumerate(order, 1):
            total[z.line] += i
    result["joint"] = sorted(neighbors, key=lambda z: (total[z.line], recent(z)))
    return result


def estimate(x, options, cache):
    prior = [z for z in options if z.start < x.start and scoreable(z) and z.marks[2] < x.start]
    n = sum(long(z) for z in prior)
    forecast = dict(n=len(prior), n_long=n)
    orders = ordered(x, prior, cache)
    for k in METHODS:
        rows = orders[k] if k == "all" else orders[k][:5]
        forecast[k] = (1 + sum(long(z) for z in rows)) / (2 + len(rows)) if rows else None
        if k != "all":
            forecast[k + "_closest"] = rows[0].line if rows else None
            forecast[k + "_class"] = long(rows[0]) if rows else None
    return forecast


def cut(seq, t):
    return [v._replace(marks=tuple(q for q in v.marks if q <= t)) for v in seq if v.start <= t]


def eligible(seq, stop, cache, clean):
    return [
        z
        for z in seq
        if status(z, stop) == "available"
        and (not clean or not (cache[z.line].clipped or cache[z.line].near))
    ]


def analyze(info, seq, limits, raw, data):
    name, cohort = info["name"], info["panel"]
    stop = limits[1]
    pool = eligible(seq, stop, {}, False)
    cache = {z.line: measure(z, seq, raw) for z in pool}
    for clean in (False, True):
        block = eligible(seq, stop, cache, clean)
        for x in block:
            prefix = cache[x.line]
            forecast = estimate(x, block, cache)
            t = x.marks[1] + 20 * MS
            # A second pass without any later annotation or audio.
            past = cut(seq, t)
            observed = next(z for z in past if z.line == x.line)
            limited = measure(observed, past, raw[: t * 60000 // S + 1])
            assert prefix[1:] == limited[1:]
            assert np.array_equal(prefix.spectrum, limited.spectrum)
            check = estimate(observed, eligible(past, stop, cache, clean), cache)
            assert check == forecast
            data["prefix_forecast"].append(
                dict(
                    cohort=cohort,
                    file=name,
                    clean=int(clean),
                    C=x.line,
                    clip=int(prefix.clipped),
                    near=int(prefix.near),
                    outcome=long(x) if scoreable(x) else None,
                    **forecast,
                )
            )
        data["prefix_flow"].append(
            dict(
                cohort=cohort,
                file=name,
                clean=int(clean),
                openings=sum(v.focal is True and candidate(v) for v in seq),
                past_decision=sum(status(v, stop) == "already" for v in seq),
                edge=sum(status(v, stop) == "edge" for v in seq),
                usable=len(block),
                known=sum(scoreable(v) for v in block),
            )
        )
    by, masks = scene_set({name: (seq, limits)}, False)
    for p in panel(by, masks, ks=(2,)):
        if not twin(p, p.c) or p.c not in pool:
            continue
        choices = [v for v in p.controls if v in pool]
        orders = ordered(p.c, choices, cache)
        for x in choices:
            data["prefix_controls"].append(
                dict(
                    file=name,
                    C=p.c.line,
                    B=p.b.line,
                    u=p.u / MS,
                    control=x.line,
                    earlier=int(x.start < p.c.start),
                    clipped=int(cache[x.line].clipped),
                    near=int(cache[x.line].near),
                    kind=long(x),
                    **metrics(p.c, x, cache),
                    joint_rank=orders["joint"].index(x) + 1,
                )
            )


def summaries(rows):
    for cohort in ("core", "disputed"):
        for clean in (0, 1):
            for mixed in (0, 1):
                subset = [
                    r
                    for r in rows
                    if r["cohort"] == cohort
                    and r["clean"] == clean
                    and r["outcome"] is not None
                    and r["n"]
                    and (not mixed or 0 < r["n_long"] < r["n"])
                ]
                groups = defaultdict(list)
                for r in subset:
                    groups[r["file"]].append(r)
                for k in METHODS + [m + "_class" for m in METHODS if m != "all"]:

                    def brier(v):
                        return mean((x[k] - x["outcome"]) ** 2 for x in v) if v else None

                    errors = {key: brier(v) for key, v in groups.items()}
                    stat = dict(cohort=cohort, clean=clean, mixed=mixed, method=k)
                    for key, v in groups.items():
                        yield dict(
                            **stat,
                            file=key,
                            n=len(v),
                            files=1,
                            long=sum(x["outcome"] for x in v),
                            pooled=errors[key],
                            equal=errors[key],
                            min_omit=None,
                            max_omit=None,
                        )
                    omit = (
                        [mean(v for h, v in errors.items() if h != q) for q in errors]
                        if len(groups) > 1
                        else []
                    )
                    yield dict(
                        **stat,
                        file="*",
                        n=len(subset),
                        files=len(groups),
                        long=sum(x["outcome"] for x in subset),
                        pooled=brier(subset),
                        equal=mean(errors.values()) if errors else None,
                        min_omit=min(omit, default=None),
                        max_omit=max(omit, default=None),
                    )


def run(root, out):
    data = defaultdict(list)
    for info, seq, limits in sheets(root, "S04"):
        if info["panel"] in ("core", "disputed"):
            raw, fs = sf.read(root / "S04" / (info["name"] + ".flac"))
            assert fs == 60000
            analyze(info, seq, limits, raw, data)
    data["prefix_brier"] = list(summaries(data["prefix_forecast"]))
    for key, rows in data.items():
        write(out, key, rows)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
