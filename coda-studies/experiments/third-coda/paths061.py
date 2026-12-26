"""Arrival order if a recorded mark can be a reflection. See paths-plan.md."""

import argparse
from decimal import Decimal as D
from itertools import combinations, product
from math import ceil, floor
from pathlib import Path

import numpy as np
from scipy.io import loadmat

import credit
import fetch
from records import DEPLOY, input_rows, verify

BLOCKS = [(418, 423), (558, 560), (576, 580), (752, 756), (823, 826), (830, 832), (962, 964)]
STARTS = {418: 421, 558: 558, 962: 962}
DEPTH_ERROR = D("5.76")
EFFECTIVE = D("1.435")  # metres per ms
B_FILE = "S06/sw15_061bprh10.mat"
# #904 frame-qc table, Jacobs et al. S06 v2, CC BY 4.0. Not in the original replay.
C_PIN = {
    "path": "S06/sw15_061cprh10.mat",
    "sha256": "be609b63d2a8ba9a4d7e23b41a7eacd070009fd6d3e4eaf0a24536f62df9caa2",
    "bytes": "31003776",
    "url": "https://elsevier.digitalcommonsdata.com/public-files/datasets/msvscjgtfp/files/3c1456de-323f-4367-a277-e6e1c3156c4d/file_downloaded",
}


def pressure(path):
    v = loadmat(path, variable_names=["p", "fs"])
    if v["fs"].item() != 10:
        raise ValueError("unexpected sampling rate")
    return v["p"].astype(float).flatten()


def read(root, download=False):
    items = list(fetch.inventory(root, ["core"], True, quick=True))
    (b,) = input_rows({B_FILE})
    items.extend([(b, root), (C_PIN, root)])
    if len(items) != 4:
        raise ValueError("expected four files")
    if download:
        for record, base in items:
            fetch.obtain(record, base)
    paths = {r["path"]: verify(base / r["path"], r["sha256"], r["bytes"]) for r, base in items}
    (labels,) = [p for k, p in paths.items() if k.startswith("S19A/")]
    data, wear = credit.read(labels, DEPLOY)
    return data, wear, pressure(paths[B_FILE]), pressure(paths[C_PIN["path"]])


def span_limit(later, earlier):
    """Minimum true difference in ms, using the unfavorable clock rate."""
    d = later - earlier - 15
    return d / (D("1.0001") if d >= 0 else D("0.9999"))


def windows(calls, h):
    if any(not x.complete or x.tag != "061b" for x in calls):
        raise ValueError("check tag and marks")
    x = floor(min(x.start for x in calls) / 1000) - 2
    y = ceil(max(x.times[-1] for x in calls) / 1000) + 2
    # Second clock lower endpoint floor(x - 3833.8352), upper y - 3832.
    return (x, y), (x - h, y + h), (x - 3834 - h, y - 3832 + h), (x + 4986 - h, y + 4986 + h)


def covered(key, span, wear):
    a, b = wear[key]
    return a <= span[0] * 1000 and span[1] * 1000 < b


def depths(p, span):
    i, j = (10 * k for k in span)
    if i < 0 or j >= len(p) or j < i:
        raise ValueError("missing depth")
    series = p[i : j + 1]
    if not np.all(np.isfinite(series)):
        raise ValueError("nonfinite depth")
    return max(D(), D(float(min(series))) - DEPTH_ERROR), max(
        D(), D(float(max(series))) + DEPTH_ERROR
    )


def distance(a, b):
    # Vertical offset of either source from the other tag.
    gap = max(a[0] - b[1], b[0] - a[1])
    return max(D(), gap - 10)


def increase(d):
    # Lower bound for elapsed (Q -> C on c) minus (Q -> C on b), ms.
    return 2 * (d / D("1.55") - 10 / EFFECTIVE) - 30


def scenarios(data, line, disputed):
    row = range(line, line + 3)
    maybe = sorted((k, i) for k, i in disputed if k in row)
    for bits in product([0, 1], repeat=len(maybe)):
        omit = {x for x, b in zip(maybe, bits) if b}
        trains = [[t for i, t in enumerate(data[k].times, 1) if (k, i) not in omit] for k in row]
        if min(map(len, trains)) < 3:
            raise ValueError("fewer than three marks")
        yield trains


def pairs(x, y, echo):
    """Maximum injective matches. Sorting makes the earlier compatible choice safe."""
    i = j = n = 0
    while i < len(x) and j < len(y):
        if span_limit(x[i], y[j]) > echo:
            j += 1
        elif span_limit(y[j], x[i]) > echo:
            i += 1
        else:
            n += 1
            i += 1
            j += 1
    return n


def margins(trains, echo):
    a, b, c = trains
    to_ear = echo + 20 / EFFECTIVE
    incoming = to_ear + 10 / EFFECTIVE
    ans = []
    for emitted in c[:2]:
        ans.extend(
            [
                span_limit(emitted, max(a[0], b[0])) - incoming,
                span_limit(a[-1], emitted) - to_ear,
                span_limit(b[-1], emitted) - to_ear,
            ]
        )
    ans.extend(
        [
            span_limit(b[1], c[0]) - to_ear,
            span_limit(c[1], b[1]) - incoming,
            span_limit(min(t[-1] for t in trains), max(t[0] for t in trains)) - echo,
        ]
    )
    return ans


def put(*values):
    print(*(f"{v:.6f}" if isinstance(v, D) else v for v in values), sep="\t")


def report(root, download=False):
    data, wear, p, q = read(root, download)
    optional = {u for group in credit.components(data, 10) for u in group}
    print("SEARCH lo hi b_start b_stop c_start c_stop b_ok c_ok a_ok".replace(" ", "\t"))
    print(
        "BOUNCE A guard_s subsets max_z_m echo_ms C1_after_both Aend_after_C1 Bend_after_C1 C2_after_both Aend_after_C2 Bend_after_C2 B2_after_C1 C2_after_B2 common_span".replace(
            " ", "\t"
        )
    )
    print(
        "COPY A guard_s rows original_matches original_unmatched max_matches min_unmatched".replace(
            " ", "\t"
        )
    )
    print(
        "SECOND A guard_s b_min b_max c_min c_max distance_m required_increase_ms".replace(
            " ", "\t"
        )
    )
    for low, high in BLOCKS:
        calls = [data[i] for i in range(low, high + 1)]
        for h in (1, 10, 30, 60):
            target, bb, cc, aa = windows(calls, h)
            ok = [covered(k, t, wear) for k, t in zip(("061b", "061c", "061a"), (bb, cc, aa))]
            if h == 30:
                put("SEARCH", low, high, *target, *cc, *map(int, ok))
            if not all(ok[:2]):
                raise ValueError("uncertain b or c attachment")
            if low not in STARTS:
                continue
            line = STARTS[low]
            b = depths(p, bb)
            echo = 2 * b[1] / EFFECTIVE
            cases = list(scenarios(data, line, optional))
            bounds = [min(v) for v in zip(*(margins(k, echo) for k in cases))]
            put("BOUNCE", line, h, len(cases), b[1], echo, *bounds)
            for i, j in combinations(range(3), 2):
                counts = [pairs(t[i], t[j], echo) for t in cases]
                unpaired = [min(len(t[i]), len(t[j])) - n for t, n in zip(cases, counts)]
                put(
                    "COPY",
                    line,
                    h,
                    "ABC"[i] + "ABC"[j],
                    counts[0],
                    unpaired[0],
                    max(counts),
                    min(unpaired),
                )
            if h >= 10:
                c = depths(q, cc)
                d = distance(b, c)
                put("SECOND", line, h, *b, *c, d, increase(d))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument(
        "--fetch", action="store_true", help="retrieve missing files for this supplement only"
    )
    opt = parser.parse_args()
    report(opt.root, opt.fetch)
