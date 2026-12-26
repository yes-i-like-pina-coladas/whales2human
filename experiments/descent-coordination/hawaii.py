"""Rebuild the five development panels from the NOAA/HICEAS clock and S08 tables."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from datetime import datetime
import hashlib
from itertools import combinations
from pathlib import Path
import sys
import numpy as np
from records import PARENT, read_csv, verify
from geometry import score, closest, TOL

FILES = {
    "hawaii-codas.csv": "04df1e8bec4fb3bce690b22d05907c230fab2968a7a2e4c9f48d2c12a0f99ba0",
    "hawaii-codas-noaa-times.csv": "5e3e488acaa83005b6c9070aa6532666286989fdee9e34003fa3a599cb10e8f7",
    "hawaii-codas-minutes.csv": "f99bafc2a8d71b2bba0a93c9436eb7cd1e423d7e06c8159ae1d3ecbb8f7532e8",
    "hawaii-codas-encounters.csv": "5967a39e721ffb9d7ab20a0d706ecfa26fd75d4eb28d6e7bb45540c433f7ea66",
    "far-groups.sha256": "4d2fdaa877f3c9b1e15ab521b4498bdd43126f07e321ad2d3451a8159ceb9bd7",
    "beat-clicks.md5": "dc3f61c22729caebf280d5829c0ba186f3821a83dcff2c9241c792a294ce489c",
}
WAVE = {
    "1706_20170719_004046_861": "d6aa4d1a59d6a85b56dd614fe906b9cfc8798fae9b5cea145563c48f79a0dbda",
    "1706_20170719_004746_862": "97bc2bb314bdb52bc0e61d3bc82da947ebc2e7a82fb1f230b787c1cd22f238f6",
    "1706_20170719_013446_862": "4ad512795d0edbcf759d50f71643a294a83755f041ffec1e6fd03b9d5138a91e",
    "1706_20170918_202420_615": "5e23c82eb587d6612bd113d29d00ba11f96ef0d17d72d8154e8edff7efcd50c1",
}
FIELDS = {
    "2017-07-16": "1706-41",
    "2017-07-19": "1706-58",
    "2017-07-31": "1706-121",
    "2017-09-18": "1706-285",
    "2017-10-28": "1705-264",
}
SETS = [(429, 430, 431), (524, 525), (805, 806), (1314, 1315)]


@dataclass
class Entry:
    line: int
    day: str
    start: int
    end: int
    times: np.ndarray
    delay: int
    other: bool
    strict: bool


def inventory(folder):
    for file, h in FILES.items():
        verify(PARENT / file, h)
    manifest = {}
    for file in ("far-groups.sha256", "beat-clicks.md5"):
        for line in (PARENT / file).read_text().splitlines():
            if line:
                h, name, *_ = line.split()
                manifest[Path(name).stem] = h
    paths = []
    for stem, digest in WAVE.items():
        path = folder / "S08" / (stem + ".flac")
        with path.open("rb") as f:
            if hashlib.file_digest(f, "sha256").hexdigest() != digest:
                raise ValueError(f"S08 hash {stem}")
            f.seek(0)
            h = manifest[stem]
            # Repository source manifests for July and September respectively.
            if h != digest and (
                len(h) != 32 or hashlib.file_digest(f, "md5").hexdigest() != h
            ):
                raise ValueError(f"Original hash {stem}")
        paths.append(path)
    print("verified S08 minutes", len(paths))
    wires = {
        r["encounter"]: r
        for r in read_csv(PARENT / "hawaii-codas-encounters.csv")
        if r["encounter"] in FIELDS
    }
    assert {k: r["field_encounter"] for k, r in wires.items()} == FIELDS
    labels = defaultdict(list)
    for r in read_csv(PARENT / "hawaii-codas-noaa-times.csv"):
        day = r["encounter"]
        if day in FIELDS:
            bounds = [
                int(
                    (
                        datetime.fromisoformat(r[k]) - datetime.fromisoformat(day)
                    ).total_seconds()
                )
                * 10**6
                for k in ("start_utc", "end_utc")
            ]
            labels[day].append((*bounds, r["species"]))
    calls = {}
    counts = Counter()
    for i, r in enumerate(read_csv(PARENT / "hawaii-codas.csv"), 2):
        day = r["encounter"]
        if day not in FIELDS:
            continue
        counts["all"] += 1
        if float(r["likely"]) < 0.5:
            continue
        counts["likely"] += 1
        start, end = [round(float(r[k]) * 1e6) for k in ("start", "end")]
        animals = {name for a, b, name in labels[day] if a <= start < b}
        if "Sperm whale" not in animals:
            continue
        other = len(animals) > 1
        strict = not set(r["flags"].split()).intersection(
            "double echo endfire turning loose edge".split()
        )
        t = start + np.cumsum(
            [0] + [round(float(x) * 1000) for x in r["gaps_ms"].split()]
        )
        assert len(t) == int(r["clicks"])
        calls[i] = Entry(
            i, day, start, end, t, round(float(r["delay_ms"]) * 1000), other, strict
        )
    print(dict(counts))
    return calls, wires


def separate(x, y, guard=1000):
    if abs(x.delay - y.delay) < guard:
        return False
    lags = x.times[:, None] - y.times
    if np.min(abs(lags)) <= 2000:
        return False
    # In a sorted sequence the earliest available feasible pairing is optimal.
    for low in np.unique(lags):
        i = j = count = 0
        while i < len(x.times) and j < len(y.times):
            r = lags[i, j]
            if r < low:
                i += 1
            elif r > low + 2000:
                j += 1
            else:
                count += 1
                if count == 3:
                    return False
                i += 1
                j += 1
    return True


def panel(calls, strict=True, solo=False, guard=1000):
    rows = [
        x
        for x in calls.values()
        if (not strict or x.strict) and (not solo or not x.other)
    ]
    sets = []
    for day in FIELDS:
        seq = [x for x in rows if x.day == day]
        for t in sorted({x.start for x in seq}):
            active = [x for x in seq if x.start <= t < x.end]
            choice = next(
                group
                for k in range(len(active), 0, -1)
                for group in combinations(active, k)
                if all(separate(x, y, guard) for x, y in combinations(group, 2))
            )
            sets.append(tuple(x.line for x in choice))
    return sets


def place(x, y):
    if x.start > y.start:
        x, y = y, x
    gap = y.start - x.start
    if not 0 < gap < 150000:
        return "start", None
    if min(len(x.times), len(y.times)) < 3:
        return "short", None
    a, b = (x.times - x.start) * 1e-6, (y.times - y.start) * 1e-6
    low = gap // 50000 * 50000
    ticks = gap + np.arange(-200, 201) * 250
    ticks = ticks[(ticks > 0) & (ticks >= low) & (ticks < low + 50000)]
    offsets = ticks * 1e-6
    permitted = (np.minimum(a[-1] - offsets, b[-1]) >= 0.1 - TOL) & (
        closest(a, b + offsets[:, None]) > 0.002 + TOL
    )
    if not permitted[ticks == gap].item():
        return "duration/contact", None
    vals = score(a, b, offsets)
    use = permitted & np.isfinite(vals)
    if use.sum() < 25 or not use[ticks == gap].item():
        return "choices", None
    actual = vals[ticks == gap].item()
    better = int((vals[use] > actual + TOL).sum())
    gaps = np.diff(
        np.sort(
            np.column_stack([np.tile(a, (len(ticks), 1)), b + offsets[:, None]]), axis=1
        ),
        axis=1,
    ).max(axis=1)
    return ("top" if better * 10 < use.sum() else "other"), (
        better,
        int(use.sum()),
        round(float(actual - vals[use].mean()), 5),
        round(float(gaps[ticks == gap].item() * 1e3), 2),
        round(float(1 - gaps[ticks == gap].item() / gaps[use].mean()), 5),
    )


def show(calls, sets):
    edges = sorted({pair for z in sets for pair in combinations(z, 2)})
    cnt = Counter()
    for i, j in edges:
        r, info = place(calls[i], calls[j])
        cnt[r] += 1
        if info or (i, j) in SETS:
            print(
                "  lines, onset ms, status, better, choices, gain, longest ms, saved",
                i,
                j,
                abs(calls[j].start - calls[i].start) / 1000,
                r,
                info,
            )
    print("unique edges of selected sets", len(edges), dict(cnt))


def main(folder):
    calls, _ = inventory(folder)
    for strict, solo in [(False, False), (True, False), (True, True)]:
        for guard in (1000, 2000):
            sets = panel(calls, strict, solo, guard)
            print(
                "strict",
                strict,
                "solo",
                solo,
                "guard",
                guard,
                len(sets),
                dict(sorted(Counter(map(len, sets)).items())),
            )
            if strict and guard == 1000:
                assert [z for z in sets if len(z) > (1 if solo else 2)] == (
                    SETS[1:] if solo else SETS[:1]
                )
                print("selected", [(z, calls[z[0]].day) for z in sets if len(z) > 1])
                show(calls, sets)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
