"""Check the Pacific catalogue on three additional hydrophones. No audio export."""

from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path
import sys
from typing import NamedTuple
import numpy as np
from openpyxl import load_workbook
import soundfile as sf
from scipy.ndimage import uniform_filter1d
from scipy.signal import butter, sosfiltfilt, resample_poly

from archive import files
from pending import MS, S, ticks, write
from pacific import Files, annotate, pairs, bridges, cap, inflate, table

ALTERNATE = butter(4, [5000, 22000], fs=500000, btype="bandpass", output="sos")
MAIN = butter(4, [2500, 15000], fs=500000, btype="bandpass", output="sos")
MOVES = (0, -90, -60, -35, 35, 60, 90)
PHONES = ("spare", "first")
BANDS = ("main", "other")


class Wiring(NamedTuple):
    pos: tuple
    a: int
    b: int
    f: int
    extra: tuple

    def setup(self, name):
        return self.extra if name == "spare" else (self.a, self.f, self.b)

    def scale(self, k, r):
        return (self.pos[k] - self.pos[r]) / (self.pos[self.f] - self.pos[self.a])


def hardware(workbook, selection):
    book = load_workbook(workbook, read_only=True, data_only=True)
    records = list(book["1706_Array"].values)
    detections = {r[3]: r for r in list(book["1706_OdontocetesDetections"].values)[1:]}
    times = defaultdict(list)
    for row in table("hawaii-codas-noaa-times.csv"):
        key = row["encounter"]
        if row["species"] != "Sperm whale" or key not in ("2017-07-19", "2017-09-18"):
            continue
        obs = detections[int(row["detection"])]
        window = tuple(datetime.fromisoformat(row[s + "_utc"]) for s in ("start", "end"))
        assert obs[1:3] == window, (obs[3], obs[1:3], window)
        times[key].append(
            tuple(int((u - datetime.fromisoformat(key)).total_seconds()) * S for u in window)
        )
    settings = {}
    for day, n, ports in [
        ("2017-07-19", 3, (3, 4, 2, (5, 0, 1))),
        ("2017-09-18", 8, (0, 1, 3, (2, 4, 5))),
    ]:
        row = records[n - 1]
        assert row[2] <= datetime.fromisoformat(day) <= row[3]
        pos = tuple(abs(x) for x in row[6:18:2])
        settings[day] = Wiring(pos, *ports)
    for run in selection:
        assert any(lo <= run.start <= run.marks[-1] <= hi for lo, hi in times[run.name])
        w = settings[run.name]
        assert abs(abs(w.pos[w.a] - w.pos[w.f]) - run.length) < 1.0e-6
    book.close()
    return settings


class Peak(NamedTuple):
    why: str
    ratio: float
    delay1: float
    delay2: float
    cross1: float
    cross2: float
    center: float
    offset: float
    transformed: float

    @property
    def times(self):
        return np.array([self.center, self.center + self.delay1, self.center + self.delay2])


def matched(ref, x, k, span):
    start = k - len(ref) // 2 - span
    here = x[start : start + len(ref) + 2 * span]
    energy = np.cumsum(np.r_[0.0, here * here])
    den = np.sqrt((ref @ ref) * np.maximum(energy[len(ref) :] - energy[: -len(ref)], 0))
    coeff = np.divide(np.correlate(here, ref, "valid"), den, out=np.zeros_like(den), where=den > 0)
    top = int(np.argmax(coeff))
    return (top - span) / 100, float(coeff[top])


def one(raw, at, w, d, phones, band):
    r, a, b = w.setup(phones)
    x = raw[:, [r, a, b]].T
    y = sosfiltfilt(MAIN if band == "main" else ALTERNATE, x, axis=1)
    z = resample_poly(y, 1, 5, axis=1)
    power = uniform_filter1d(z[0] ** 2, 30)
    peak = 7900 + int(np.argmax(power[7900:8101]))
    ratio = power[peak] / max(np.median(power), 1.0e-18)
    ref = z[0, peak - 80 : peak + 80]
    clipped = np.max(np.abs(x[0, (peak - 80) * 5 : (peak + 80) * 5])) >= 32767 / 32768
    left, rho = matched(ref, z[1], peak, 3400)
    right, gamma = matched(ref, z[2], peak, 3400 if phones == "spare" else 120)
    l1 = left / w.scale(a, r)
    if phones == "spare":
        l2 = right / w.scale(b, r)
        dev = (l1 + l2) / 2 - d
        inconsistent = abs(l1 - l2) > 0.15 + 1.0e-10
    else:
        dev = l1 - d
        inconsistent = abs(right - d * w.scale(b, r)) > 0.10 + 1.0e-10
    reason = "hit"
    if clipped:
        reason = "clipped"
    elif ratio < 4:
        reason = "level"
    elif min(rho, gamma) < 0.5:
        reason = "similarity"
    elif inconsistent:
        reason = "disagreement"
    elif abs(dev) > 0.25 + 1.0e-10:
        reason = "direction"
    center = at + (peak - 8000) / 100
    return Peak(
        reason, ratio, left, right, rho, gamma, center, dev, center - (dev + d) * w.scale(r, w.a)
    )


def evidence(data, paths, selection, sweep=None):
    config = hardware(paths["survey"], selection)
    tape = Files()
    offsets = {r["file"]: ticks(r["start"]) for r in table("hawaii-codas-minutes.csv")}
    jobs = defaultdict(list)
    for row in selection:
        w = config[row.name]
        for j, t in enumerate(row.marks, 1):
            file = tape.lookup(row.name, t)
            assert file in paths
            for phones in PHONES:
                r = w.setup(phones)[0]
                delta = row.delay * (w.scale(r, w.a) + w.scale(r, w.b)) / 2 if sweep is None else 0
                for shift in MOVES:
                    index = round(((t - offsets[file]) / MS + delta + shift) * 500)
                    jobs[file].append((index, row, j, phones, shift))
    fits = {}
    for stem, items in sorted(jobs.items()):
        with sf.SoundFile(paths[stem]) as src:
            assert src.channels == 6 and src.samplerate == 500000
            start = stop = -1
            for index, row, j, phones, shift in sorted(items):
                low, high = index - 40000, index + 40000
                if low >= 0 and high <= len(src):
                    if start < 0 or high > stop:
                        start = low
                        src.seek(start)
                        raw = src.read(
                            min(1500000, len(src) - start), dtype="float64", always_2d=True
                        )
                        stop = start + len(raw)
                    cut = raw[low - start : high - start]
                    assert len(cut) == 80000
                else:
                    cut = None
                for band in BANDS if shift == 0 else ("main",):
                    at = offsets[stem] / MS + index / 500
                    z = (
                        None
                        if cut is None
                        else (
                            one(cut, at, config[row.name], row.delay, phones, band)
                            if sweep is None
                            else sweep(cut, at, config[row.name], row, j, phones, shift, band)
                        )
                    )
                    fits[row.line, j, phones, shift, band] = z
                    if shift == 0:
                        data["pulses"].append(
                            dict(
                                line=row.line,
                                mark=j,
                                set=phones,
                                band=band,
                                status="edge" if z is None else z.why,
                                delay_error=None if z is None else z.offset,
                                level=None if z is None else z.ratio,
                                lagA=None if z is None else z.delay1,
                                lagB=None if z is None else z.delay2,
                                scoreA=None if z is None else z.cross1,
                                scoreB=None if z is None else z.cross2,
                                peak_minus_mark=None
                                if z is None
                                else z.transformed - row.marks[j - 1] / MS,
                            )
                        )
    return fits


def bridge(x, y, z, passed):
    found = bool(x and y and z and all(q.why == "hit" for q in (x, y, z)))
    if not found:
        return False, False, None, None
    near = min(y.center - x.center, z.center - y.center)
    ok = passed and near > 1 and x.transformed < y.transformed < z.transformed
    first = y.times - x.times
    second = z.times - y.times
    every = ok and min(first) > 0 and min(second) > 0
    return ok, every, min(cap(inflate(t)) for t in second), float(min(second))


def pairs_report(data, fits, ps, selection):
    supported = {}
    details = {}
    for band in BANDS:
        for phones in PHONES:
            for shift in MOVES if band == "main" else (0,):
                handle = phones, shift, band
                statuses = Counter()
                counts = {}
                for row in selection:
                    y = [fits[row.line, j, *handle] for j in range(1, len(row.marks) + 1)]
                    ss = Counter("edge" if z is None else z.why for z in y)
                    statuses.update(ss)
                    n = ss["hit"]
                    passed = n >= 3 and n * 4 >= 3 * len(y)
                    supported[row.line, *handle] = passed
                    counts[row.line] = passed
                    if not shift:
                        data["rows"].append(
                            dict(
                                set=phones,
                                band=band,
                                line=row.line,
                                n=len(y),
                                hits=n,
                                passing=int(passed),
                            )
                        )
                records = []
                for p in ps:
                    for r, q, k, j, elapsed, d in bridges(p):
                        row = r.line, q.line, k, j
                        a = counts[r.line] and counts[q.line]
                        marks = [
                            fits[i, n, *handle]
                            for i, n in ((r.line, k), (q.line, j), (r.line, k + 1))
                        ]
                        ok, every, window, short = bridge(*marks, a)
                        rec = dict(
                            C=p.c.line,
                            B=p.b.line,
                            main=int(p.main),
                            loud=int(p.loud),
                            entry=int(q == p.b and j == 1),
                            recipient=r.line,
                            cue=q.line,
                            k=k,
                            j=j,
                            elapsed=elapsed / MS,
                            wait=d / MS,
                            rows=int(a),
                            passes=int(ok),
                            ordered=int(every),
                            short=short,
                            max_ms=window,
                        )
                        details[row, handle] = rec
                        records.append(rec)
                data["bands"].append(
                    dict(
                        set=phones,
                        band=band,
                        shift=shift,
                        total=sum(statuses.values()),
                        **{
                            w: statuses[w]
                            for w in (
                                "hit",
                                "edge",
                                "clipped",
                                "level",
                                "similarity",
                                "disagreement",
                                "direction",
                            )
                        },
                        rows=len(counts),
                        good=sum(counts.values()),
                        choices=len(records),
                        passing=sum(v["passes"] for v in records),
                        all_order=sum(v["ordered"] for v in records),
                        entries=sum(v["entry"] * v["passes"] for v in records),
                        main=sum(v["entry"] * v["main"] * v["passes"] for v in records),
                    )
                )
    for (row, handle), item in details.items():
        if handle != ("spare", 0, "main"):
            continue
        evidence = [details[row, (p, 0, b)] for p in PHONES for b in BANDS]
        strict = all(r["ordered"] for r in evidence)
        data["links"].append(
            dict(
                **item,
                alternate=evidence[1]["passes"],
                original=evidence[2]["passes"],
                strict=int(strict),
                strict_max=max(
                    min(evidence[i]["max_ms"], evidence[i + 2]["max_ms"]) for i in (0, 1)
                )
                if strict
                else None,
            )
        )
    return supported


def three(data, supported, fits):
    for band in BANDS:
        for phones in PHONES:
            rows = all(supported[n, phones, 0, band] for n in (429, 430, 431))
            opening, a, b, following = pts = [
                fits[i, j, phones, 0, band] for i, j in [(429, 1), (430, 1), (431, 1), (429, 2)]
            ]
            present = all(x is not None and x.why == "hit" for x in pts)
            for k in range(3):
                if present:
                    seq = [x.times[k] for x in pts]
                    order = all(y > x for x, y in zip(seq, seq[1:]))
                    gap = seq[2] - seq[1]
                    lead = seq[-1] - max(seq[1:3])
                    early = seq[1] - seq[0]
                    upper = cap(inflate(lead))
                    near = inflate(abs(gap)) <= 150
                else:
                    order = False
                    gap = lead = early = upper = near = None
                data["three"].append(
                    dict(
                        set=phones,
                        band=band,
                        index=k,
                        rows=int(rows),
                        marks=int(present),
                        ordered=int(order),
                        first_after_ms=early,
                        apart_ms=gap,
                        within_150=int(near) if near is not None else None,
                        remaining_ms=lead,
                        max_ms=upper,
                    )
                )


def run(root, out):
    paths = {p.stem: p for p in files(root, "HICEAS")}
    candidates = [p for p in pairs(annotate()[0]) if p.main or p.loud]
    selection = sorted({x for p in candidates for x in (p.c, p.b)})
    data = defaultdict(list)
    fits = evidence(data, paths, selection)
    good = pairs_report(data, fits, candidates, selection)
    three(data, good, fits)
    for k, v in data.items():
        write(out, "pacific_" + k, v)
    print(
        "Selected",
        len(candidates),
        "pairs",
        len(selection),
        "rows",
        len(data["links"]),
        "crossings",
    )


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
