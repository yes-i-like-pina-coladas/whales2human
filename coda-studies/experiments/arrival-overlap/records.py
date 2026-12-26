"""Read the pinned views. All times are integer microseconds on the recorder."""

import csv
import subprocess
from collections import Counter, defaultdict
from dataclasses import dataclass
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
from pathlib import Path

import numpy as np
import xlrd
from scipy.io import loadmat

E = Path(__file__).resolve().parents[1]
S = 1_000_000
TRAIN = "106a 114b 119a 061b 078a 085a 090b".split()
LATER = "091a 097a 100a 103a 115b 134a".split()
PANELS = [[tag[:3] for tag in group] for group in (TRAIN, LATER)] + [["140", "143"]]
STOP = dict(zip(TRAIN, (30655, 23390, 33470, 26830, 35600, 34260, 32485)))
S19 = "dswp-2014-2016-retagged-maor-2025.csv"
PINS = {S19: "17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856"}
for manifest in ["inputs", "translator/sensors", "may-audio", "sensor-shape"]:
    for line in (E / (manifest + ".sha256")).read_text().splitlines():
        if line.strip():
            digest, name = line.split()
            if PINS.setdefault(Path(name).name, digest) != digest:
                raise ValueError(name)


@lru_cache(None)
def checked(f):
    if sha256(f.read_bytes()).hexdigest() != PINS[f.name]:
        raise ValueError("Input differs: " + f.name)
    return f


def us(x):
    return round(float(x) * S)


@dataclass(frozen=True)
class Call:
    tag: str
    view: str
    line: int
    b: bool
    clicks: tuple

    @property
    def t(self):
        return self.clicks[0]

    @property
    def end(self):
        return self.clicks[-1]

    @property
    def gaps(self):
        return tuple(v - u for u, v in zip(self.clicks, self.clicks[1:]))


def same(x, y):
    return len(x.clicks) == len(y.clicks) and all(
        abs(a - b) <= 2000 for a, b in zip(x.gaps, y.gaps)
    )


def raw(root):
    series = defaultdict(list)
    skips = Counter()
    with checked(root / "S19A" / S19).open(encoding="utf-8-sig", newline="") as f:
        for i, r in enumerate(csv.DictReader(f), 2):
            tag = r["Tag"][2:]
            if r["Focal"] not in ("0.0", "1.0"):
                skips["S19A unknown"] += 1
                continue
            n = int(float(r["nClicks"]))
            ticks = [us(r["TsTo"])]
            for j in range(1, min(41, n)):
                v = r["ICI" + str(j)]
                if not v or us(v) <= 0:
                    break
                ticks.append(ticks[-1] + us(v))
            if len(ticks) != n or n < 2:
                skips["S19A incomplete"] += 1
                continue
            series[tag].append(Call(tag, tag, i, r["Focal"] == "1.0", tuple(ticks)))
    if i != 3934:
        raise ValueError("S19A rows")
    for file in sorted(k for k in PINS if k.endswith(".xls") and k.startswith("sw14")):
        f = checked(root / "S04" / file)
        checked(f.with_suffix(".flac"))
        sheet = xlrd.open_workbook(str(f)).sheet_by_index(0)
        if set(sheet.col_values(1)[1:]) - {0, 1}:
            skips["S04 unknown sheets"] += 1
            skips["S04 unknown rows"] += sheet.nrows - 1
            continue
        for j in range(1, sheet.nrows):
            clicks = tuple(us(x) for x in sheet.row_values(j)[4:] if x != "")
            if len(clicks) < 2 or any(u >= v for u, v in zip(clicks, clicks[1:])):
                skips["S04 incomplete"] += 1
                continue
            series[f.stem].append(
                Call(file[2:6], f.stem, j + 1, sheet.cell_value(j, 1) == 1, clicks)
            )
    for group in series.values():
        group.sort(key=lambda c: (c.t, c.line))
    print("input exceptions", dict(skips))
    return series


def conflicts(series):
    bins = defaultdict(list)
    for group in series.values():
        for c in group:
            if c.b:
                bins[c.tag[:3], len(c.clicks)].append(c)
    return {
        c
        for seq in bins.values()
        for x, y in combinations(seq, 2)
        if x.tag != y.tag and same(x, y)
        for c in (x, y)
    }


def read(root):
    series = raw(root)
    bad = conflicts(series)
    print("conflict rows all views", dict(sorted(Counter(c.tag for c in bad).items())))
    inputs = {}
    for view, group in series.items():
        tag = group[0].tag
        if tag in TRAIN + LATER:
            (name,) = [k for k in PINS if k.endswith(".mat") and k[5:9] == tag]
            mat = loadmat(
                checked(root / "S06" / name),
                squeeze_me=True,
                variable_names=["fs", "p", "pitch"],
            )
            fs = float(mat["fs"])
            stop = min(int(S * len(mat["p"]) / fs), (STOP.get(tag, 10**6) - 30) * S)
            sensor = (fs, mat["p"], mat["pitch"])
        elif view.startswith("sw14") and view not in {
            "sw140b_Coda_" + str(i) for i in [19, 21, 26, 27]
        } | {"sw143a_Coda_8"}:
            file = checked(root / "S04" / (view + ".flac"))
            # FLAC STREAMINFO contains the rate, channel count and sample count.
            header = file.read_bytes()[:26]
            field = int.from_bytes(header[18:26], "big")
            if header[:4] != b"fLaC" or field >> 44 != 60000 or (field >> 41) & 7:
                raise ValueError(file.name)
            stop = (field % (2**36)) * S // 60000
            sensor = None
        else:
            continue
        calls = [c for c in group if c.t >= 0 and c.end < stop]
        inputs[view] = (calls, stop, sensor)
        print(
            "view",
            view,
            "end",
            round(stop / S, 3),
            "n",
            len(group),
            "outside",
            len(group) - len(calls),
            "disputed",
            sum(c in bad for c in calls),
        )
    if len(inputs) != 30:
        raise ValueError("Check view selection")
    return series, bad, inputs


def sound(root, view):
    f = checked(root / "S04" / (view + ".flac"))
    buf = subprocess.check_output(
        ["ffmpeg", "-loglevel", "error", "-i", str(f), "-f", "f32le", "-"]
    )
    return np.frombuffer(buf, dtype="<f4")
