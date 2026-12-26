"""Verified local inputs, decimal click trains and one clock per recorder."""

import csv
import hashlib
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from dataclasses import dataclass
from decimal import Decimal
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
DEPLOY = HERE.parent / "behaviour-labels/deployments.csv"
DEPLOY_HASH = "a0b497060102af95b64392ffe0b38e2e4267d6804df58b6800853fcb45f6a4ee"
PRIMARY = "106a 114b 119a 061b 078a 085a 090a 091a 097a 100b 103a 115b 133a 134a".split()
GROUP = {t: {"091": "090", "100": "097", "134": "133"}.get(t[:3], t[:3]) for t in PRIMARY}
GROUPS = list(dict.fromkeys(GROUP.values()))
DAYINDEX = {t[:3]: i for i, t in enumerate(PRIMARY)}
S = 10**16
MS = S // 1000


def rows(path, delimiter=","):
    with open(path, newline="", encoding="utf-8-sig") as f:
        yield from csv.DictReader(f, delimiter=delimiter)


def verify(path, code, size=None):
    if size is not None and path.stat().st_size != int(size):
        raise ValueError(f"{path}: wrong byte count")
    with path.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != code:
            raise ValueError(f"{path}: wrong SHA256")
    return path


def input_rows(keys):
    """Select whole source folders or individual files once in manifest order."""
    missing = set(keys)
    for r in rows(HERE / "inputs.tsv", "\t"):
        group = r["path"].split("/")[0]
        if group in keys or r["path"] in keys:
            missing.discard(group)
            missing.discard(r["path"])
            yield r
    if missing:
        raise ValueError(f"Missing manifest entries {sorted(missing)}")


def inputs(root, keys):
    out = defaultdict(list)
    for r in input_rows(keys):
        key = r["path"].split("/")[0]
        out[key].append(verify(Path(root) / r["path"], r["sha256"], r["bytes"]))
    return out


def ticks(x):
    v = Decimal(x or "0") * S
    if not v.is_finite() or v != int(v):
        raise ValueError("Cannot represent time exactly")
    return int(v)


def wear_times():
    return {
        r["tag"][-4:]: (ticks(r["on_whale_s"]), ticks(r["off_whale_s"]))
        for r in rows(verify(DEPLOY, DEPLOY_HASH))
    }


@dataclass(frozen=True)
class Train:
    tag: str
    line: int
    scene: tuple
    who: int
    focal: bool | None
    n: int
    clicks: tuple
    gaps: tuple
    ipi: float | None = None

    @property
    def t(self):
        return self.clicks[0]

    @property
    def end(self):
        return self.clicks[-1]

    @property
    def duration(self):
        return self.end - self.t

    @property
    def full(self):
        return self.n == len(self.clicks) and self.n >= 3

    @property
    def rhythm(self):
        return tuple(v / self.duration for v in self.gaps)


def trains(path, original=False):
    for line, r in enumerate(rows(path), 2):
        who = int(r["Whale"])
        tag = r["REC"][2:6] if original else r["Tag"][-4:]
        status = (who == 1) if original else (bool(int(float(r["Focal"]))) if r["Focal"] else None)
        if status is not None and status != (who == 1):
            raise ValueError(f"inconsistent role, line {line}")
        n = int(float(r["nClicks"]))
        t = [ticks(r["TsTo"])]
        gaps = []
        for j in range(1, min(n, 41)):
            gap = ticks(r.get(f"ICI{j}"))
            if gap <= 0:
                break
            gaps.append(gap)
            t.append(t[-1] + gap)
        pulses = [float(r.get(f"IPI{j}") or 0) for j in range(1, min(n + 1, 41))]
        pulses = [x for x in pulses if 1 <= x <= 10]
        scene = (tag, r["REC"], r.get("Bout"))
        yield Train(
            tag,
            line,
            scene,
            who,
            status,
            n,
            tuple(t),
            tuple(gaps),
            median(pulses) if len(pulses) >= 3 else None,
        )


class Timeline:
    def __init__(self, seq):
        self.calls = sorted(seq, key=lambda v: (v.t, v.line))
        self.ts = [x.t for x in self.calls]
        self.count = Counter(self.ts)
        self.longest = max(x.duration for x in self.calls)
        self.pos = {x.line: i for i, x in enumerate(self.calls)}

    def segment(self, lo, hi):
        """Both endpoints included, all scenes."""
        return self.calls[bisect_left(self.ts, lo) : bisect_right(self.ts, hi)]

    def tied(self, x):
        return self.count[x.t] > 1

    def before(self, a, seconds=30):
        return [x for x in self.segment(a.t - seconds * S, a.t - 1) if x.scene == a.scene]


def timelines(path, original=False):
    by = defaultdict(list)
    for x in trains(path, original):
        by[x.tag].append(x)
    return {k: Timeline(v) for k, v in by.items()}


def same_shape(x, y, tol=0.06):
    return (
        x.full
        and y.full
        and x.n == y.n
        and all(
            abs(dx * y.duration - dy * x.duration) * 100
            <= round(tol * 100) * x.duration * y.duration
            for dx, dy in zip(x.gaps, y.gaps)
        )
    )


def pressure(paths):
    """Past-facing depth at each start, indexed on the raw tag sample clock."""
    import numpy as np
    from scipy.io import loadmat

    by = {}
    for path in paths:
        raw = loadmat(path, variable_names=["p", "fs"])
        by[path.name[5:9]] = (raw["p"].astype(float).ravel(), ticks(str(raw["fs"].item())))

    def history(a):
        if a.tag not in by:
            return None
        p, fs = by[a.tag]
        result = []
        for t in (a.t, a.t - 10 * S):
            i = max(0, (t - S) * fs // (S * S) + 1)
            j = min(len(p), t * fs // (S * S) + 1)
            sample = p[i:j]
            ok = np.isfinite(sample) & (sample >= -5) & (sample <= 1300)
            if a.tag == "091a":
                index = np.arange(i, j)
                ok &= (index < (6432 * fs + S - 1) // S) | (index > 6444 * fs // S)
            if not np.any(ok):
                return None
            result.append(float(np.median(sample[ok])))
        return (result[0], result[0] - result[1])

    return history


def blocks(path, field=None):
    """Union whole calendar groups before inspecting losses or responses."""
    links = {t[:3]: GROUP[t] for t in PRIMARY}
    if field:
        seen = {}
        for r in rows(path):
            tag = r["Tag"][-4:]
            if tag not in PRIMARY or r[field] in {"UNID", "ZZZ", ""}:
                continue
            day = tag[:3]
            other = seen.setdefault(r[field], day)
            if links[day] != links[other]:
                pair = {links[day], links[other]}
                first = min(pair, key=DAYINDEX.get)
                links = {d: (first if group in pair else group) for d, group in links.items()}
    return links


def reference(name):
    for item in rows(HERE / "references.tsv", "\t"):
        if item["path"] == name:
            return verify(HERE.parent / name, item["sha256"], item["bytes"])
    raise KeyError(name)


def instrument(name):
    import importlib.util

    path = reference(name + ".py")
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module
