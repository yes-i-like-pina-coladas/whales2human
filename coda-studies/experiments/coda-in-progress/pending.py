"""Same-elapsed comparisons. Selection uses starts and marked prefixes only."""

import csv
import hashlib
from bisect import bisect_right
from collections import defaultdict
from decimal import Decimal
from fractions import Fraction
from functools import lru_cache
from math import lcm, sqrt
from pathlib import Path
from statistics import stdev
from typing import NamedTuple

ROOT = Path(__file__).resolve().parent
MASK = ROOT.parent / "behaviour-labels/deployments.csv"
MASK_SHA = "a0b497060102af95b64392ffe0b38e2e4267d6804df58b6800853fcb45f6a4ee"
MAIN = "S19A/dswp-2014-2016-retagged-maor-2025.csv"
MAIN_SHA = "17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856"
TAGS = "106a 114b 119a 061b 078a 085a 090a 091a 097a 100b 103a 115b 133a 134a".split()
DAYS = "2014-04-16 2014-04-24 2014-04-29 2015-03-02 2015-03-19 2015-03-26 2015-03-31 2015-04-01 2015-04-07 2015-04-10 2016-04-12 2016-04-24 2016-05-12 2016-05-13".split()
DATES = dict(zip(TAGS, DAYS, strict=True))
GROUP = {t: {"091": "090", "100": "097", "134": "133"}.get(t[:3], t[:3]) for t in TAGS}
S = 10**16
MS = S // 1000


class Call(NamedTuple):
    line: int
    scene: tuple
    role: int
    focal: bool | None
    marks: tuple

    @property
    def tag(self):
        return self.scene[0]

    @property
    def start(self):
        return self.marks[0]


class Pair(NamedTuple):
    c: Call
    b: Call
    k: int
    u: int
    controls: tuple


def records(path, sha):
    with open(path, "rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != sha:
            raise ValueError(f"{path.name} checksum failed")
    with open(path, newline="", encoding="utf-8-sig") as f:
        yield from csv.DictReader(f)


def ticks(s):
    v = Decimal(s or "0") * S
    if not v.is_finite() or v != int(v):
        raise ValueError(s)
    return int(v)


def wear(path=MASK):
    return {
        r["tag"][-4:]: (ticks(r["on_whale_s"]), ticks(r["off_whale_s"]))
        for r in records(path, MASK_SHA)
    }


def read(root):
    calls, broken = [], set()
    for line, r in enumerate(records(root / MAIN, MAIN_SHA), 2):
        role = int(r["Whale"])
        f = bool(int(float(r["Focal"]))) if r["Focal"] else None
        if f is not None and f != (role == 1):
            raise ValueError(f"status mismatch {line}")
        scene = r["Tag"][-4:], r["REC"], r["Bout"]
        count = int(float(r["nClicks"]))
        t = [ticks(r["TsTo"])]
        for i in range(1, min(count, 41)):
            gap = ticks(r[f"ICI{i}"])
            if gap <= 0:
                break
            t.append(t[-1] + gap)
        if count != len(t):
            broken.add(line)
        calls.append(Call(line, scene, role, f, tuple(t)))
    return calls, broken


def scenes(calls, tags=TAGS):
    out = defaultdict(list)
    for c in calls:
        if tags is None or c.tag in tags:
            out[c.scene].append(c)
    return out


def role_ok(c, anonymous):
    return c.focal is not None if anonymous else c.focal is True


def find_entry(rows, i, bounds, ks, anonymous, unassigned=False):
    """Stop at the very first other onset. An earlier row may still be active."""
    c = rows[i]
    if not role_ok(c, anonymous):
        return "C status"
    if (i and rows[i - 1].start == c.start) or (i + 1 < len(rows) and rows[i + 1].start == c.start):
        return "C tie"
    if i + 1 == len(rows) or rows[i + 1].start - c.start > 2 * S:
        return "no start through 2s"
    b = rows[i + 1]
    if i + 2 < len(rows) and rows[i + 2].start == b.start:
        return "entry tie"
    if not unassigned and (b.role == c.role or b.focal is None or (not anonymous and b.focal)):
        return "B status or same role"
    k = bisect_right(c.marks, b.start)
    if k not in ks:
        return "click number"
    u = b.start - c.marks[k - 1]
    if not 35 * MS <= u <= 350 * MS:
        return "elapsed"
    if not bounds[0] <= c.start <= b.start <= bounds[1] - 400 * MS:
        return "outside mask"
    return Pair(c, b, k, u, ())


def match_key(c, x, k):
    # Track the largest gap ratio by integer comparisons.
    a = b = 1
    for j in range(1, k):
        p = x.marks[j] - x.marks[j - 1]
        q = c.marks[j] - c.marks[j - 1]
        if q > p:
            p, q = q, p
        if 5 * p > 6 * q:
            return None
        if p * b > a * q:
            a, b = p, q
    return Fraction(a, b), abs(c.start - x.start), x.line


def controls(pair, rows, bounds, at_risk=True):
    """Compare X at x_k + u. No knowledge of that row's future required."""
    c, _, k, u, _ = pair
    eligible = []
    for j, x in enumerate(rows):
        if x.role != c.role or x.focal != c.focal or c.line == x.line or len(x.marks) < k:
            continue
        d = x.marks[k - 1] + u
        if d - x.start > 2 * S or x.start < bounds[0] or d + 400 * MS > bounds[1]:
            continue
        if (j and rows[j - 1].start == x.start) or (j + 1 < len(rows) and rows[j + 1].start <= d):
            continue
        if at_risk and k < len(x.marks) and x.marks[k] <= d:
            continue
        rank = match_key(c, x, k)
        if rank is not None:
            eligible.append((rank, x))
    return tuple(x for _, x in sorted(eligible))


def panel(by_scene, masks, ks=(2, 3, 4), anonymous=False, at_risk=True, log=None, unassigned=False):
    """Include unmatched exposures. The outcome function is separate."""
    for scene, calls in by_scene.items():
        rows = sorted(calls, key=lambda x: (x.start, x.line))
        bounds = masks[scene[0]]
        for i, c in enumerate(rows):
            p = find_entry(rows, i, bounds, ks, anonymous, unassigned)
            if isinstance(p, str):
                if log is not None:
                    log[c.line] = p
                continue
            eligible = controls(p, rows, bounds, at_risk)
            if log is not None:
                log[c.line] = "matched" if eligible else "no controls"
            yield p._replace(controls=eligible[:5])


def wait(x, k, u, which=1):
    """Residual to the indicated successor, None for no annotation."""
    j = k - 1 + which
    return None if len(x.marks) <= j else max(0, x.marks[j] - x.marks[k - 1] - u)


def area(r, start=100, end=400):
    return (end - start) * MS if r is None else min(end * MS, max(start * MS, r)) - start * MS


def difference(p, measure=area):
    """Exact contrasts scaled by 60 for up to five controls."""
    if not p.controls or len(p.controls) > 5:
        raise ValueError("use one to five controls")
    v = measure(wait(p.c, p.k, p.u))
    others = sum(measure(wait(x, p.k, p.u)) for x in p.controls)
    return v * 60 - others * (60 // len(p.controls))


def collect(pairs, groups=GROUP, measure=area):
    out = defaultdict(list)
    for p in pairs:
        if p.controls:
            out[groups[p.c.tag]].append(difference(p, measure))
    return out


def signed(v):
    a = [0]
    for x in v:
        a = [n - x for n in a] + [n + x for n in a]
    return a


def flip_tail(v):
    """Integer meet-in-the-middle, including exact ties and zeroes."""
    z = abs(sum(v))
    if z == 0:
        return 1.0
    m = len(v) // 2
    b = sorted(signed(v[m:]))
    return 2 * sum(bisect_right(b, -x - z) for x in signed(v[:m])) / (1 << len(v))


@lru_cache(maxsize=None)
def critical(n):
    from scipy.stats import t

    return float(t.ppf(0.975, n - 1))


def summary(by, unit=MS, threshold=20):
    n = len(by)
    total = sum(map(len, by.values()))
    out = dict(
        cases=total,
        groups=n,
        mean=None,
        pooled=None,
        lower=None,
        upper=None,
        omit_min=None,
        omit_max=None,
        tail=None,
        verdict="unsupported",
    )
    if n == 0:
        return out
    scale = lcm(*map(len, by.values()))
    sums = [sum(v) * (scale // len(v)) for v in by.values()]
    div = scale * unit * 60
    m = sum(sums) / (n * div)
    out.update(
        mean=m, pooled=sum(map(sum, by.values())) / (total * 60 * unit), tail=flip_tail(sums)
    )
    if n == 1:
        return out
    half = critical(n) * stdev(sums) / div / sqrt(n)
    out.update(
        lower=m - half,
        upper=m + half,
        omit_min=(sum(sums) - max(sums)) / ((n - 1) * div),
        omit_max=(sum(sums) - min(sums)) / ((n - 1) * div),
    )
    if n >= 6 and total >= 30:
        out["verdict"] = "inconclusive"
        if m >= threshold and out["tail"] <= 0.05 and out["lower"] > 0 and out["omit_min"] > 0:
            out["verdict"] = "lead"
        elif out["upper"] < threshold and out["omit_max"] < threshold:
            out["verdict"] = "fails"
    return out


class _ExplicitLastField:
    """Keep empty final cells explicit even in editors that strip trailing tabs."""

    def __init__(self, stream):
        self.stream = stream

    def write(self, row):
        if row.endswith("\t\n"):
            row = row[:-1] + '""\n'
        return self.stream.write(row)


def write(folder, name, rows):
    folder.mkdir(exist_ok=True, parents=True)
    records = list(rows)
    with (folder / (name + ".tsv")).open("w", newline="", encoding="utf-8") as f:
        if not records:
            return
        w = csv.DictWriter(
            _ExplicitLastField(f), fieldnames=records[0], delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        for row in records:
            w.writerow({k: (f"{x:.8f}" if isinstance(x, float) else x) for k, x in row.items()})
