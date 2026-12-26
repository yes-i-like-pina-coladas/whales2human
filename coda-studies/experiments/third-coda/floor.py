"""Static array feasibility. No whale identities inferred. See floor-plan.md."""

import csv
import gzip
from collections import Counter
from dataclasses import dataclass
from datetime import datetime
from math import atan2, cos, degrees, radians

import numpy as np

from records import S, rows, trains

C8 = cos(radians(8))
C20 = cos(radians(20))
METHODS = ("broad", "template", "slow")
ARMS = ("near", "offset", "stagger")


@dataclass(frozen=True)
class Points:
    t: np.ndarray
    u: np.ndarray
    level: np.ndarray
    track: np.ndarray
    ids: np.ndarray

    def turn(self, length):
        order = np.argsort(-self.t, kind="stable")
        return Points(
            length - self.t[order],
            self.u[order],
            self.level[order],
            self.track[order],
            self.ids[order],
        )

    def take(self, mask):
        return Points(
            self.t[mask], self.u[mask], self.level[mask], self.track[mask], self.ids[mask]
        )


@dataclass(eq=False)
class Call:
    ts: np.ndarray
    unit: np.ndarray
    track: int
    ids: tuple

    @property
    def t(self):
        return self.ts[0]

    @property
    def end(self):
        return self.ts[-1]

    @property
    def n(self):
        return len(self.ts)

    @property
    def bearing(self):
        return degrees(atan2(self.unit[1], self.unit[0]))


def vectors(bearing, height):
    b = np.radians(bearing)
    h = np.radians(height)
    return np.column_stack((np.cos(b) * np.cos(h), np.sin(b) * np.cos(h), np.sin(h)))


def previous_days(files):
    dates = sorted({key[1][:8] for key in files})
    mapping = {}
    last = None
    for date in dates:
        day = datetime.strptime(date, "%Y%m%d").date()
        if last is None or (day - last).days > 3:
            label = date
        mapping[date] = label
        last = day
    return mapping


def metadata(paths):
    by_day = {(r["recorder"], r["day"]): r["kind"] for r in rows(paths[0])}
    files = {}
    for path in paths[1:]:
        if not path.name.endswith(".csv.gz"):
            continue
        recorder = path.name[:-7]
        with gzip.open(path, "rt", newline="") as f:
            for r in csv.DictReader(f):
                key = recorder, r["recording"]
                assert key not in files
                kind = by_day.get((recorder, r["recording"][:8]), "")
                n = int(r["clicks"])
                fit = float(r["fit"] or "nan")
                files[key] = (
                    int(r["seconds"]),
                    n,
                    kind,
                    bool(60 <= n <= 40000 and fit >= 70 and kind != "other"),
                )
    assert len(files) == 58609 and sum(x[1] for x in files.values()) == 49571724
    return files


def deployment(conn, path, files):
    """Read only the columns required for the planned checks. One deployment at a time."""
    raw = conn.execute(
        """
    SELECT recording, second, bearing, height, loud, alike, x, y, up, whale, echo
    FROM read_parquet(?, file_row_number=true)
    ORDER BY recording, second, file_row_number
    """,
        [str(path)],
    ).fetchnumpy()
    rec = raw.pop("recording")
    boundaries = np.r_[0, np.flatnonzero(rec[1:] != rec[:-1]) + 1, len(rec)]
    seen = set()
    for lo, hi in zip(boundaries, boundaries[1:]):
        key = path.stem, rec[lo]
        assert hi - lo == files[key][1] and key not in seen
        seen.add(key)
        yield key, {k: v[lo:hi] for k, v in raw.items()}
    for key, info in files.items():
        if key[0] == path.stem and key not in seen:
            assert info[1] == 0


def clicks(v):
    def val(name):
        return v[name].astype(float)

    t = val("second")
    assert np.isfinite(t).all() and (np.diff(t) >= 0).all()
    norm = np.sqrt(val("x") ** 2 + val("y") ** 2 + val("up") ** 2)
    loud = np.round(val("loud"), 1)
    ok = (loud > 11.8) & (np.round(val("alike"), 2) > 0.4) & (np.abs(norm - 1) < 0.12) & ~v["echo"]
    u = vectors(val("bearing")[ok], val("height")[ok])
    assert np.all(np.isfinite(u))
    return Points(t[ok], u, loud[ok], v["whale"][ok], np.flatnonzero(ok))


def seeds(p, before=0.30):
    """Sparse directional neighbors. A seed needs a pre-run gap and at least one nearby neighbor."""
    t = p.t
    if len(t) < 3:
        return []
    i = np.arange(len(t))
    lengths = np.searchsorted(t, t + 0.550000001, side="right") - i - 1
    a = np.repeat(i, lengths)
    b = a + 1 + np.arange(len(a)) - np.repeat(np.cumsum(lengths) - lengths, lengths)
    same = np.einsum("ij,ij->i", p.u[a], p.u[b]) >= C8
    a, b = a[same], b[same]
    ok = np.ones(len(t), bool)
    ok[b[t[b] - t[a] <= before]] = False
    same_time = np.flatnonzero(np.diff(t) == 0)
    ok[same_time] = ok[same_time + 1] = False
    # In time order, discard the seed if its nearest neighbor is too close.
    ok[a[t[b] - t[a] < 0.025]] = False
    ok &= (t >= 0.50 + before) & (np.bincount(a[t[b] - t[a] <= 0.55], minlength=len(t)) > 0)
    return np.flatnonzero(ok)


def copied(t, idx):
    first, last = t[idx[0]], t[idx[-1]]
    i, j = np.searchsorted(t, [first - 2.500001, last])
    mask = np.ones(j - i, bool)
    mask[idx[:-1] - i] = False
    gaps = (t[idx, None] - t[i:j][mask]).ravel()
    lag = np.sort(gaps[(gaps >= 0.012) & (gaps <= 2.5)])
    if len(lag) < max(3, len(idx) * 0.75):
        return False
    return np.max(np.searchsorted(lag, lag + 0.007, "right") - np.arange(len(lag))) >= max(
        3, len(idx) * 0.75
    )


def detect(p, seconds, before=0.30):
    t, u = p.t, p.u
    candidates = []
    for i in seeds(p, before):
        j = t.searchsorted(t[i] + 4.050001, "right")
        idx = i + np.flatnonzero(u[i:j] @ u[i] >= C8)
        gaps = np.diff(t[idx])
        split = np.flatnonzero(gaps > 0.55)
        if split.size:
            idx = idx[: split[0] + 1]
        if not 3 <= len(idx) <= 12 or t[idx[-1]] - t[i] > 3.5 or t[idx[-1]] + 0.55 > seconds - 0.5:
            continue
        if np.min(gaps[: len(idx) - 1]) < 0.025:
            continue
        db = p.level[idx]
        if np.std(db) >= 3 or np.max(np.abs(np.diff(db))) > 8:
            continue
        m = u[idx].mean(axis=0)
        m /= np.linalg.norm(m)
        left = t.searchsorted(t[i] - before - 0.000001)
        right = t.searchsorted(t[idx[-1]] + 0.550001, side="right")
        mask = (
            (u[left:right] @ m >= C8)
            & (t[i] - t[left:right] <= before)
            & (t[left:right] - t[idx[-1]] <= 0.55)
        )
        mask[idx - left] = False
        if np.any(mask):
            continue
        candidates.append((idx, m))
    taken = set()
    calls = []
    for idx, unit in sorted(candidates, key=lambda x: -len(x[0])):
        if not taken.isdisjoint(idx):
            continue
        taken.update(idx)
        if copied(t, idx):
            continue
        tr = Counter(p.track[idx])
        track = next((int(x) for x, v in tr.items() if x >= 0 and 2 * v > len(idx)), -1)
        calls.append(Call(t[idx], unit, track, tuple(p.ids[idx])))
    return sorted(calls, key=lambda x: x.t)


class Catalog:
    def __init__(self, path):
        train = [
            np.array(x.gaps, dtype=float) / S for x in trains(path) if x.full and 4 <= x.n <= 12
        ]
        self.plants = [
            v for v in train if v.min() >= 0.025 and v.max() <= 0.55 and 0.50 <= v.sum() <= 2.5
        ]
        self.ref = {}
        for n in range(4, 13):
            v = np.stack([g for g in train if len(g) == n - 1])
            durations = v.sum(axis=1)
            self.ref[n] = durations, v / durations[:, None]

    def match(self, call):
        if call.n < 4:
            return False
        d, g = self.ref[call.n]
        value = call.end - call.t
        good = np.abs(value - d) <= 0.20 * d
        return np.any((np.abs(g[good] - np.diff(call.ts) / value) <= 0.06).all(axis=1))

    def classify(self, p, seconds, before=0.30):
        broad = detect(p, seconds, before)
        return dict(
            broad=broad,
            template=[c for c in broad if self.match(c)],
            slow=[c for c in broad if slow(c)],
        )


def slow(c):
    if not 6 <= c.n <= 12:
        return False
    g = np.diff(c.ts)
    avg = g[:3].mean()
    return (
        0.08 <= g[0] <= 0.2
        and abs(g[1] - g[0]) <= 0.08 * g[0]
        and abs(g[2] - g[:2].mean()) <= 0.08 * g[:2].mean()
        and 0.08 <= avg <= 0.20
        and (g[3:] >= 0.93 * g[2:-1]).all()
        and (g[3:] <= 1.9 * g[2:-1]).all()
        and (g[3:] <= 0.45).all()
        and g[-1] >= 1.2 * avg
    )


def separate(x, y, az=True):
    return x.unit @ y.unit <= C20 and (
        not az or abs((x.bearing - y.bearing + 180) % 360 - 180) >= 20
    )


def arm(a, b):
    if 0.15 <= b.t - a.end <= 0.5:
        return "stagger"
    if min(a.end, b.end) - b.t >= 0.10:
        if 0 < b.t - a.t < 0.15:
            return "near"
        if 0.15 <= b.t - a.t <= 0.50:
            return "offset"


def mimic(a, b):
    if a.n == b.n and abs(b.t - a.t) <= 2 and np.max(np.abs(np.diff(b.ts) - np.diff(a.ts))) <= 0.01:
        return True
    return np.any(np.abs(a.ts[:, None] - b.ts) <= 0.002)


def windows(seq, seconds, az, tally):
    stamps = Counter(x.t for x in seq)
    pool = []
    for j in range(len(seq) - 1):
        a, b = seq[j : j + 2]
        kind = arm(a, b)
        if not kind or stamps[a.t] != 1 or stamps[b.t] != 1:
            continue
        counts = tally[kind]
        counts["pair"] += 1
        decision = max(a.end, b.end) + 1
        if a.t < 30.5 or decision + 14.5 > seconds:
            continue
        counts["clock"] += 1
        if mimic(a, b):
            continue
        counts["clean"] += 1
        if not separate(a, b, az):
            continue
        counts["apart"] += 1
        z = next(
            (
                c
                for c in reversed(seq[:j])
                if a.t - c.t <= 30 and separate(a, c, az) and separate(b, c, az)
            ),
            None,
        )
        if z is None or stamps[z.t] > 1:
            continue
        counts["prior"] += 1
        if any(c.end >= a.t and c.t <= decision and c.unit @ z.unit >= C8 for c in seq):
            continue
        counts["eligible"] += 1
        pool.append((decision, a, b, z, kind, j))
    stop = -np.inf
    for cut, a, b, z, kind, j in sorted(pool, key=lambda x: (x[0], x[1].t)):
        if a.t <= stop:
            continue
        stop = cut + 10
        counts = tally[kind]
        counts["kept"] += 1
        q = next((c for c in seq if cut < c.t <= stop and c.unit @ z.unit >= C8), None)
        through = q.t if q is not None else stop
        if any(z.t < c.t <= through and C20 < c.unit @ z.unit < C8 for c in seq) or (
            q is not None and (stamps[q.t] > 1 or not separate(q, a, az) or not separate(q, b, az))
        ):
            status = "uncertain"
            q = None
        elif q is None:
            status = "unlisted"
        else:
            status = "answer"
        counts[status] += 1
        if q is not None:
            counts["first"] += seq[j + 2] is q
            counts["same"] += q.n == z.n
            counts["five"] += q.n == 5
            counts["either"] += q.n in (a.n, b.n)
            counts["previous"] += seq[seq.index(q) - 1].n == q.n
            counts["tracks"] += (
                min(a.track, b.track, z.track) >= 0
                and z.track == q.track
                and len({a.track, b.track, z.track}) == 3
            )
        yield kind, a, b, z, q, status
