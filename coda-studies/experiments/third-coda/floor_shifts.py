"""Conditional displacement of directional fragments. See floor-shifts.md."""

from collections import Counter, defaultdict

import duckdb
import numpy as np
from scipy.sparse.csgraph import connected_components

from floor import ARMS, C8, C20, Catalog, clicks, deployment, metadata, windows

FIELDS = "windows answers immediate fives prior_fives same_count either same_five".split()
RATES = "reply five_fraction prior_fraction change".split()
DRAWS = 999


def one_window(a, b, z, c, immediate):
    if c is None:
        return (1, 0, 0, 0, 0, 0, 0, 0)
    return (
        1,
        1,
        int(immediate),
        int(c.n == 5),
        int(z.n == 5),
        int(z.n == c.n),
        int(c.n in (a.n, b.n)),
        int((z.n == 5) == (c.n == 5)),
    )


def literal(seq, seconds, groups):
    """Direct reference using the unmodified study code."""
    all_rows = np.zeros((3, len(FIELDS)), int)
    apart = np.zeros_like(all_rows)
    idx = {v: i for i, v in enumerate(seq)}
    for arm, a, b, z, c, status in windows(seq, seconds, True, defaultdict(Counter)):
        j = ARMS.index(arm)
        score = one_window(a, b, z, c, c is not None and idx[c] == idx[b] + 1)
        all_rows[j] += score
        if len({groups[idx[v]] for v in (a, b, z)}) == 3:
            apart[j] += score
    return all_rows, apart


class Directional:
    def __init__(self, seq, seconds):
        self.seconds = seconds
        self.seq = seq
        self.t = np.array([v.t for v in seq])
        self.n = np.array([v.n for v in seq])
        self.last = np.array([v.end - v.t for v in seq])
        u = np.array([v.unit for v in seq])
        az = np.array([v.bearing for v in seq])
        dots = u @ u.T
        self.same = dots >= C8
        self.k, self.groups = connected_components(self.same, directed=False)
        self.uncertain = (dots > C20) & ~self.same
        self.apart = (dots <= C20) & (np.abs((az[:, None] - az[None, :] + 180) % 360 - 180) >= 20)

    def prepare(self):
        self.pulses = np.full((len(self.seq), self.n.max()), np.nan)
        self.copy = np.zeros_like(self.apart)
        for i, v in enumerate(self.seq):
            self.pulses[i, : v.n] = v.ts - v.t
        for n in np.unique(self.n):
            ix = np.flatnonzero(self.n == n)
            intervals = np.diff(self.pulses[ix, :n])
            self.copy[np.ix_(ix, ix)] = (
                np.max(abs(intervals[:, None] - intervals[None, :]), axis=2) <= 0.01
            )

    def tally(self, starts):
        """One recording, a row per placement. Anti-copy criteria stay in physical time."""
        tally = np.zeros((len(starts), 3, len(FIELDS)), dtype=np.int64)
        if self.k < 3:
            return tally
        order = np.argsort(starts, axis=1, kind="stable")
        ts = np.take_along_axis(starts, order, axis=1)
        end = ts + self.last[order]
        a, b = order[:, :-1], order[:, 1:]
        gap = np.diff(ts)
        edge = ts[:, 1:] - end[:, :-1]
        cut = np.maximum(end[:, :-1], end[:, 1:]) + 1
        tied = np.zeros_like(starts, dtype=bool)
        tied[:, :-1] = gap == 0
        tied[:, 1:] |= gap == 0
        stagger = (edge >= 0.15) & (edge <= 0.50)
        overlap = (
            (np.minimum(end[:, :-1], end[:, 1:]) - ts[:, 1:] >= 0.10) & (gap > 0) & (gap <= 0.50)
        )
        mask = (
            (stagger | overlap)
            & (ts[:, :-1] >= 30.5)
            & (cut + 14.5 <= self.seconds)
            & self.apart[a, b]
            & ~tied[:, :-1]
            & ~tied[:, 1:]
            & ~((gap <= 2) & self.copy[a, b])
        )
        draw, j = np.where(mask)
        if not len(j):
            return tally
        # The 2-ms mask operates on individual pulses, not fitted starts.
        ia, ib = a[draw, j], b[draw, j]
        ok = np.ones(len(j), bool)
        for start in range(0, len(j), 3000):
            s = slice(start, start + 3000)
            delta = (
                self.pulses[ia[s], :, None]
                - self.pulses[ib[s], None, :]
                - gap[draw[s], j[s], None, None]
            )
            ok[s] = ~(np.abs(delta) <= 0.002).any(axis=(1, 2))
        draw, j = draw[ok], j[ok]
        if not len(j):
            return tally
        ia, ib = a[draw, j], b[draw, j]
        x = order[draw]
        t = ts[draw]
        left = ts[draw, j, None]
        decision = cut[draw, j, None]
        valid = (
            (t < left) & (left - t <= 30) & self.apart[ia[:, None], x] & self.apart[ib[:, None], x]
        )
        prior = len(self.seq) - 1 - np.argmax(valid[:, ::-1], axis=1)
        iz = order[draw, prior]
        busy = ((end[draw] >= left) & (t <= decision) & self.same[iz[:, None], x]).any(axis=1)
        retain = valid.any(axis=1) & ~tied[draw, prior] & ~busy
        draw, j, ia, ib, iz, prior = [r[retain] for r in (draw, j, ia, ib, iz, prior)]
        if not len(j):
            return tally
        # Thin across all arrows before filtering for independent components.
        chosen = []
        current = -1
        stop = -np.inf
        for i in np.lexsort((ts[draw, j], cut[draw, j], draw)):
            if draw[i] != current or ts[draw[i], j[i]] > stop:
                current = draw[i]
                stop = cut[current, j[i]] + 10
                if len({self.groups[v[i]] for v in (ia, ib, iz)}) == 3:
                    chosen.append(i)
        if not chosen:
            return tally
        draw, j, ia, ib, iz, prior = [r[chosen] for r in (draw, j, ia, ib, iz, prior)]
        x = order[draw]
        t = ts[draw]
        decision = cut[draw, j, None]
        eligible = (decision < t) & (t <= decision + 10) & self.same[iz[:, None], x]
        any_answer = eligible.any(axis=1)
        q = eligible.argmax(axis=1)
        iq = order[draw, q]
        until = np.where(any_answer, ts[draw, q], decision[:, 0] + 10)
        disputed = (
            (t > ts[draw, prior, None]) & (t <= until[:, None]) & self.uncertain[iz[:, None], x]
        ).any(axis=1)
        yes = any_answer & ~disputed & ~tied[draw, q] & self.apart[ia, iq] & self.apart[ib, iq]
        five = self.n[iq] == 5
        same = self.n[iz] == self.n[iq]
        either = (self.n[ia] == self.n[iq]) | (self.n[ib] == self.n[iq])
        before = self.n[iz] == 5
        k = np.where(stagger[draw, j], 2, np.where(gap[draw, j] < 0.15, 0, 1))
        assert ARMS == ("near", "offset", "stagger")
        counts = np.column_stack(
            [
                np.ones(len(j), bool),
                yes,
                yes & (q == j + 2),
                yes & five,
                yes & before,
                yes & same,
                yes & either,
                yes & (before == five),
            ]
        )
        np.add.at(tally, (draw, k), counts)
        return tally


def fractions(raw):
    denom = raw[..., 1]
    with np.errstate(divide="ignore", invalid="ignore"):
        reply = denom / raw[..., 0]
        after = raw[..., 3] / denom
        before = raw[..., 4] / denom
        change = (raw[..., 3] - raw[..., 4]) / denom
    return np.stack((reply, after, before, change), axis=-1)


def report(out, kind, arm, name, value, x):
    subset = x[np.isfinite(x)]
    q = np.quantile(subset, [0.025, 0.5, 0.975]) if len(subset) else (None, None, None)
    counts = (
        (
            int((subset <= value).sum()),
            int((subset >= value).sum()),
            int((np.abs(subset) >= abs(value)).sum()),
        )
        if np.isfinite(value)
        else (None,) * 3
    )
    out.put(
        "floor_phase",
        "shift arm measure observed draws low median high le ge absolute_ge",
        kind,
        arm,
        name,
        value if np.isfinite(value) else None,
        len(subset),
        *q,
        *counts,
    )


class Survey:
    def __init__(self):
        self.rng = np.random.default_rng(298626)
        self.n = self.files = self.used = self.runs = 0
        self.primary = np.zeros((3, len(FIELDS)), np.int64)
        self.observed = np.zeros_like(self.primary)
        self.simulated = np.zeros((2, DRAWS, *self.primary.shape), np.int64)
        self.previous = None

    def add(self, key, seq, seconds):
        assert self.previous is None or self.previous < key
        self.previous = key
        self.n += len(seq)
        if len(seq) < 3:
            return
        self.files += 1
        frame = Directional(seq, seconds)
        truth, apart = literal(seq, seconds, frame.groups)
        self.primary += truth
        if frame.k < 3:
            assert not apart.any()
            return
        self.used += 1
        self.runs += len(seq)
        frame.prepare()
        assert np.array_equal(frame.tally(frame.t[None, :])[0], apart), key
        self.observed += apart
        u = self.rng.random((DRAWS, frame.k))
        step = max(1, 120000 // len(seq))
        for lo in range(0, DRAWS, step):
            s = slice(lo, lo + step)
            random = u[s][:, frame.groups]
            for i, shift in enumerate([6 * random - 3, random * seconds]):
                self.simulated[i, s] += frame.tally((frame.t + shift) % seconds)

    def finish(self, out):
        assert self.n == 238672
        assert np.array_equal(
            self.primary[:, :4], [[124, 21, 15, 11], [307, 34, 20, 12], [269, 31, 16, 10]]
        )
        out.put(
            "floor_components",
            "runs files_with_three_runs files_with_three_components runs_in_these",
            self.n,
            self.files,
            self.used,
            self.runs,
        )
        for sample, matrix in [("primary", self.primary), ("apart", self.observed)]:
            for j, arm in enumerate(ARMS):
                out.put("floor_original", "sample arm " + " ".join(FIELDS), sample, arm, *matrix[j])
        for kind, sim in zip(("local", "whole"), self.simulated, strict=True):
            for d, table in enumerate(sim):
                for j, arm in enumerate(ARMS):
                    out.put(
                        "floor_draws",
                        "shift draw arm " + " ".join(FIELDS),
                        kind,
                        d + 1,
                        arm,
                        *table[j],
                    )
            obs = fractions(self.observed)
            null = fractions(sim)
            for j, arm in enumerate(ARMS):
                for k, field in enumerate(FIELDS):
                    report(out, kind, arm, field, self.observed[j, k], sim[:, j, k])
                for k, field in enumerate(RATES):
                    report(out, kind, arm, field, obs[j, k], null[:, j, k])
                    if j:
                        report(
                            out,
                            kind,
                            "near-" + arm,
                            field,
                            obs[0, k] - obs[j, k],
                            null[:, 0, k] - null[:, j, k],
                        )


def analyze(out, paths, s19a):
    catalog = Catalog(s19a)
    files = metadata(paths)
    survey = Survey()
    with duckdb.connect(
        config={
            "threads": 1,
            "autoload_known_extensions": False,
            "autoinstall_known_extensions": False,
        }
    ) as connection:
        for path in sorted(p for p in paths if p.suffix == ".parquet"):
            for key, raw in deployment(connection, path, files):
                seconds, _, _, ok = files[key]
                if ok:
                    seq = catalog.classify(clicks(raw), seconds)["template"]
                    if seq:
                        survey.add(key, seq, seconds)
    survey.finish(out)
