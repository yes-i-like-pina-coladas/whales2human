"""Sensitivity to unmarked clicks, proposing times without seeing the other train."""

from pathlib import Path
import sys
import numpy as np
from edits import trial, change
from geometry import assemble, TOL
from records import PRIMARY, calls, Stages, check, screened


class Library:
    def __init__(self, st, bank, same):
        self.st = st
        self.bank = sorted(bank, key=lambda c: c.line)
        self.same = same
        self.cache = {}

    def train(self, c):
        group = self.st.group[c.tag]
        role = c.wearer if self.same else None
        key = group, role, c.n
        if key not in self.cache:
            donors = [
                d
                for d in self.bank
                if self.st.group[d.tag] != group
                and d.n == c.n + 1
                and (role is None or d.wearer == role)
            ]
            if donors:
                pos = np.array([d.rel for d in donors])
                # One vector of collapsed gaps per possible deletion in each donor.
                x = np.stack(
                    [np.diff(np.delete(pos, i, axis=1), axis=1) for i in range(1, c.n)],
                    axis=1,
                )
                f = np.diff(pos, axis=1)[:, :-1] / (pos[:, 2:] - pos[:, :-2])
                self.cache[key] = np.log(x), f, np.array([d.line for d in donors])
            else:
                self.cache[key] = None
        return self.cache[key]

    def offer(self, c):
        info = self.train(c)
        gaps = np.diff(c.t)
        allowed = gaps >= 0.04 - TOL
        if info is None or not np.any(allowed):
            return []
        x, f, lines = info
        dist = np.mean((x - np.log(gaps)) ** 2, axis=-1)
        dist[:, ~allowed] = np.inf
        gap = dist.argmin(axis=1)
        v = np.arange(len(x))
        selection = np.argsort(dist[v, gap], kind="stable")[:25]
        result = []
        for i in selection:
            j = gap[i]
            last = int(np.floor(1000 * gaps[j] + 1e-6)) - 20
            offset = min(last, max(20, round(f[i, j] * gaps[j] * 1000)))
            result.append((c.t[j] + 0.001 * offset, int(lines[i])))
        return result


def validate(lib, excluded):
    records = []
    for c in lib.bank:
        if not (4 <= c.n <= 8) or c.line in excluded:
            continue
        for i in range(1, c.n - 1):
            t = c.t[i]
            reduced = change(c, c.t[:i] + c.t[i + 1 :])
            j = int(np.argmax(reduced.gaps))
            naive = abs(t - (reduced.t[j] + reduced.t[j + 1]) / 2)
            loc = [abs(x - t) for x, _ in lib.offer(reduced)] or [np.inf]
            records.append(
                (
                    c.line,
                    lib.st.stage(c.tag, c.start) == "descent",
                    naive,
                    loc[0],
                    min(loc[:5]),
                    min(loc),
                )
            )
    z = np.array(records)
    for name, q in [("all", z), ("down", z[z[:, 1] == 1])]:
        print(
            name,
            "distinct calls, omitted marks, coverage",
            len(set(q[:, 0])),
            len(q),
            np.isfinite(q[:, 3]).sum(),
        )
        for col, method in enumerate(["longest", "nearest"], 2):
            print(
                " ",
                method,
                "within 2/10/20 ms",
                (q[:, col, None] <= np.array([0.002, 0.01, 0.02]) + TOL).sum(axis=0),
            )
        print("  one of 5 or 25 within 10ms", (q[:, 4:] <= 0.01 + TOL).sum(axis=0))


def score(lib, ps, by):
    hits = []
    totals = []
    choices = []
    scored = []
    base = np.array([p.best for p in ps])
    for p in ps:
        peers = [
            c
            for c in by[p.tag]
            if c.wearer
            and c.line != p.w.line
            and c.end >= p.o.start - 3
            and c.start <= p.o.end + 3
        ]
        answers = []
        for side, c in enumerate([p.w, p.o]):
            donors = lib.offer(c)
            result = {}
            for t, _ in donors:
                if t not in result:
                    new = change(c, (*c.t, t))
                    assert min(t - x if x < t else x - t for x in c.t) >= 0.020 - TOL
                    w, o = (p.w, new) if side else (new, p.o)
                    q = trial(p, w, o, peers)
                    result[t] = q is not None and q.best
            answers.append([result[t] for t, _ in donors])
        counts = np.array([[sum(row[:k]) for row in answers] for k in [1, 5, 25]])
        hits.append(counts.sum(axis=1))
        totals.append([sum(len(row[:k]) for row in answers) for k in [1, 5, 25]])
        choices.append([len(row) for row in answers])
        scored.append(np.mean([np.mean(row) if row else 0 for row in answers]))
    h, t, m, r = map(np.asarray, (hits, totals, choices, scored))
    print("available proposals per role min max", m.min(axis=0), m.max(axis=0))
    print(
        "optimistic top 1 5 25 including original",
        (base[:, None] | (h > 0)).sum(axis=0),
    )
    print(
        "among original failures successful / all choices",
        h[~base].sum(axis=0),
        t[~base].sum(axis=0),
    )
    print(
        "uniform conditional expected hits, or retain original wins",
        round(r.sum(), 6),
        round(r[~base].sum() + sum(base), 6),
    )
    assert np.count_nonzero(base | (h[:, -1] > 0)) <= 34


def main(root):
    check(root)
    st = Stages()
    by = calls(root)
    ps = [p for p in assemble(by, st) if p.down]
    ids = {c.line for p in ps for c in (p.w, p.o)}
    assert len(ps) == 42 and len(ids) == 84
    bank = [
        c
        for tag in PRIMARY
        for c in screened(by[tag])[0]
        if c.n >= 4 and c.complete and min(c.gaps) >= 0.020 - TOL
    ]
    for same in (False, True):
        lib = Library(st, bank, same)
        print("same role only", same, "screened library", len(bank))
        validate(lib, ids)
        score(lib, ps, by)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
