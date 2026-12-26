"""Fine placement given both trains, both rhythms and a coarse onset delay."""

from dataclasses import dataclass
from collections import Counter
import itertools
from pathlib import Path
import sys
import numpy as np
from records import Stages, pairs, calls, check, roster, SEVEN

STEP = 0.00025
TOL = 1e-10
CASES = (137, 143)


@dataclass
class Placement:
    tag: str
    group: str
    stretch: int
    line: int
    phase: str
    w: object
    o: object
    offsets: np.ndarray
    scores: np.ndarray
    actual: int

    @property
    def down(self):
        return self.phase == "descent"

    @property
    def gain(self):
        return self.scores[self.actual] - self.scores.mean()

    @property
    def chance(self):
        return (self.scores >= self.scores[self.actual] - TOL).mean()

    @property
    def cutoff(self):
        # strictly fewer than 1 in 10 better, ties favorable
        return np.sort(self.scores)[::-1][(len(self.scores) - 1) // 10] - TOL

    @property
    def best(self):
        return bool(self.scores[self.actual] >= self.cutoff)

    @property
    def generous(self):
        within = abs(self.offsets - self.offsets[self.actual]) <= 0.002 + TOL
        return bool(max(self.scores[within]) >= self.cutoff)

    def merged(self):
        joint = np.column_stack(
            (
                np.broadcast_to(self.w.rel, (len(self.offsets), self.w.n)),
                self.offsets[:, None] + self.o.rel,
            )
        )
        z = np.sort(joint, axis=1)
        return ((z - z[:, :1]) / (z[:, -1:] - z[:, :1]))[:, 1:-1]


def direction(a, b):
    """Fixed train a. Score b's marks that lie inside an a gap."""
    idx = np.searchsorted(a, b)
    ok = (idx > 0) & (idx < len(a))
    j = idx.clip(1, len(a) - 1)
    midpoint = 1 - abs(2 * (b - a[j - 1]) / (a[j] - a[j - 1]) - 1)
    n = ok.sum(axis=1)
    return (midpoint * ok).sum(axis=1) / np.maximum(1, n), (n > 0).astype(float)


def score(a, b, offsets):
    v, n = direction(a, b[None, :] + offsets[:, None])
    u, m = direction(b, a[None, :] - offsets[:, None])
    return np.divide(v + u, n + m, out=np.full_like(v, np.nan), where=n + m > 0)


def closest(train, query):
    ii = np.searchsorted(train, query)
    left = train[np.maximum(ii - 1, 0)]
    right = train[np.minimum(ii, len(train) - 1)]
    return np.min(np.minimum(abs(query - left), abs(right - query)), axis=1)


def positions(w, o, wear, band=0.05, collision=0.002):
    if not (w.complete and o.complete and min(w.n, o.n) >= 3):
        return None, "incomplete or short"
    a, b = w.rel, o.rel
    actual = o.start - w.start
    magnitude = round(abs(actual), 10)
    lower = band * np.floor(magnitude / band + TOL)
    upper = min(lower + band, 0.150)
    index = np.arange(-601, 602)
    z = actual + index * STEP
    z = z[(z * actual > 0) & (abs(z) >= lower - TOL) & (abs(z) < upper - TOL)]
    if not len(z):
        return None, "no signed bin"
    i = np.argmin(abs(z - actual))
    assert abs(z[i] - actual) < TOL
    duration = np.minimum(a[-1], b[-1] + z) - np.maximum(0, z)
    clear = closest(a, b[None, :] + z[:, None]) > collision + TOL
    if duration[i] + TOL < 0.100:
        return None, "under 100 ms"
    if not clear[i]:
        return None, "collision"
    valid = clear & (duration + TOL >= 0.100)
    # #2357 screened the nonwearer against all marks and rhythms of the wearer.
    marks = np.array(
        sorted(
            t - w.start
            for c in wear
            for t in c.t
            if w.start - 0.16 <= t <= w.start + b[-1] + 0.16
        )
    )
    valid &= closest(marks, b[None, :] + z[:, None]) > 0.001 + TOL
    for c in wear:
        if (
            c.n == o.n
            and len(c.gaps) == len(o.gaps)
            and all(abs(x - y) <= 0.01 for x, y in zip(c.gaps, o.gaps))
        ):
            valid &= abs(z + w.start - c.start) > 2
    if not valid[i]:
        return None, "re-screened"
    z = z[valid]
    y = score(a, b, z)
    valid = np.isfinite(y)
    z, y = z[valid], y[valid]
    if len(z) < 25:
        return None, "under 25 choices"
    i = np.argmin(abs(z - actual))
    if abs(z[i] - actual) > TOL:
        return None, "no marks in gaps"
    return (z, y, i), "eligible"


def assemble(by, st, band=0.05, collision=0.002, method=0, verbose=False):
    ws = {tag: [c for c in cs if c.wearer] for tag, cs in by.items()}
    out = []
    funnel = Counter()
    for s, w, o in pairs(roster(by)):
        phase = st.stage(s.tag, w.start, method)
        if phase == "unknown":
            funnel["unknown", "no stage"] += 1
            continue
        x, reason = positions(w, o, ws[s.tag], band, collision)
        funnel["down" if phase == "descent" else "other", reason] += 1
        if x:
            out.append(Placement(s.tag, st.group[s.tag], s.k, w.line, phase, w, o, *x))
    if verbose:
        print("eligibility", band, collision, method, *sorted(funnel.items()))
    return out


def weights(ps, down=True, contrast=False):
    """One weight per group, then date, then pair within the selected stage."""
    groups = sorted(set(p.group for p in ps))
    matrix = []
    names = []
    for group in groups:
        rows = []
        for tag in sorted(set(p.tag for p in ps if p.group == group)):
            a = np.array([p.tag == tag and p.down == down for p in ps], float)
            b = np.array([p.tag == tag and p.down != down for p in ps], float)
            if a.sum() > 0 and (not contrast or b.sum() > 0):
                rows.append(a / a.sum() - (b / b.sum() if contrast else 0))
        if rows:
            matrix.append(np.mean(rows, axis=0))
            names.append(group)
    return names, np.array(matrix).reshape(-1, len(ps))


def interval(gains):
    n = len(gains)
    if n == 0:
        return "unsupported"
    signs = np.array(list(itertools.product([-1, 1], repeat=n)))
    boot = (
        np.random.default_rng(15122026).multinomial(n, [1 / n] * n, 19999) @ gains / n
    )
    lo, hi = np.percentile(boot, [2.5, 97.5])
    tail = np.mean(signs @ gains >= sum(gains) - TOL)
    omit = (sum(gains) - max(gains)) / (n - 1) if n > 1 else np.nan
    return f"G={n} mean {np.mean(gains):+.5f} range [{lo:+.5f},{hi:+.5f}] min omission {omit:+.5f} sign tail {tail:.5f}"


def brief(ps):
    if not ps:
        print("no scores")
        return
    sub = [p for p in ps if p.down]
    print(
        "down and other",
        len(sub),
        len(ps) - len(sub),
        "down top tenth",
        sum(x.best for x in sub),
        "±2ms",
        sum(x.generous for x in sub),
        "expected",
        round(sum(np.mean(x.scores >= x.cutoff) for x in sub), 3),
    )
    gains = np.array([p.gain for p in ps])
    for key, args in [
        ("down", (True, False)),
        ("other", (False, False)),
        ("contrast", (True, True)),
    ]:
        groups, m = weights(ps, *args)
        print(key, interval(m @ gains))


def plant(ps):
    # Simulate the complete score on the fixed set of eligible timings.
    # This is conditional on recovered trains and fixed admissible sets.
    rng = np.random.default_rng(250323)
    M = 5000
    tables = []
    for contrast in [False, True]:
        g, m = weights(ps, True, contrast)
        if not len(g):
            print("plant unsupported")
            return
        n = len(g)
        # Exact group bootstrap distribution of the mean via multinomial weights
        # on the very same 19,999 draws as interval(). For many groups evaluate
        # unique count vectors once and use multiplicities at the quantile.
        bc = np.random.default_rng(15122026).multinomial(n, [1 / n] * n, 19999)
        patterns, freq = np.unique(bc, axis=0, return_counts=True)
        tables.append((m, patterns, freq))
    for prop in [0, 0.10, 0.25, 0.5, 1.0]:
        vals = []
        for p in ps:
            y = rng.choice(p.scores, size=M)
            if p.down:
                y = np.where(rng.random(M) < prop, p.scores.max(), y)
            vals.append(y - p.scores.mean())
        vals = np.array(vals)
        votes = []
        for j, (m, k, counts) in enumerate(tables):
            y = m @ vals
            good = y.mean(axis=0) > (0 if j else 0.05) - TOL * (1 if not j else -1)
            for i in range(0, M, 128):
                # Interpolate order statistics 499 and 500 at 499.95,
                # matching np.percentile of all 19,999 draws (zero-based).
                values = (k @ y[:, i : i + 128]) / len(y)
                nonpos = counts @ (values <= 0)
                hit = nonpos <= 499
                for c in np.flatnonzero(nonpos == 500):
                    col = values[:, c]
                    hit[c] = 0.05 * max(col[col <= 0]) + 0.95 * min(col[col > 0]) > 0
                good[i : i + 128] &= hit
            votes.append(good)
        print(
            "planted",
            prop,
            "of",
            M,
            "down, difference, both",
            sum(votes[0]),
            sum(votes[1]),
            sum(votes[0] & votes[1]),
        )


def main(root):
    check(root)
    st = Stages()
    by = calls(root)
    ps = assemble(by, st, verbose=True)
    print("tag down n top with-2ms mean-gain other n top with-2ms mean-gain")
    for tag in sorted({p.tag for p in ps}):
        print(tag, end=" ")
        for down in (True, False):
            sub = [p for p in ps if p.tag == tag and p.down == down]
            print(
                len(sub),
                sum(p.best for p in sub),
                sum(p.generous for p in sub),
                round(np.mean([p.gain for p in sub]), 5) if sub else "-",
                end=" " if down else "",
            )
        print()
    print("all dates")
    brief(ps)
    print("seven dates")
    brief([p for p in ps if p.tag in SEVEN])
    print("without selected examples")
    brief([p for p in ps if p.line not in CASES])
    print("without 2 March")
    brief([p for p in ps if p.tag != "061b"])
    print("selected examples and other stereo descent")
    for p in ps:
        if p.line in (72, 137, 143):
            print(
                p.line,
                "choices",
                len(p.scores),
                "actual",
                round(p.scores[p.actual], 5),
                "mean",
                round(p.scores.mean(), 5),
                "at least as good",
                round(p.chance, 5),
                "top",
                p.best,
            )
    for args in [(0.15, 0.002, 0), (0.05, 0.01, 0), (0.05, 0.002, 1)]:
        other = assemble(by, st, *args, verbose=True)
        brief(other)
    for minimum in [0.002, 0.02]:
        print("within-train gap minimum", minimum)
        brief([p for p in ps if min(min(p.w.gaps), min(p.o.gaps)) >= minimum])
    plant(ps)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
