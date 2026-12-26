"""How often is there support in comparable parts of the dive?"""

from collections import defaultdict
import itertools
from pathlib import Path
import sys
import numpy as np
from scipy.io import loadmat
from scipy.ndimage import median_filter, percentile_filter
from records import Stages, calls, check, roster, SEVEN, pairs
from onset import row_data, fit


class Sensor:
    def __init__(self, file, wear):
        raw = loadmat(file, variable_names=["p", "Aw", "fs"])
        fs = float(raw["fs"].item())
        p = raw["p"].astype(float).ravel()
        indices = np.arange(len(p))
        ref = median_filter(np.where(np.isfinite(p), p, 0), int(5 * fs) | 1)
        bad = (abs(p - ref) > 8) | (p < -5) | (p > 1300) | ~np.isfinite(p)
        bad[: int(2 * fs)] = True
        p[bad] = np.interp(indices[bad], indices[~bad], p[~bad])
        step = int(5 * fs)
        minima = p[: len(p) // step * step].reshape(-1, step).min(axis=1)
        zero = np.clip(percentile_filter(minima, 2, size=361, mode="nearest"), -3, 1.5)
        self.p = p - np.interp(indices, np.arange(len(minima)) * step + step / 2, zero)
        self.fs = fs
        self.a = raw["Aw"].astype(float)
        self.wear = wear
        assert len(self.a) == len(p) and self.a.shape[1] == 3
        self.bad = bad

    def before(self, t):
        if t < self.wear[0] + 6 or t > self.wear[1] or t > len(self.a) / self.fs:
            return None
        a, b, c, d = [int(np.ceil((t - x) * self.fs)) for x in [6, 5, 1, 0]]
        p = self.p[c:d].mean()
        slope = (p - self.p[a:b].mean()) / 5
        activity = np.sqrt(np.sum(np.diff(self.a[b:d], axis=0) ** 2, axis=1).mean())
        if not np.all(np.isfinite([p, slope, activity])):
            return None
        return float(p), float(slope), float(activity), bool(self.bad[a:d].any())


def attributes(by, st, paths):
    ss = roster(by, SEVEN)
    seq = row_data(ss, st)
    lookup = {w.line: (s, w) for s in ss for w in s.wear}
    result = []
    for tag in SEVEN:
        sensor = Sensor(paths[tag], st.wear[tag])
        boundaries = []
        previous = None
        for a, b, phase, _ in st.bouts[tag]:
            if (previous == "descent") != (phase == "descent"):
                boundaries.append(a)
            previous = phase
        if previous == "descent":
            boundaries.append(b)
        for row in seq:
            if row["tag"] != tag:
                continue
            s, w = lookup[row["line"]]
            values = sensor.before(w.start)
            if values is None:
                continue
            depth, speed, movement, bad = values
            prior = sum(0.15 < w.start - c.start <= 10 for c in s.wear + s.other)
            result.append(
                dict(
                    **row,
                    phase=st.stage(tag, w.start),
                    depth=depth,
                    speed=speed,
                    movement=movement,
                    bad=bad,
                    boundary=min([abs(w.start - t) for t in boundaries] + [np.inf]),
                    band=np.searchsorted([2, 5, 10, 20, 50, 100], depth, side="right"),
                    duration=np.searchsorted([0.5, 1], w.duration, side="right"),
                    five=w.n == 5,
                    prior=np.searchsorted([2, 4], prior, side="right"),
                )
            )
    split = np.quantile([r["movement"] for r in result], [1 / 3, 2 / 3])
    for r in result:
        r["motion"] = np.searchsorted(split, r["movement"], side="right")
    print(
        "labeled wearer starts",
        len(seq),
        "usable",
        len(result),
        "with pressure repairs",
        sum(r["bad"] for r in result),
        "movement cutpoints",
        split.round(6),
    )
    return result


def compare(rows, name, columns=(), ctrl="block1"):
    table = defaultdict(lambda: np.zeros(6))
    for r in rows:
        key = tuple(r[k] for k in ("tag", *columns))
        j = 0 if r["down"] else 1
        table[key][j] += r["observed"]
        table[key][j + 2] += r[ctrl]
        table[key][j + 4] += 1
    t = {k: x for k, x in table.items() if min(x[2:4]) > 1e-10}
    if not t:
        print(name, ctrl, "no comparable strata")
        return
    z = np.array(list(t.values()))
    tag_to_group = {r["tag"]: r["group"] for r in rows}
    keys = [tag_to_group[k[0]] for k in t]
    informative = set(g for g, u in zip(keys, z) if sum(u[:2]) > 0)
    tags = set(k[0] for k, u in t.items() if sum(u[:2]) > 0)
    score = fit(z[:, :4])
    if len(informative) > 1:
        leave = fit(
            z[:, :4],
            (np.array(sorted(informative))[:, None] != np.array(keys)).astype(float),
        )
        worst = round(np.nanmin(leave), 4)
    else:
        worst = "—"
    u = z.sum(axis=0)
    print(
        name,
        ctrl,
        "strata",
        len(t),
        "dates",
        len(tags),
        "groups",
        len(informative),
        "W",
        u[4:].astype(int),
        "near",
        u[:2].astype(int),
        "expected",
        u[2:4].round(3),
        "ratio",
        round(score, 4),
        "min omission",
        worst,
    )


def coverage(rows):
    for phase in sorted({r["phase"] for r in rows}):
        sub = [r for r in rows if r["phase"] == phase]
        print(
            phase,
            len(sub),
            "near",
            sum(r["observed"] for r in sub),
            "depth 10/50/90",
            np.quantile([r["depth"] for r in sub], [0.1, 0.5, 0.9]).round(2),
            "speed",
            np.quantile([r["speed"] for r in sub], [0.1, 0.5, 0.9]).round(2),
        )
    compare(rows, "all")
    for threshold in (5, 15):
        compare(
            [x for x in rows if x["boundary"] >= threshold], f"boundary≥{threshold}s"
        )
    for threshold in (2, 5, 10, 20):
        compare([x for x in rows if x["depth"] > threshold], f"depth>{threshold}m")
    for phase in ("surface", "shallow", "ascent"):
        compare([x for x in rows if x["down"] or x["phase"] == phase], phase)
    for keys in [
        ("band",),
        ("duration",),
        ("five",),
        ("prior",),
        ("motion",),
        ("band", "duration"),
        ("band", "five"),
        ("band", "prior"),
        ("band", "motion"),
        ("duration", "prior"),
        ("duration", "five", "prior", "motion"),
        ("band", "duration", "five", "prior", "motion"),
    ]:
        for ctrl in ("block1", "published"):
            compare(rows, "+".join(keys), keys, ctrl)


def surface(by, st, paths):
    sensor = Sensor(paths["061b"], st.wear["061b"])
    for s, w, o in pairs(roster(by)):
        if w.line not in (72, 137, 143):
            continue
        p, d, m, bad = sensor.before(w.start)
        print(
            "stereo descent",
            w.line,
            o.line,
            "depth, prior slope, activity, repaired",
            np.round([p, d, m], 4),
            bad,
        )
        # Ranges over preceding-second pressure data with 10 s clock sensitivity.
        lag = (o.start - w.start) * 1000
        for shift in (0, 10):
            span = np.arange(-shift, shift + 0.00001, 1 / sensor.fs)
            depth = np.array([sensor.before(w.start + t)[0] for t in span])
            lo = 2000 * max(0, min(depth) - 5) / 1550
            hi = 2000 * (max(depth) + 5) / 1450
            print(
                "  shift ±",
                shift,
                "surface lag bounds",
                round(lo, 2),
                round(hi, 2),
                "observed o-w ms",
                round(lag, 2),
                "compatible either way",
                bool(lo <= abs(lag) <= hi),
            )
        times = sorted(w.t + o.t)
        print("  partial pooled constant-drift lag match counts from two up")
        for err in [0.001, 0.002, 0.005]:
            out = partial(times, err)
            print(
                "  tolerance ms",
                err * 1000,
                "max tracks matched",
                out[0],
                "lag bounds of possible pairings",
                np.round(out[1:], 3),
            )


def partial(t, err):
    """Enumerate all ordered subsets for a possible direct-to-copy line."""
    t = np.array(t) - min(t)
    for n in range(len(t) // 2, 0, -1):
        possible = []
        for s in itertools.combinations(range(len(t)), 2 * n):
            for first in itertools.combinations(s, n):
                second = [i for i in s if i not in first]
                x = t[list(first)]
                diff = t[second] - x
                if min(diff) <= 0:
                    continue
                xs = np.r_[0, x]
                a = np.r_[0.002, diff - err]
                b = np.r_[0.15, diff + err]
                low, high = -0.0125, 0.0125
                for i, j in itertools.combinations(range(n + 1), 2):
                    dx = xs[j] - xs[i]
                    if dx > 0:
                        low = max(low, (a[j] - b[i]) / dx)
                        high = min(high, (b[j] - a[i]) / dx)
                    elif min(b[i], b[j]) < max(a[i], a[j]):
                        low, high = 1, -1
                if high >= low - 1e-12:
                    possible.extend(diff)
        if possible:
            return n, min(possible) * 1000, max(possible) * 1000
    return 0, np.nan, np.nan


def main(root):
    st = Stages()
    paths = check(root, sensors=SEVEN)
    by = calls(root)
    rows = attributes(by, st, paths)
    coverage(rows)
    surface(by, st, paths)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
