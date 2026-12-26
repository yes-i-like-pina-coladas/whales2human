"""Independent feature construction and solver for every date-held-out prediction."""

import csv
import sys
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import pairwise
from pathlib import Path

import numpy as np
from scipy.io import loadmat
from scipy.optimize import minimize
from scipy.special import expit

from verify import DATA, HERE, ORIGINS, WEAR, D, choose, label, last, parse, read


def earlier(tape, a, b, compare):
    counts = Counter(x.ts for x in tape)
    key = {a.voice: a.n, b.voice: b.n}
    result = [0, 0]
    for x, y in pairwise(tape):
        if y.ts >= a.ts:
            break
        if not (x.scene == y.scene == a.scene and {x.voice, y.voice} == set(key)):
            continue
        if not (x.full and y.full and counts[x.ts] == counts[y.ts] == 1):
            continue
        if None in [x.wearer, y.wearer] or max(x.stop, y.stop) + 1 >= a.ts:
            continue
        if min(abs(t - u) for t in x.marks for u in y.marks) <= D(".002"):
            continue
        if x.n == y.n and max(abs(r - s) for r, s in zip(x.dt, y.dt)) <= D(".01"):
            continue
        gap = y.ts - x.ts
        overlap = min(x.stop, y.stop) - y.ts
        if gap < D(".15") and overlap >= D(".10"):
            k = 1
        elif (compare == "offset" and D(".15") <= gap <= D(".50") and overlap >= D(".1")) or (
            compare == "stagger" and D(".15") <= y.ts - x.stop <= D(".50")
        ):
            k = -1
        else:
            continue
        result[0] = k
        if x.n == key[x.voice] and y.n == key[y.voice]:
            result[1] = k
    return result


@lru_cache(maxsize=3)
def load(path):
    z = loadmat(path, variable_names=["p", "fs"])
    return z["p"].astype(float).flatten(), float(z["fs"].item())


def depth(file, a):
    v, hz = load(file)
    values = []
    for offset in (0, 10):
        t = a.ts - offset
        start = max(0, int(float(t - 1) * hz) - 3)
        p = [
            v[j]
            for j in range(start, min(len(v), int(float(t) * hz) + 3))
            if t - 1 < D(j) / D(str(hz)) <= t
            and -5 <= v[j] <= 1300
            and not (a.tag == "091a" and 6432 <= j / hz <= 6444)
        ]
        if not p:
            return [0, 0, 1]
        values.append(float(np.median(p)))
    return [values[0], values[0] - values[1], 0]


def build(tape, a, b, who, k, end, compare, file):
    past = [x for x in tape if x.scene == a.scene and a.ts - 30 <= x.ts < a.ts]
    base = []
    for width in [5, 30]:
        events = [x for x in past if x.ts >= a.ts - width]
        base.extend([len(events), sum(x.voice == who for x in events)])
    for speaker in (who, a.voice, b.voice):
        rows = [x for x in past if x.voice == speaker]
        x = last(rows)
        good = bool(x and x.full and x.stop < a.ts)
        base.extend(
            [a.ts - rows[-1].ts if rows else 30, x.n if good else 0, good and x.n == 5, good]
        )
    called = [x for x in past if x.voice == who and x.full and x.stop < a.ts]
    base.extend(
        [
            len(called),
            sum(x.n == 5 for x in called),
            who == "1",
            a.wearer,
            b.wearer,
            sum(b.ts < x.ts <= end for x in tape),
        ]
    )
    for x in (a, b):
        fractions = [t / sum(x.dt) for t in x.dt]
        base.extend([x.n, x.n == 5, sum(x.dt), fractions[0], fractions[-1], max(fractions)])
    base.extend(depth(file, a))
    extra = [1 if k == "near" else -1, *earlier(tape, a, b, compare)]
    linear = [b.ts - a.ts, max(0, min(a.stop, b.stop) - b.ts), end - a.ts]
    return np.array([*base, *linear, *extra], dtype=float)


def probabilities(data, held):
    block = [z[1] for z in data]
    x = np.array([z[2] for z in data])
    y = np.array([int(z[3]) for z in data])
    itest = [i for i, z in enumerate(block) if z == held]
    train = [i for i, z in enumerate(block) if z != held]
    if len(set(x[train, -3])) != 2:
        return {}
    wt = np.array([1 / block.count(block[i]) for i in train])
    wt *= len(train) / sum(wt)
    for j in range(x.shape[1] - 3):
        center = sum(wt * x[train, j]) / len(train)
        x[:, j] -= center
        sd = np.sqrt(sum(wt * x[train, j] ** 2) / len(train))
        if sd >= 1e-8:
            x[:, j] /= sd
        x[:, j] = x[:, j].clip(-3, 3)
    const = np.ones((len(x), 1))
    result = defaultdict(dict)
    for name, width, add in (
        ("constant", 0, None),
        ("history", -6, None),
        ("near", -6, -3),
        ("displaced", -6, -2),
        ("earlier_counts", -6, -1),
        ("linear", -3, None),
        ("linear_near", -3, -3),
    ):
        features = np.hstack((const, x[:, :width]))
        if add is not None:
            features = np.column_stack((features, x[:, add]))
        prior = np.r_[1.0, np.zeros(features.shape[1] - 1)]
        z = np.vstack((features[train], prior, prior))
        signs = 1 - 2 * np.r_[y[train], 0, 1]
        weight = np.r_[wt, 0.5, 0.5]

        def loss(b):
            d = (z @ b) * signs
            grad = (weight * signs * expit(d)) @ z
            grad[1:] += 4 * b[1:]
            return float(weight @ np.logaddexp(d, 0) + 2 * np.dot(b[1:], b[1:])), grad

        res = minimize(loss, np.zeros_like(prior), jac=True, method="BFGS", options={"gtol": 1e-10})
        if np.max(abs(res.jac)) > 1e-6:
            raise ArithmeticError("BFGS residual")
        for i in itest:
            result[data[i][0]][name] = float(expit(features[i] @ res.x))
    return result


def verify(root, folder):
    with (HERE / "inputs.tsv").open() as f:
        manifest = [r for r in csv.DictReader(f, delimiter="\t") if r["path"].startswith("S06/")]
    import hashlib

    files = {}
    for r in manifest:
        fname = root / r["path"]
        with fname.open("rb") as f:
            if hashlib.file_digest(f, "sha256").hexdigest() != r["sha256"]:
                raise ValueError(fname)
        files[fname.stem[5:9]] = fname
    periods = {
        r["tag"][-4:]: (D(r["on_whale_s"]), D(r["off_whale_s"]))
        for r in read(HERE.parent / "behaviour-labels" / "deployments.csv", WEAR)
    }
    tags = defaultdict(list)
    for i, r in enumerate(read(root / "S19A" / "dswp-2014-2016-retagged-maor-2025.csv", DATA), 2):
        tags[r["Tag"][-4:]].append(parse(i, r))
    comparisons = {}
    for tag in ORIGINS:
        tags[tag].sort(key=lambda row: (row.ts, row.id))
    for role in ("wearer", "prior"):
        for control in ("stagger", "offset"):
            data = []
            for tag in ORIGINS:
                block = {"091": "090", "100": "097", "134": "133"}.get(tag[:3], tag[:3])
                tape = tags[tag]
                for a, b, who, k, stop, horizon in choose(tape, periods[tag], role, control):
                    c, _ = label(tape, periods[tag][1], a, b, who, stop, horizon)
                    if c is not None:
                        data.append(
                            (
                                a.id,
                                block,
                                build(tape, a, b, who, k, stop, control, files[tag]),
                                c.n == 5,
                            )
                        )
            for held in sorted({z[1] for z in data}):
                for i, prob in probabilities(data, held).items():
                    comparisons[role, control, held, i] = prob
    errors = []
    with (folder / "predictions.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            generated = comparisons.pop((r["role"], r["control"], r["held"], int(r["A_line"])))
            errors.extend(abs(v - float(r[name])) for name, v in generated.items())
    if comparisons or max(errors) > 1e-6:
        raise AssertionError((list(comparisons), max(errors)))
    print(
        f"Verified {len(errors)} probabilities with BFGS. Maximum absolute difference {max(errors):.3g}."
    )


if __name__ == "__main__":
    verify(Path(sys.argv[1]), Path(sys.argv[2]) if len(sys.argv) > 2 else HERE / "results")
