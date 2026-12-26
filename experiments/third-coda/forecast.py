"""Group-held-out conditional forecasts. A call model common to both cancels."""

from collections import Counter
from itertools import pairwise
from math import sqrt

import numpy as np
from scipy.special import expit
from scipy.stats import t as student

from records import DAYINDEX, S
from reports import avg
from windows import arm, copy_or_share, pair_failure, past_form

MODELS = ("constant", "history", "near", "displaced", "earlier_counts", "linear", "linear_near")
RIVALS = (
    ("near", "history"),
    ("near", "displaced"),
    ("near", "earlier_counts"),
    ("linear_near", "linear"),
    ("near", "constant"),
)


def earlier(tl, w, k, counts=False):
    a = w.a
    look = {v.who: v.n for v in (a, w.b)}
    result = []
    for x, y in pairwise(tl.calls[: tl.pos[a.line]]):
        if x.scene != a.scene or y.scene != a.scene or {x.who, y.who} != set(look):
            continue
        if max(x.end, y.end) + S >= a.t or pair_failure(tl, x, y) or copy_or_share(x, y):
            continue
        if counts and (look[x.who] != x.n or look[y.who] != y.n):
            continue
        timing = arm(x, y)
        if timing in ("near", k):
            result.append(1 if timing == "near" else -1)
    return result[-1] if result else 0


def features(tl, w, k, depth):
    a, b = w.a, w.b
    history = tl.before(a)
    out = []
    for sec in (5, 30):
        past = [x for x in history if x.t >= a.t - sec * S]
        out.extend((len(past), sum(x.who == w.who for x in past)))
    for who in (w.who, a.who, b.who):
        last = max((x.t for x in history if x.who == who), default=a.t - 30 * S)
        p = past_form(tl, a, who, 30)
        out.extend(((a.t - last) / S, p.n if p else 0, bool(p and p.n == 5), p is not None))
    c = [x for x in history if x.who == w.who and x.full and x.end < a.t]
    out.extend(
        (
            len(c),
            sum(x.n == 5 for x in c),
            w.who == 1,
            a.focal,
            b.focal,
            len(tl.segment(b.t + 1, w.time)),
        )
    )
    for x in (a, b):
        out.extend((x.n, x.n == 5, x.duration / S, x.rhythm[0], x.rhythm[-1], max(x.rhythm)))
    m = depth(a)
    out.extend((*(m or (0, 0)), m is None))
    linear = [(b.t - a.t) / S, max(0, min(a.end, b.end) - b.t) / S, (w.time - a.t) / S]
    enc = [1 if w.kind == "near" else -1, earlier(tl, w, k), earlier(tl, w, k, True)]
    return out, linear, enc


def fit(x, y, wt):
    """Newton updates with a line search. The prior prevents separation."""
    beta = np.zeros(x.shape[1])
    ridge = np.diag([0.0] + [4.0] * (len(beta) - 1))

    def fun(b):
        z = x @ b
        return float(
            wt @ (np.logaddexp(0, z) - y * z)
            + 0.5 * b @ ridge @ b
            + np.logaddexp(0, b[0])
            - 0.5 * b[0]
        )

    for _ in range(100):
        p = expit(x @ beta)
        q = expit(beta[0])
        grad = x.T @ (wt * (p - y)) + ridge @ beta
        grad[0] += q - 0.5
        if np.max(abs(grad)) < 1e-8:
            return beta
        hess = x.T @ ((wt * p * (1 - p))[:, None] * x) + ridge
        hess[0, 0] += q * (1 - q)
        step = np.linalg.solve(hess, grad)
        size = 1
        while fun(beta - size * step) > fun(beta) + 1e-12:
            size /= 2
            if size < 1e-10:
                raise ArithmeticError("line search")
        beta -= size * step
    raise ArithmeticError("training did not converge")


def predict(base, linear, extra, y, g, train, test):
    sizes = Counter(g[train])
    wt = np.array([len(g[train]) / len(sizes) / sizes[group] for group in g[train]])
    full = np.column_stack((base, linear))
    mu = np.average(full[train], axis=0, weights=wt)
    sd = np.sqrt(np.average((full[train] - mu) ** 2, axis=0, weights=wt))
    z = np.clip((full - mu) / np.where(sd < 1e-8, 1, sd), -3, 3)
    const = np.ones((len(y), 1))
    hist = np.column_stack((const, z[:, : base.shape[1]]))
    linear = np.column_stack((const, z))
    xs = [
        const,
        hist,
        *[np.column_stack((hist, v)) for v in extra.T],
        linear,
        np.column_stack((linear, extra[:, 0])),
    ]
    return {key: x[test] @ fit(x[train], y[train], wt) for key, x in zip(MODELS, xs, strict=True)}


def interval(values):
    n = len(values)
    if n < 2:
        return None, None
    d = float(np.std(values, ddof=1) * student.ppf(0.975, n - 1) / sqrt(n))
    mu = avg(values)
    return mu - d, mu + d


def evaluate(out, key, ws, truth, inputs, blocks, subset):
    data = [w for w in ws if truth[w].c]
    if subset.startswith("decoy"):
        data = [w for w in data if inputs[w][2][2 if subset == "decoy_counts" else 1] != 0]

    def group(w):
        return blocks[w.tag[:3]]

    counts = Counter(map(group, data))
    if counts and subset == "remove_largest":
        remove = min(counts, key=lambda k: (-counts[k], DAYINDEX[k]))
        data = [w for w in data if group(w) != remove]
    if subset == "remove_061":
        data = [w for w in data if group(w) != blocks["061"]]
    groups = np.array(list(map(group, data)))
    y = np.array([truth[w].five for w in data])
    losses = []
    nscored = 0
    informative = 0
    if data:
        base, linear, extra = [np.array(u, dtype=float) for u in zip(*(inputs[w] for w in data))]
        for held in sorted(set(groups), key=DAYINDEX.get):
            test = groups == held
            train = ~test
            ok = len(set(extra[train, 0])) == 2
            two = len(set(extra[test, 0])) == 2
            means = {}
            if ok:
                logits = predict(base, linear, extra, y, groups, train, test)
                means = {
                    k: float(np.mean(np.logaddexp(0, v) - v * y[test])) for k, v in logits.items()
                }
                losses.append(means)
                nscored += sum(test)
                informative += int(two)
                if subset == "full" and key[2] == "date":
                    for i, j in enumerate(np.flatnonzero(test)):
                        w = data[j]
                        out.put(
                            "predictions",
                            "role control split held tag A_line arm five " + " ".join(MODELS),
                            *key,
                            held,
                            w.tag,
                            w.a.line,
                            w.kind,
                            int(y[j]),
                            *(float(expit(logits[m][i])) for m in MODELS),
                        )
            if subset == "full":
                out.put(
                    "folds",
                    "role control split held train_n train_near test_n test_near decoy decoy_counts supported "
                    + " ".join(MODELS),
                    *key,
                    held,
                    sum(train),
                    sum(extra[train, 0] > 0),
                    sum(test),
                    sum(extra[test, 0] > 0),
                    sum(extra[test, 1] != 0),
                    sum(extra[test, 2] != 0),
                    ok,
                    *(means.get(m) for m in MODELS),
                )
    for model, rival in RIVALS:
        gain = [d[rival] - d[model] for d in losses]
        out.put(
            "scores",
            "role control split sample model rival n known_groups scored_n scored_groups scored_paired_groups gain low high",
            *key,
            subset,
            model,
            rival,
            len(data),
            len(set(groups)),
            int(nscored),
            len(losses),
            informative,
            avg(gain),
            *interval(gain),
        )


def analyze(out, p, depth, splits):
    for (role, k), ws in p.retained.items():
        inputs = {w: features(p.tags[w.tag], w, k, depth) for w in ws}
        for field, groups in splits.items():
            for subset in ("full", "remove_largest", "remove_061", "decoy", "decoy_counts"):
                evaluate(out, (role, k, field or "date"), ws, p.answers, inputs, groups, subset)
