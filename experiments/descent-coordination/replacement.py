"""Search for an additional pulse when an annotated time sits on a loud tail."""

from pathlib import Path
import sys
import numpy as np
from scipy.signal import correlate, find_peaks
from field import Audio
from tails import (
    FS,
    ANCHOR,
    WIDTH,
    peak,
    snippets,
    spatial,
    spatial_model,
    alignment,
    leave_one,
    l2,
)
from residual import predict, fraction
from acoustics import delay_scores

MS = 120
START = ANCHOR + 2 * MS
STOP = ANCHOR + 35 * MS + 1
LATE = round(0.3049333333 * FS)


def loud(data, w, raw=False):
    x, y = data.read(w)
    k = [peak(y, data.index(w, t)) for t in w.t]
    z = x if raw else y
    u = np.array([z[i - ANCHOR : i + MS * 41] for i in k])
    if raw:
        u -= u[:, :MS].mean(axis=1, keepdims=True)
    return u, np.array(k)


def templates(data, c, j):
    z = snippets(data, c)[0]
    return np.delete(z, j, axis=0)


def estimates(x, k, short=False):
    s = x[k - MS : k + MS].copy()
    assert len(s) == 2 * MS
    if short:
        z = np.zeros_like(s)
        z[96:144] = s[96:144] * np.hanning(48)[:, None]
        s = z
    d, q, edge = delay_scores(s[None])
    return np.r_[d[0], q[0], float(edge[0])]


def projection(y, refs, h, width=WIDTH, normalize=False):
    x = spatial(y, h).ravel()
    samples = np.arange(ANCHOR - width, ANCHOR + width)
    scores = []
    for r in refs:
        template = spatial(r, h)[samples, 0]
        u = correlate(x, template, mode="same", method="fft") / max(1e-14, l2(template))
        if normalize:
            u /= np.sqrt(
                np.maximum(
                    1e-24,
                    correlate(
                        x * x, np.ones(len(template)), mode="same", method="direct"
                    ),
                )
            )
        scores.append(u)
    return np.array(scores)


def maximum(scores):
    index = scores[:, START:STOP].argmax(axis=1) + START
    return (index - ANCHOR) / MS, scores[np.arange(len(scores)), index]


def controls(data, refs):
    phases = []
    rows = []
    for k, c in data.solo.items():
        if not (
            c.wearer
            and c.n == 5
            and k in data.refs
            and len(data.refs[k].valid) == c.n
            and min(c.gaps) > 0.03
        ):
            continue
        seg, _ = loud(data, c)
        for j in range(len(seg)):
            h = spatial_model(seg, j)
            rows.append(maximum(projection(seg[j], refs, h))[1])
            phases.append(data.st.stage(c.tag, c.start))
    return np.array(rows), np.array(phases)


def whole(data, w, o, refs, h):
    _, y = data.read(w)
    p0 = data.index(w, o.start)
    ref2 = data.index(w, o.t[1])
    score = projection(y, refs, h)
    print("scan maximum using each weak template. relative ms and projections")
    for j in range(len(refs)):
        known = ref2 if j == 0 else p0
        k = known - MS * 2 + np.argmax(score[j, known - MS * 2 : known + MS * 2 + 1])
        print(
            "  cross-template probe",
            j + 1,
            "relative peak ms and strength",
            round((k - p0) / MS, 4),
            round(score[j, k], 5),
        )
        use = (np.arange(len(y)) >= p0 + 20 * MS) & (np.arange(len(y)) <= p0 + 400 * MS)
        use &= (np.arange(len(y)) < ref2 - 2 * MS) | (
            np.arange(len(y)) > ref2 + 20 * MS
        )
        peaks = find_peaks(np.where(use, score[j], -np.inf), distance=2 * MS)[0]
        kk = peaks[score[j, peaks].argsort()[::-1][:12]]
        print(
            "  peaks", np.column_stack(((kk - p0) / MS, score[j, kk])).round(5).tolist()
        )
    return score


def profiles(data, y, center, h):
    print(
        "spatial normalized correlation within ±0.35 ms of peak using short and long templates"
    )
    for line in (134, 136, 138, 141, 142, 144):
        refs = snippets(data, data.cs[line])[0]
        if line == 136:
            refs = refs[:2]
        rows = []
        for width, after in [(48, 48), (120, 1320)]:
            x = spatial(y, h)[center - width - 42 : center + after + 42, 0]
            segments = np.lib.stride_tricks.sliding_window_view(x, width + after)
            dim = segments.shape[1]
            assert dim == width + after
            z = np.array(
                [spatial(a, h)[ANCHOR - width : ANCHOR + after, 0] for a in refs]
            )
            s = (segments @ z.T) / np.outer(
                np.linalg.norm(segments, axis=1), np.linalg.norm(z, axis=1)
            )
            rows.append(s.max(axis=0).round(4).tolist())
        print(" ", line, *rows)


def evaluate(data, w, o, i, j):
    print("candidate", w.line, o.line, "marks", i + 1, j + 1)
    seg, centers = loud(data, w)
    refs = templates(data, o, j)
    h = spatial_model(seg, i)
    pred = leave_one(seg, alignment(seg), i)
    x = seg[i]
    offset = data.index(w, o.start) - centers[i]
    old = ANCHOR + data.index(w, o.t[j]) - centers[i]
    th, phase = controls(data, refs)
    bound = np.percentile(th, 95, axis=0)
    scores = projection(x, refs, h)
    neighbors = np.array(
        [
            maximum(projection(q, refs, spatial_model(seg, k)))[1]
            for k, q in enumerate(seg)
            if k != i
        ]
    )
    best, tot = maximum(scores)
    print("  2-35 ms individual maxima ms and values", best.round(4), tot.round(5))
    print(
        "  same-train maxima, 150-control p95",
        neighbors.max(axis=0).round(5),
        bound.round(5),
    )
    med = np.median([estimates(r, ANCHOR)[:2] for r in refs], axis=0)
    print("  median target delays", med.round(3))

    def detail(key, k):
        d0 = estimates(x, k)[:2]
        d1 = estimates(x - pred, k)[:2]
        val = scores[:, k - 42 : k + 43].max(axis=1)
        fit = fraction(x, pred, k)[-1]
        ok = (
            np.max(np.abs(np.stack([d0, d1]) - med)) <= 5
            and fit < 0.2
            and np.all(val > bound)
            and np.all(val > neighbors.max(axis=0))
        )
        print(
            " ",
            key,
            "lag, rel ms, fit",
            *np.round([(k - ANCHOR) / MS, (k - ANCHOR - offset) / MS, fit], 5),
            "delays orig, residual, short and short residual",
            *np.round(
                [d0, d1, estimates(x, k, True)[:2], estimates(x - pred, k, True)[:2]], 3
            ).tolist(),
            "spatial",
            val.round(5),
            "pass",
            bool(ok),
        )
        return val

    detail("marked", old)
    # Search for a positive response to every template. Local score at zero lag.
    objective = np.min(
        scores / np.maximum(np.maximum(neighbors.max(axis=0), bound)[:, None], 1e-14),
        axis=0,
    )
    best_joint = START + np.argmax(objective[START:STOP])
    detail("max-min", best_joint)
    if w.line != 137:
        return
    k = ANCHOR + offset + LATE
    print("  full planned alternate test")
    val = detail("304.933", k)
    for label in sorted(set(phase)):
        ss = th[phase == label]
        print(
            " ",
            label,
            len(ss),
            "p95, equal or higher per template",
            np.percentile(ss, 95, axis=0).round(5),
            (ss >= val).sum(axis=0),
        )
    others = alignment(seg)
    for q in range(len(seg)):
        z = leave_one(seg, others, q)
        hq = spatial_model(seg, q)
        u = projection(seg[q], refs, hq)
        print(
            "  held",
            q + 1,
            "original and alternate energy predicted, spatial maxima",
            round(fraction(seg[q], z, old)[-1], 4),
            round(fraction(seg[q], z, k)[-1], 4),
            u[:, k - 42 : k + 43].max(axis=1).round(6),
            "whole window",
            maximum(u)[1].round(6),
        )
    for raw in [False, True]:
        u, _ = loud(data, w, raw)
        v = u[i]
        for name, ids in [("early", [0, 1, 2]), ("all", [0, 1, 2, 4])] + [
            (f"donor{d + 1}", [d]) for d in [0, 1, 2, 4]
        ]:
            model = predict(v, u[ids])
            print(
                "  raw" if raw else "  standard",
                name,
                "fit orig, alt and alt residual delay",
                *np.round([fraction(v, model, m)[-1] for m in [old, k]], 5),
                estimates(v - model, k)[:2].round(3),
            )
    whole(data, w, o, refs, h)
    profiles(data, x, k, h)
    print(
        "  2–35 ms strongest residual peaks 1 ms apart, rel ms, residual amplitude, delays, corr"
    )
    energy = abs(x - pred).sum(axis=1)
    peaks = find_peaks(energy[START:STOP], distance=MS)[0] + START
    for m in sorted(peaks, key=lambda m: -energy[m])[:12]:
        print(
            " ",
            *np.round(
                [(m - ANCHOR - offset) / MS, energy[m], *estimates(x - pred, m)[:3]], 5
            ),
        )


def main(root):
    data = Audio(root)
    for w, o in data.candidates():
        for i, a in enumerate(w.t):
            for j, b in enumerate(o.t):
                if 0 < b - a <= 0.016:
                    evaluate(data, w, o, i, j)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
