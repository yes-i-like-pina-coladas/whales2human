"""After seeing a stronger peak at 298.617 ms, check the full multipulse signal."""

from pathlib import Path
import sys
import numpy as np
from scipy.signal import correlate
from numpy.lib.stride_tricks import sliding_window_view
from field import Audio
from tails import FS, ANCHOR, peak, spatial_model, snippets, alignment, leave_one
from replacement import estimates, MS, START, STOP, projection
from residual import fraction, predict

CANDIDATE = 35834  # samples after 136 starts
PERIOD = 3.1792
PRE = 48
POST = 1632


def segments(data, w):
    _, y = data.read(w)
    k = [peak(y, data.index(w, t)) for t in w.t]
    return np.array([y[i - ANCHOR : i + MS * 51] for i in k]), np.array(k)


def eligible(data):
    for k, c in data.solo.items():
        if (
            c.wearer
            and c.n == 5
            and k in data.refs
            and len(data.refs[k].valid) == c.n
            and min(c.gaps) > 0.03
        ):
            yield c


def transfer(u, j, n):
    if n == 8:
        return spatial_model(u, j)
    if n < 0:
        return n
    mats = []
    targets = []
    for i, y in enumerate(u):
        if i != j:
            a = sliding_window_view(y[:, 0], 2 * n + 1)
            mats.append(a[ANCHOR - 48 - n : ANCHOR + 780 - n])
            targets.append(y[ANCHOR - 48 : ANCHOR + 780, 1])
    X = np.vstack(mats)
    A = X.T @ X
    return np.linalg.solve(
        A + np.eye(len(A)) * 0.001 * np.diag(A).mean(), X.T @ np.concatenate(targets)
    )


def transform(x, h):
    if np.ndim(h) == 0:
        return x[:, -h - 1]
    return x[:, 1] - np.correlate(x[:, 0], h, mode="same")


def long_score(y, refs, h, start=START, stop=STOP):
    x = transform(y, h)[start - PRE : stop + POST - 1]
    width = PRE + POST
    assert len(x) == width + stop - start - 1
    cum = np.r_[0.0, np.cumsum(x * x)]
    den = np.sqrt(np.maximum(1e-22, cum[width:] - cum[:-width]))
    scores = []
    for r in refs:
        t = transform(r, h)[ANCHOR - PRE : ANCHOR + POST]
        z = correlate(x, t, method="fft", mode="valid") / den / np.linalg.norm(t)
        scores.append(z)
    scores = np.array(scores)
    assert np.max(abs(scores)) <= 1 + 1e-7
    return scores.argmax(axis=1) + start, scores.max(axis=1)


def strongest(y, source=None):
    if source is None:
        z = abs(y).sum(axis=1)
    else:
        z = abs(y[:, source])
    return START + np.argmax(z[START:STOP])


def peaks(y, k=None, source=None, period=PERIOD):
    if k is None:
        k = strongest(y, source)
    z = abs(y).sum(axis=1) if source is None else abs(y[:, source])
    where = [k]
    for j in range(1, 5):
        lo = k + round(j * MS * period) - 30
        where.append(lo + np.argmax(z[lo : lo + 61]))
    return np.array(where)


def trace(y, ref, k=None, source=None, detail=False, period=PERIOD):
    points = peaks(y, k, source, period)
    meters = np.array([estimates(y, t) for t in points])
    gaps = np.diff(points) / MS
    keep = (abs(gaps - period) <= 0.15 + 1e-10).all()
    good = (
        (np.max(abs(meters[:, :2] - ref), axis=1) <= 5)
        & (meters[:, 2] >= 0.7)
        & (meters[:, 3] == 0)
    )
    if detail:
        print(
            "  gap ms",
            gaps.round(4),
            "max err us",
            round(np.max(abs(meters[:, :2] - ref)), 4),
            "n direction",
            sum(good),
            "pass",
            bool(keep and all(good)),
        )
        for p, row in zip(points, meters):
            print("  ", round((p - ANCHOR) / MS, 5), *np.round([*abs(y[p]), *row], 5))
    return np.array([keep, all(good), keep and all(good)], bool)


def target(data):
    w, o = data.cs[137], data.cs[136]
    u, centers = segments(data, w)
    refs = snippets(data, o)[0][:2]
    base = np.median([estimates(r, ANCHOR)[:2] for r in refs], axis=0)
    offset = ANCHOR + data.index(w, o.start) - centers[3]
    return u, offset + CANDIDATE, offset, refs, base


def scores(data):
    u, k, off, refs, base = target(data)
    print(
        "relative to 136, relative to loud 4 in ms",
        round((k - off) / MS, 5),
        round((k - ANCHOR) / MS, 5),
    )
    pred = leave_one(u, alignment(u), 3)
    y = u[3] - pred
    h = transfer(u, 3, 8)
    q = projection(u[3], refs, h)
    print("short follow-up. time, explained, raw and residual delay, spatial ±.35ms")
    for a in [off + round(0.29415 * FS), *peaks(y)]:
        print(
            round((a - off) / MS, 5),
            round(fraction(u[3], pred, a)[-1], 5),
            estimates(u[3], a)[:2].round(4),
            estimates(y, a)[:2].round(4),
            q[:, a - 42 : a + 43].max(axis=1).round(5),
        )
    print("geometry L+R, L only time selection, R only time selection")
    for label, v in [
        ("residual", y),
        ("raw filtered", u[3]),
        ("previous only", u[3] - predict(u[3], u[:3])),
    ]:
        print(label)
        print(
            "  selected first peak, ms relative to 136",
            round((strongest(v) - off) / MS, 5),
        )
        trace(v, base, detail=True)
        for channel in [0, 1]:
            z = peaks(v, source=channel)
            print(
                "  single selector",
                channel,
                "relative positions",
                np.round((z - off) / MS, 5),
                "other abs level",
                np.round(abs(v[z, 1 - channel]), 5),
                "gaps direction both",
                trace(v, base, source=channel).astype(int),
            )
    print("on earlier templates. normalized similarity to the other earlier click")
    for i, r in enumerate(refs):
        print(
            i,
            trace(r, base, ANCHOR).astype(int),
            long_score(r, [refs[1 - i]], h, ANCHOR - 42, ANCHOR + 43)[1].round(5),
        )
    for label, seg in [("137", u), ("controls", None)]:
        signals = []
        nextcall = 0
        windows = [data.cs[137]] if seg is not None else list(eligible(data))
        for c in windows:
            s = seg if seg is not None else segments(data, c)[0]
            up = alignment(s)
            for i, x in enumerate(s):
                if i + 1 < len(s) and c.gaps[i] < 0.049:
                    nextcall += 1
                diff = x - leave_one(s, up, i)
                signals.append((data.st.stage(c.tag, c.start), s, i, trace(diff, base)))
        phases = np.array([t[0] for t in signals])
        print(label, "windows, following mark <49 ms", len(signals), nextcall)
        for phase in ["all"] + sorted(set(phases)):
            use = np.ones(len(signals), bool) if phase == "all" else phases == phase
            print(
                "  series",
                phase,
                sum(use),
                "timing, direction, both",
                np.array([t[-1] for t in signals])[use].sum(axis=0),
            )
        for n in [8, 4, 16, -1, -2]:
            loc, cc = long_score(u[3], refs, transfer(u, 3, n))
            tests = np.stack(
                [long_score(v[i], refs, transfer(v, i, n))[1] for _, v, i, _ in signals]
            )
            print(
                "  half width (-1 L, -2 R)",
                n,
                "target ms, maxima",
                ((loc - off) / MS).round(5),
                cc.round(5),
            )
            if seg is not None:
                print(
                    "   other four largest", np.delete(tests, 3, 0).max(axis=0).round(5)
                )
            else:
                for phase in (
                    ["all", "descent", "ascent", "surface"]
                    if n == 8
                    else ["all", "descent"]
                ):
                    arr = tests if phase == "all" else tests[phases == phase]
                    print(
                        "  ",
                        phase,
                        len(arr),
                        "p95, equal or higher",
                        np.percentile(arr, 95, axis=0).round(5),
                        (arr >= cc).sum(axis=0),
                    )


if __name__ == "__main__":
    scores(Audio(Path(sys.argv[1])))
