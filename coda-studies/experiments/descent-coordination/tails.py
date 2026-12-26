"""Held-out prediction of a loud click's tail and a second channel."""

import sys
from pathlib import Path
import numpy as np
from scipy.signal import resample_poly
from numpy.lib.stride_tricks import sliding_window_view
from field import Audio
from acoustics import FS

ANCHOR = 360
WIDTH = 48
SEARCH = 42
ARMS = ["none", "native", "-24", "-30", "-36"]
EPS = 1e-14


def l2(x):
    return float(np.sqrt(np.sum(x * x)))


def peak(y, at, bound=240):
    return at - bound + np.argmax(abs(y[at - bound : at + bound + 1]).sum(axis=1))


def snippets(data, c):
    _, y = data.read(c)
    pos = np.array([data.index(c, t) for t in c.t])
    centers = np.array([peak(y, i) for i in pos])
    return np.stack([y[i - ANCHOR : i + 17 * 120] for i in centers]), pos, centers


def alignment(segments):
    return [resample_poly(x, 8, 1, axis=0) for x in segments]


def leave_one(segments, up, j):
    """Estimate shift and gain from the leading impulse only."""
    a = np.arange(ANCHOR - 48, ANCHOR + 96)
    u = segments[j, a].ravel()
    shifts = np.arange(-144, 145)
    idx = 8 * a[None, :] + shifts[:, None]
    preds = []
    for i, oversampled in enumerate(up):
        if i == j:
            continue
        v = oversampled[idx].reshape(len(shifts), -1)
        dot = v @ u
        scale = np.sum(v * v, axis=1)
        k = np.argmax(dot / np.sqrt(scale + EPS))
        index = 8 * np.arange(len(segments[j])) + shifts[k]
        preds.append(
            dot[k] / (scale[k] + EPS) * oversampled[index.clip(0, len(oversampled) - 1)]
        )
    return np.mean(preds, axis=0)


def tap_matrix(x):
    return sliding_window_view(np.pad(x[:, 0], 8), 17)


def spatial_model(segments, j):
    x = np.concatenate(
        [q[ANCHOR - 48 : ANCHOR + 780] for i, q in enumerate(segments) if i != j]
    )
    # Make the rows for each segment separately to avoid fitting across joins.
    a = np.vstack(
        [
            tap_matrix(q)[ANCHOR - 48 : ANCHOR + 780]
            for i, q in enumerate(segments)
            if i != j
        ]
    )
    H = a.T @ a
    return np.linalg.solve(H + np.eye(17) * 0.001 * np.mean(np.diag(H)), a.T @ x[:, 1])


def spatial(x, h):
    return (x[:, 1] - tap_matrix(x) @ h)[:, None]


def project(x, center, templates):
    """Best positive signed scalar projection onto a unit-norm template."""
    scores = []
    for y in templates:
        section = x[center - WIDTH - SEARCH : center + WIDTH + SEARCH]
        windows = sliding_window_view(section, len(y), axis=0).transpose(0, 2, 1)
        scores.append((windows.reshape(len(windows), -1) @ y.ravel()) / max(EPS, l2(y)))
    return np.max(scores, axis=1)


def channels(x, pred, h, center, templates):
    z = [y[ANCHOR - WIDTH : ANCHOR + WIDTH] for y in templates]
    spatial_templates = [
        spatial(y, h)[ANCHOR - WIDTH : ANCHOR + WIDTH] for y in templates
    ]
    return np.stack(
        [
            project(x, center, z),
            project(x - pred, center, z),
            project(spatial(x, h), center, spatial_templates),
        ],
        axis=-1,
    )


def heldout(data, c, templates, lag, plants=False):
    """One unseen tail per loud click. Predictors do not see its target window."""
    seg, pos, centers = snippets(data, c)
    up = alignment(seg)
    for j, x in enumerate(seg):
        center = ANCHOR + lag
        pred = leave_one(seg, up, j)
        h = spatial_model(seg, j)
        u = slice(center - 60, center + 60)
        diff = (x - pred)[u]
        corr = np.sum(pred[u] * x[u]) / (l2(x[u]) * l2(pred[u]) + EPS)
        base = channels(x, pred, h, center, templates)
        scores = [base]
        if plants:
            for level in ARMS[1:]:
                # Plant each waveform and score with the other one.
                values = []
                for k, template in enumerate(templates):
                    signal = template[ANCHOR - 144 : ANCHOR + 144]
                    gain = (
                        1.0
                        if level == "native"
                        else 10 ** (int(level) / 20) / np.max(abs(signal))
                    )
                    z = x.copy()
                    z[center - 144 : center + 144] += gain * signal
                    values.append(channels(z, pred, h, center, [templates[1 - k]])[0])
                scores.append(np.stack(values))
        # Base rows are indexed by target template for comparison with the other.
        yield dict(
            j=j,
            energy=l2(diff) ** 2 / (l2(x[u]) ** 2 + EPS),
            corr=corr,
            peakshift=(peak(x, center, SEARCH) - center) * 1e6 / FS,
            level=20 * np.log10(abs(x[u]).max() + EPS),
            ratio=20 * np.log10((abs(x[u]).max() + EPS) / (abs(x[ANCHOR]).max() + EPS)),
            scores=np.array(scores),
            wave=x,
            pred=pred,
            h=h,
        )


def describe(data):
    allcases = list(data.candidates())
    print("S07 pairs. All nonwearer marks up to 16 ms after a wearer mark")
    for w, o in allcases:
        clashes = [
            (i + 1, j + 1, round(1000 * (b - a), 3))
            for i, a in enumerate(w.t)
            for j, b in enumerate(o.t)
            if 0 < b - a <= 0.016
        ]
        if clashes:
            print(w.line, o.line, "(wear click, other click, ms)", clashes)
    for w, o in allcases:
        if w.line not in [72, 137, 143]:
            continue
        print("down", w.line, o.line)
        seg, marks, centers = snippets(data, w)
        others, omark, ocenter = snippets(data, o)
        print("  shift of loud peaks us", ((centers - marks) * 1e6 / FS).round())
        print("  shift of weak peaks us", ((ocenter - omark) * 1e6 / FS).round())
        # Weak labels may be placed on different members of a pulse series.
        print(
            "  weak peaks in ±0.35 ms relative to ±2 ms dB",
            np.round(
                [
                    20
                    * np.log10(
                        abs(y[ANCHOR + k - 42 : ANCHOR + k + 43]).sum(axis=1).max()
                        / abs(y[ANCHOR]).sum()
                    )
                    for y, k in zip(others, omark - ocenter)
                ],
                1,
            ),
        )
        print("  relative dB near multiples 1-5 of median wearer IPI (±0.35 ms)")
        for x in seg:
            radii = np.rint(np.arange(1, 6) * np.median(w.ipi) * 120).astype(int)
            print(
                "  ",
                np.round(
                    [
                        20
                        * np.log10(
                            abs(x[ANCHOR + r - 42 : ANCHOR + r + 43]).max()
                            / abs(x[ANCHOR]).max()
                        )
                        for r in radii
                    ],
                    1,
                ),
            )


def report(root):
    data = Audio(root)
    describe(data)
    w, o = data.cs[137], data.cs[136]
    refs = snippets(data, o)[0][:2]
    loud = snippets(data, w)
    target = 3
    lag = data.index(w, o.t[2]) - loud[2][target]
    print(
        "target fourth loud click. samples after measured peak",
        lag,
        "ms",
        round(lag * 1000 / FS, 4),
    )
    print("held out, peak shift us, dB, relative dB, corr, residual energy fraction")
    print("projection on each weak pulse [raw, waveform residual, spatial residual]")
    table = list(heldout(data, w, refs, lag, True))
    for row in table:
        print(
            row["j"] + 1,
            *np.round(
                [row[k] for k in ["peakshift", "level", "ratio", "corr", "energy"]], 4
            ),
            row["scores"][0].round(5).tolist(),
        )
    print("controls (template transfer, none vs native, -24, -30, -36 dBFS)")
    controls = []
    for k, c in data.solo.items():
        if not (
            c.wearer
            and c.n == 5
            and k in data.refs
            and len(data.refs[k].valid) == c.n
            and min(c.gaps) > 0.03
        ):
            continue
        phase = data.st.stage(c.tag, c.start)
        for row in heldout(data, c, refs, lag, True):
            controls.append((k, phase, row["scores"]))
    target_scores = table[target]["scores"][0]
    baseline = np.stack([z for k, ph, z in controls])[:, 0].reshape(-1, 3)
    print(
        "reference 95% across isolated cases (pooled single templates)",
        np.percentile(baseline, 95, axis=0).round(5),
    )
    print(
        "percentile each template",
        np.mean(baseline[:, None, :] <= target_scores[None, :, :], axis=0).round(4),
    )
    print(
        "max-over-templates percentile against control maxima",
        (np.max(baseline.reshape(-1, 2, 3), axis=1) <= target_scores.max(axis=0))
        .mean(axis=0)
        .round(4),
    )
    cutoff = np.percentile(baseline, 95, axis=0)
    for phase in ["all"] + sorted(set(ph for k, ph, z in controls)) + ["same-coda"]:
        if phase == "same-coda":
            scores = [r["scores"] for r in table if r["j"] != target]
        else:
            scores = [z for k, ph, z in controls if phase == "all" or ph == phase]
        print(phase, len(scores), "loud clicks, two templates each")
        arr = np.array(scores)
        for i, name in enumerate(ARMS):
            print(
                name,
                "of",
                2 * len(scores),
                "above threshold",
                np.sum(arr[:, i] > cutoff, axis=(0, 1)),
            )
    return target_scores, cutoff


if __name__ == "__main__":
    report(Path(sys.argv[1]))
