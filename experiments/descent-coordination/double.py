"""A different-channel test of waveform pairing on the two faint S04 sequences."""

from pathlib import Path
import importlib.util
import itertools
import sys
import numpy as np
from scipy.signal import butter, sosfiltfilt
from scipy.signal.windows import tukey
from scipy.fft import rfft, irfft, next_fast_len
import soundfile as sf
from inputs import entries
from records import verify, PARENT

FS = 60000
NAMES = ["sw140a_Coda_15.flac", "sw140b_Coda_19.flac"]
TRACKS = [(0, 3, 46), (13, 16, 50)]
PIN = "c3382b65a69363acd74ac2813b3f96dbbbb11f895b40df38b62002a71ad8680d"


def matching(u, v):
    """Longest ordered link list. Ties are broken by earliest endpoints back to front."""
    found = []
    for i, x in enumerate(u):
        for j, y in enumerate(v):
            lag = y - x
            if (
                u[0, 0] <= y[0] <= u[-1, 0]
                and (0.0005 <= lag).all()
                and (lag <= 0.3).all()
            ):
                ok = [
                    path
                    for a, b, old, path in found
                    if a < i
                    and b < j
                    and max(abs(lag - old)) <= 0.001 + 0.01 * (x[0] - u[a, 0])
                ]
                best = max(ok, key=len, default=[])
                found.append((i, j, lag, best + [(i, j)]))
    return max((z[-1] for z in found), key=len, default=[])


def inputs(folder, audit=None):
    # Reuse the pinned detector from this repository. No code from open PRs.
    tag = PARENT / "two_tag_labels.py"
    verify(tag, PIN)
    spec = importlib.util.spec_from_file_location("paired_tags", tag)
    reader = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(reader)
    files = [folder / "S04" / f for f in NAMES]
    inventory = {
        Path(z["path"]).name: z["sha256"]
        for z in entries()
        if z["path"].startswith("S04/")
    }
    for f in files:
        verify(f, inventory[f.name])
    tags = [reader.clicks_of(f) for f in files]
    acc, original = reader.match(*tags, 1.190)
    trains, dropped = reader.echo_screen(acc, original, *tags)
    print(
        "earlier work reproduced. detections, accepted, dropped, retained",
        *[len(c["onset"]) for c in tags],
        len(acc),
        dropped,
        len(trains),
    )
    assert len(acc) == 921
    waves = []
    for f in files:
        x, hz = sf.read(f)
        assert x.ndim == 1 and hz == FS
        waves.append(
            sosfiltfilt(
                butter(4, [3000, 20000], btype="bandpass", fs=FS, output="sos"), x
            )
        )
    indices = np.array([row[:2] for row in acc])
    streams = []
    for j, k, n in TRACKS:

        def collect(h, key):
            ids = indices[trains[h]]
            return np.stack([tags[i][key][ids[:, i]] for i in [0, 1]], axis=1)

        u, v = [collect(h, "onset") for h in (j, k)]
        path = matching(u, v)
        if audit is not None:
            audit.append((u, v, path, tags))
        print("tracks", j, k, "events and links", len(u), len(v), len(path))
        assert len(path) == n
        a, b = np.array(path).T
        paired = {
            key: np.stack([collect(j, key)[a], collect(k, key)[b]], axis=1)
            for key in ["onset", "peak", "clip"]
        }
        early = paired["onset"][:, 0]
        lag = paired["onset"][:, 1] - early
        print(
            "  earlier delta A median max",
            np.round([np.median(np.diff(early[:, 0])), max(np.diff(early[:, 0]))], 5),
            "lag ranges ms A B",
            np.round([lag.min(axis=0) * 1e3, lag.max(axis=0) * 1e3], 4),
        )
        streams.append(paired)
    return waves, streams


def norm(x):
    return x / np.maximum(np.linalg.norm(x, axis=-1, keepdims=True), 1e-14)


def cut(waves, table, width=12, index="onset"):
    n = int(round(0.001 * FS * width))
    rows = []
    for k, x in enumerate(waves):
        loc = np.rint(table[index][:, :, k] * FS).astype(int)
        idx = loc[:, :, None] + np.arange(-60, n - 60)
        assert idx.min() > 0 and idx.max() < len(x)
        rows.append(norm(x[idx] * tukey(n, 0.1)))
    return np.stack(rows, axis=2)


def ready(table, i, j):
    # Pairs of distinct events vs corresponding possibly shifted later events.
    ok = np.ones(len(i), bool)
    for k, idx in enumerate((i, j)):
        ok &= ~table["clip"][idx, k].any(axis=(1, 2))
    t = np.concatenate([table["onset"][i, 0], table["onset"][j, 1]], axis=1)
    return ok & (np.diff(np.sort(t, axis=1), axis=1) > 0.016).all(axis=(1, 2))


def pairs(table, parity=0, d=0):
    i = np.arange(parity, len(table["onset"]) - 1, 2)[:, None] + np.array([0, 1])
    i = i[((i + d >= 0) & (i + d < len(table["onset"]))).all(axis=1)]
    ok = ready(table, i, i) & ready(table, i, i + d)
    return i[ok]


def corr(x, y, lag, n):
    # Each input is the spectrum of one linear convolution at an FFT size
    # large enough for a linear correlation as well.
    c = irfft(x * y.conj(), n=n)
    vx = irfft(x * x.conj(), n=n)[..., 0]
    vy = irfft(y * y.conj(), n=n)[..., 0]
    z = np.max(abs(c[..., np.arange(-lag, lag + 1)]), axis=-1)
    return z / np.sqrt(np.maximum(vx * vy, 1e-24))


def comparison(x, y, lag=120):
    """Input shape comparison x 2 consecutive events x path(s) x time."""
    n = next_fast_len(x.shape[-1] * 4 - 3, real=True)
    a, b = rfft(x, n=n, axis=-1), rfft(y, n=n, axis=-1)
    left, right = a[:, 0], a[:, 1]
    u, v = b[:, 0], b[:, 1]
    paired = corr(left * v, right * u, lag, n)
    swapped = corr(left * u, right * v, lag, n)
    assert np.max([paired, swapped]) < 1.0000001
    return paired, swapped


def spectral(x):
    p = abs(rfft(x, n=1200)) ** 2
    z = np.log(
        np.maximum(p[..., 60:380].reshape((*p.shape[:-1], 16, 20)).sum(axis=-1), 1e-24)
    )
    z -= z.mean(axis=-1, keepdims=True)
    return z


def cosine(x, y):
    a, b = [norm(v[:, 0] - v[:, 1]) for v in [x, y]]
    return (a * b).sum(axis=-1)


def vote(d):
    return (d > 1e-10).astype(float) + 0.5 * (abs(d) <= 1e-10)


def stats(d):
    if not len(d):
        return "—"
    return np.round([len(d), vote(d).mean(), d.mean(), np.median(d)], 6).tolist()


def evaluate(table, waves, seq):
    out = []
    for width, idx, lag in [
        (12, "onset", 120),
        (12, "peak", 120),
        (6, "onset", 120),
        (14, "onset", 120),
        (3, "onset", 120),
        (12, "onset", 15),
    ]:
        q = cut(waves, table, width, idx)
        i = pairs(table)
        correct, wrong = comparison(q[i, 0], q[i, 1], lag)
        gain = (correct - wrong).mean(axis=1)
        print(
            seq,
            width,
            idx,
            lag,
            "mean corr +/−",
            np.round([correct.mean(), wrong.mean()], 5),
            "pair N accuracy mean median",
            stats(gain),
            "tags",
            *[stats(v) for v in (correct - wrong).T],
        )
        out.append(gain)
    q = cut(waves, table)
    s = spectral(q)
    print(seq, "spectrum", stats(cosine(s[i, 0], s[i, 1]).mean(axis=1)))
    i = pairs(table, 1)
    print(seq, "odd", stats(np.subtract(*comparison(q[i, 0], q[i, 1])).mean(axis=1)))

    def shifted(i, d):
        return np.subtract(*comparison(q[i, 0], q[i + d, 1])).mean(axis=1)

    feasible = []
    for d in [-2, -1, 0, 1, 2]:
        i = pairs(table, d=d)
        print(
            seq,
            "shift",
            d,
            "zero",
            stats(shifted(i, 0)),
            "displaced",
            stats(shifted(i, d)),
        )
        feasible.append({tuple(v) for v in i})
    i = np.asarray(sorted(set.intersection(*feasible)))
    if len(i):
        print(
            seq,
            "all supported",
            len(i),
            "accuracy for −2..2",
            np.round([vote(shifted(i, d)).mean() for d in [-2, -1, 0, 1, 2]], 5),
        )
    for k, name in enumerate(["early", "late"]):
        for d in [-2, 0, 2]:
            i = pairs(table, d=d)
            alt = ready(table, i + d, i + d)
            i = i[alt]
            a, b = comparison(q[i, k, 0], q[i + d, k, 1])
            print(seq, "cross-tag", name, "shift", d, stats(a - b))
    return out[0]


def signcheck(gains):
    chunk = np.concatenate([np.add.reduceat(z, np.arange(0, len(z), 4)) for z in gains])
    signs = np.array(list(itertools.product([-1, 1], repeat=len(chunk))))
    print(
        "block signs",
        len(chunk),
        "one-sided",
        round(np.mean(signs @ chunk >= sum(chunk) - 1e-10), 7),
        "min leave-one-block sum",
        round(chunk.sum() - chunk.max(), 5),
    )


def permutation(rng, q, table):
    i = pairs(table)
    groups = []
    for _ in range(1000):
        j = rng.permutation(len(q))[i]
        g = ready(table, i, j)
        groups.append((i[g], j[g]))
    idx = np.concatenate([g[0] for g in groups])
    alt = np.concatenate([g[1] for g in groups])
    margins = []
    for start in range(0, len(idx), 128):
        r = slice(start, start + 128)
        margins.extend(
            np.subtract(*comparison(q[idx[r], 0], q[alt[r], 1])).mean(axis=1)
        )
    pos = np.r_[0, np.cumsum([len(x) for x, y in groups])]
    scores = [
        vote(np.array(margins[a:b])).mean() for a, b in zip(pos, pos[1:]) if b > a
    ]
    print(
        "permuted late, N and 2.5/mean/97.5 pct",
        len(scores),
        np.round(
            [np.percentile(scores, 2.5), np.mean(scores), np.percentile(scores, 97.5)],
            5,
        ),
    )


def artificial(rng, q, table):
    i = pairs(table)
    for lag, gain in [(27, 0.45), (72, -0.6)]:
        z = q[:, 0].copy()
        z[..., lag:] += gain * q[:, 0, :, :-lag]
        if gain < 0:
            z *= -1
        for snr in [6, 0]:
            for delta in [0, 2]:
                results = []
                for _ in range(20):
                    f = np.tile(i, (5, 1))
                    x = q[f, 0]
                    y = z[(f + delta) % len(z)]
                    y += (
                        norm(rng.normal(size=y.shape))
                        * np.linalg.norm(y, axis=-1, keepdims=True)
                        * 10 ** (-snr / 20)
                    )
                    results.append(
                        vote(np.subtract(*comparison(x, y)).mean(axis=1)).mean()
                    )
                print("plant", lag, snr, delta, "success", round(np.mean(results), 6))


def main(root):
    waves, tables = inputs(root)
    gains = []
    shuffled = np.random.default_rng(190525)
    random = np.random.default_rng(252015)
    for i, table in enumerate(tables):
        q = cut(waves, table)
        artificial(random, q, table)
        gains.append(evaluate(table, waves, i))
        permutation(shuffled, q, table)
    signcheck(gains)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
