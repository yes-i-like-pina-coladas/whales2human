"""Offline tests on a union of marked times. No click memberships used in split()."""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy.signal import butter, sosfiltfilt
from scipy.spatial.distance import cdist

FS = 120000
EDGE = 480
BAND = butter(4, [2000, 45000], btype="bandpass", fs=FS, output="sos")
EPS = 1e-14


def filtered(x):
    return sosfiltfilt(BAND, x, axis=0)


def extract(x, y, i):
    """Fixed 8 ms patch around a supplied mark, without a train label."""
    if i - EDGE < 0 or i + EDGE >= len(y):
        raise ValueError("outside crop")
    return x[i - EDGE : i + EDGE], y[i - EDGE : i + EDGE]


@dataclass
class Pulses:
    valid: np.ndarray
    reasons: list
    # shape per click, leading transient on both hydrophones
    wave: np.ndarray
    power: np.ndarray
    amp: np.ndarray
    delay: np.ndarray
    peak: np.ndarray

    def select(self, mask):
        return Pulses(
            self.valid[mask],
            [k for k, m in zip(self.reasons, mask) if m],
            self.wave[mask],
            self.power[mask],
            self.amp[mask],
            self.delay[mask],
            self.peak[mask],
        )


def combine(ps):
    return Pulses(
        np.concatenate([v.valid for v in ps]),
        sum((v.reasons for v in ps), []),
        *[
            np.concatenate([getattr(v, attr) for v in ps])
            for attr in ("wave", "power", "amp", "delay", "peak")
        ],
    )


def delay_scores(x):
    """Windowed correlation and band-limited soft PHAT. Return signed lag in us."""
    n = len(x)
    w = 192
    a = x[:, 24:216] * np.hanning(w)[None, :, None]
    F = np.fft.rfft(a, 512, axis=1)
    cross = F[:, :, 0].conj() * F[:, :, 1]
    scale = np.sqrt(np.prod(np.sum(a * a, axis=1), axis=1))
    # Limit whitening to the good part of the spectrum. Use short delay search.
    f = np.fft.rfftfreq(512, 1 / FS)
    band = (f >= 4000) & (f <= 36000)
    soft = cross / (abs(cross) + 0.03 * abs(cross).max(axis=1, keepdims=True) + EPS)
    soft[:, ~band] = 0
    q = 16
    maxlag = round(40e-6 * FS * q)
    lags = np.arange(-maxlag, maxlag + 1)
    block = np.stack((cross, soft), axis=1)
    cc = np.fft.irfft(block, n=512 * q, axis=2)[:, :, lags] * q
    m = np.argmax(cc, axis=2)
    u = lags[m] / q * 1e6 / FS
    quality = cc[np.arange(n), 0, m[:, 0]] / np.maximum(EPS, scale)
    return u, quality, np.any((m == 0) | (m == 2 * maxlag), axis=1)


def measure(patches, radius=240):
    """Extract normalized two-channel shape, level and validity for each mark."""
    x, y = map(np.asarray, zip(*patches))
    assert 1 <= radius <= 240
    p = (
        EDGE
        - radius
        + np.argmax(abs(y[:, EDGE - radius : EDGE + radius + 1]).sum(axis=2), axis=1)
    )
    take = p[:, None] + np.arange(-120, 120)
    which = np.arange(len(p))[:, None]
    z = y[which, take]
    raw = x[which, take]
    envelope = abs(z[:, 117:124, :]).max(axis=1)
    amp = 20 * np.log10(np.maximum(EPS, np.max(abs(z), axis=(1, 2))))
    # Estimate local noise away from the peak. No comparison to an assigned source.
    flank = np.concatenate((y[:, :200], y[:, -200:]), axis=1)
    floor = np.median(abs(flank), axis=1)
    u, quality, edge = delay_scores(z)
    errors = {
        "clip": abs(raw[:, 60:181]).max(axis=(1, 2)) >= 0.999,
        "weak": np.any(envelope <= 10 * floor, axis=1),
        "edge": edge,
        "corr": quality < 0.70,
    }
    reasons = [
        "+".join(k for k, m in errors.items() if m[i]) or "ok" for i in range(len(p))
    ]
    # A click's absolute peak and its ordinal position are not waveform features.
    win = z * np.hanning(z.shape[1])[None, :, None]
    norm = win / np.sqrt(np.sum(win**2, axis=1, keepdims=True) + EPS)
    wave = norm.transpose(0, 2, 1)
    spec = abs(np.fft.rfft(wave, n=256, axis=2)[:, :, 4:100])
    bands = np.sqrt(np.sum(spec.reshape(len(p), 2, 16, 6) ** 2, axis=3))
    bands = bands / (np.linalg.norm(bands, axis=2, keepdims=True) + EPS)
    return Pulses(np.array(reasons) == "ok", reasons, wave, bands, amp, u, p - EDGE)


def similarity(a, b, nch=2):
    """Amplitude-invariant signed correlation, maximizing ±0.15 ms, plus band shape."""
    scores = []
    # Linear correlation over the tapered transient. Normalize before shifting.
    for ch in range(nch):
        x = a.wave[:, ch, :]
        y = b.wave[:, ch, :]
        A = np.fft.rfft(x, 512, axis=1)
        B = np.fft.rfft(y, 512, axis=1)
        raw = np.fft.irfft(A[:, None, :].conj() * B[None, :, :], n=512, axis=2)
        best = np.maximum(raw[:, :, :19].max(axis=2), raw[:, :, -18:].max(axis=2))
        band = a.power[:, ch, :] @ b.power[:, ch, :].T
        scores.append(0.75 * best + 0.25 * band)
    return np.mean(scores, axis=0)


@lru_cache(maxsize=32)
def masks(n):
    """Enumerate all unlabeled partitions, at least three marks per source."""
    k = np.arange(1 << (n - 1), dtype=np.int32)
    rows = ((k[:, None] >> np.arange(n)) & 1).astype(float)
    rows = rows[(rows.sum(axis=1) >= 3) & (rows.sum(axis=1) <= n - 3)]
    N = rows.sum(axis=1)
    return (rows - N[:, None] / n) / np.sqrt((N * (n - N) / n)[:, None])


def group_key(mask):
    if mask is None:
        return None
    a = np.asarray(mask, dtype=bool)
    return tuple((a != a[0]).astype(int))


def delay_ok(d, m):
    delta = np.median(d[m], axis=0) - np.median(d[~m], axis=0)
    return bool(np.all(delta > 4) or np.all(delta < -4))


def split(p, t):
    """A: maximize between-group contrast, compare to smooth one-path change."""
    n = len(t)
    if n < 6 or n > 16 or not np.all(p.valid):
        return None, "unmeasured", 0.0
    # Softly downweight a single unreliable arrival-time estimate.
    shape = similarity(p, p)
    sep = cdist(p.delay, p.delay, "sqeuclidean")
    kernel = 0.50 * shape + 0.50 * np.exp(-sep / (2 * 2 * 6**2))
    basis = masks(n)
    gain = np.sum((basis @ kernel) * basis, axis=1)
    best = np.argmax(gain)
    hit = basis[best] > 0
    # A smoothly changing feature can split at an arbitrary point. Require
    # time overlap and more variation explained than a continuous linear trend.
    z = t - np.mean(t)
    ramp = z @ kernel @ z / max(EPS, z @ z)
    excess = gain[best] - ramp
    if not delay_ok(p.delay, hit):
        reason = "direction"
    elif np.count_nonzero(hit[:-1] != hit[1:]) < 2:
        reason = "sequential"
    elif excess <= 0:
        reason = "trend"
    else:
        reason = "pass"
    return hit, reason, float(excess)


def continuation(p, refs, nch=1):
    """B: choose a reference class per mark. No group sizes imposed.

    Each reference call contributes the mean of its two closest clicks.
    Use the best matching reference call per class. Baseline uses its median level.
    """
    if any(not any(r == role for r, q in refs) for role in [False, True]):
        return None, None
    ref = combine([q for r, q in refs])
    sim = similarity(p, ref, nch)
    scores = [[], []]
    levels = [[], []]
    start = 0
    for role, q in refs:
        n = len(q.amp)
        scores[int(role)].append(
            np.sort(sim[:, start : start + n], axis=1)[:, -2:].mean(axis=1)
        )
        levels[int(role)].append(abs(p.amp - np.median(q.amp)))
        start += n
    shape = np.max(scores[1], axis=0) > np.max(scores[0], axis=0)
    level = np.min(levels[1], axis=0) < np.min(levels[0], axis=0)
    return shape, level


def plausible_copy(t, err=0.002, drift=0.0125, left=0.002, right=0.150, free=2):
    """Check all disjoint order-preserving copies with linear change of lag.

    At each match, admissible intercepts are a band depending on slope.
    Requiring every lower edge below every upper edge leaves a slope interval.
    For overlapping time orders, monotonic arrival implies an ordered match.
    """
    times = np.sort(np.asarray(t)) - min(t)
    n = len(t)
    need = max(3, (n - free + 1) // 2)
    if n < 2 * need:
        return False

    def walk(avail, lo, hi, edges, last):
        if len(edges) - 1 == need:
            return True
        if not avail or len(edges) - 1 + len(avail) // 2 < need:
            return False
        i = avail[0]
        if walk(avail[1:], lo, hi, edges, last):
            return True
        x = times[i]
        for k, j in enumerate(avail[1:], 1):
            if j <= last:
                continue
            lag = times[j] - x
            lower, upper = lag - err, lag + err
            low_bound, h = lo, hi
            for prev, a, b in edges:
                dx = x - prev
                if dx > 0:
                    low_bound = max(low_bound, (lower - b) / dx)
                    h = min(h, (upper - a) / dx)
                elif lower > b or upper < a:
                    low_bound, h = 1, -1
                if low_bound > h + 1e-12:
                    break
            if low_bound <= h + 1e-12 and walk(
                avail[1:k] + avail[k + 1 :],
                low_bound,
                h,
                edges + [(x, lower, upper)],
                j,
            ):
                return True
        return False

    return walk(tuple(range(n)), -drift, drift, [(0.0, left, right)], -1)


def assess(p, t, refs):
    A, reason, excess = split(p, t)
    B, L = continuation(p, refs)
    copy = plausible_copy(t) if 6 <= len(t) <= 16 else None
    ka, kb, kl = map(group_key, (A, B, L))
    result = ka if reason == "pass" and ka == kb and not copy else None
    return dict(
        A=ka, B=kb, L=kl, reason=reason, excess=excess, copy=copy, strict=result
    )
