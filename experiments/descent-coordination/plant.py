"""Calibration of assignment conditional on a supplied union of click marks.

Deterministic controls built on the isolated audio in one day's stereo block.
Two-source truth here means two different input clips, not known animal IDs.
"""

from pathlib import Path
import sys
import numpy as np
from scipy.ndimage import shift, gaussian_filter1d
from scipy.stats import binomtest
from acoustics import FS, measure, filtered, assess, group_key, delay_ok
from field import Audio


def anchors(data):
    """Eligible nominally separate calls. Omit sampled calls from references."""
    good = [j for j in data.refs if data.solo[j].n == len(data.refs[j].valid)]
    pairs = []
    for j in good:
        a = data.solo[j]
        if a.n < 5 or not a.wearer:
            continue
        for k in good:
            b = data.solo[k]
            if b.wearer or a.rec != b.rec or abs(a.start - b.start) > 30:
                continue
            refs = data.references(a.rec, a.start, (j, k))
            if len(set(r for r, q in refs)) < 2:
                continue
            gap = np.median(data.refs[j].delay[:5], axis=0) - np.median(
                data.refs[k].delay[:3], axis=0
            )
            clear = np.all(gap >= 8) or np.all(gap <= -8)
            pairs.append((j, k, bool(clear)))
    return pairs


def timetable(rng, offset=0.149):
    while True:
        t1 = np.r_[0, np.cumsum(rng.uniform(0.09, 0.26, 4))]
        t2 = np.r_[0, np.cumsum(rng.uniform(0.12, 0.32, 2))] + rng.uniform(
            -offset, offset
        )
        times = np.r_[t1, t2]
        order = np.argsort(times)
        if min(np.diff(times[order])) > 0.006:
            return times[order], np.array([1] * 5 + [0] * 3)[order]


def simulate(data, seed, n, extra=None):
    rng = np.random.default_rng(seed)
    library = anchors(data)
    if not library:
        raise ValueError("No control templates")
    print(
        "Donor pairs",
        len(library),
        "clear",
        sum(q for a, b, q in library),
        "distinct inputs",
        len(set(x for a, b, c in library for x in [a, b])),
    )
    for rec in sorted({data.solo[a].rec for a, b, q in library}):
        rows = [(a, b, q) for a, b, q in library if data.solo[a].rec == rec]
        print(" ", rec, len(rows), "clear", sum(q for a, b, q in rows))
    for k in range(n):
        j, h, clear = library[rng.integers(len(library))]
        a = data.solo[j]
        phase = data.st.stage(a.tag, a.start)
        refs = data.references(a.rec, a.start, (j, h))
        times, g = timetable(rng)
        base = np.stack(
            [data.raw[j][i] for i in range(5)] + [data.raw[h][i] for i in range(3)]
        )
        mixed = np.empty_like(base)
        mixed[g == 1] = base[:5]
        mixed[g == 0] = base[5:]
        # Select one donor only. Permit a smooth 12 us change across eight clicks.
        source = data.raw[j] if k % 2 == 0 else data.raw[h]
        single = np.stack([source[i % len(source)] for i in range(8)])
        slope = rng.uniform(-12, 12)
        for i in range(len(single)):
            single[i, :, 1] = shift(single[i, :, 1], slope * i / 7 * FS * 1e-6, order=3)
        # 4 direct marks and four spectral/angle variants of those same marks.
        echo_time = np.r_[0, np.cumsum(rng.uniform(0.15, 0.26, 3))]
        branch = (
            echo_time
            + rng.uniform(0.028, 0.110)
            + rng.uniform(-0.011, 0.011) * echo_time
        )
        shifts = rng.uniform(-18, 18) * 1e-6 * FS
        gain = rng.uniform(0.17, 0.8)
        echo = np.empty_like(single)
        for i in range(4):
            pulse = source[i % len(source)]
            echo[2 * i] = pulse
            copy = -gain * gaussian_filter1d(pulse, rng.uniform(0.3, 1.3), axis=0)
            copy[:, 1] = shift(copy[:, 1], shifts, order=3)
            echo[2 * i + 1] = copy
        et = np.column_stack((echo_time, branch)).ravel()
        pick = np.delete(np.arange(8), rng.integers(8))
        for mode, scene, marks, gold in [
            ("two", mixed, times, g),
            ("single", single, times, None),
            ("echo", echo, et, None),
            ("partial", echo[pick], et[pick], None),
        ]:
            # Synchronized, separately marked transients. The 8 ms patches do not
            # model a continuous detector or unmarked overlapping coda tails.
            for level in ("native", "equal"):
                nt = len(marks)
                raw = scene.copy()
                peak = abs(raw).max(axis=(1, 2))
                if level == "equal":
                    raw *= np.median(peak) / peak[:, None, None]
                raw *= rng.uniform(0.82, 1.18, nt)[:, None, None]
                # Known local background from the recording plus synthetic noise.
                noise = data.floor[j]
                q = np.sqrt(np.mean(noise**2))
                bg = np.stack(
                    [np.roll(noise, rng.integers(len(noise)), axis=0) for _ in marks]
                )
                bg = bg / max(q, 1e-12) + rng.normal(size=bg.shape)
                snr = rng.uniform(29, 43)
                raw += (
                    bg
                    * (abs(raw).max(axis=(1, 2)) * 10 ** (-snr / 20))[:, None, None]
                    / np.sqrt(2)
                )
                raw *= min(1, 0.95 / abs(raw).max())
                # perturb the approximate annotation, not the underlying waveform
                jitter = rng.uniform(-0.0006, 0.0006, nt)
                x = np.stack(
                    [np.roll(x, -round(u * FS), axis=0) for x, u in zip(raw, jitter)]
                )
                y = filtered(x.reshape(-1, 2)).reshape(x.shape)
                p = measure(list(zip(x, y)))
                out = assess(p, marks + jitter, refs)
                goal = group_key(gold)
                orient = False
                if out["A"] is not None:
                    orient = delay_ok(p.delay, np.array(out["A"], bool))
                yield dict(
                    scene=mode,
                    level=level,
                    clear=clear,
                    stage=phase,
                    rec=a.rec,
                    j=j,
                    h=h,
                    valid=bool(np.all(p.valid)),
                    orientation=orient,
                    Apass=out["reason"] == "pass",
                    copy=bool(out["copy"]),
                    A=out["A"] == goal and goal is not None,
                    B=out["B"] == goal and goal is not None,
                    L=out["L"] == goal and goal is not None,
                    strict=out["strict"] is not None,
                    correct=goal is not None and goal == out["strict"],
                    **(extra(p, marks + jitter, out, goal) if extra else {}),
                )


def report(rows):
    print(
        "scope family gain N measured A-exact B-exact level-exact A-pass copy accepted correct"
    )
    for mode in ("two", "single", "echo", "partial"):
        for level in ("native", "equal"):
            sub = [r for r in rows if r["scene"] == mode and r["level"] == level]
            groups = [("all", sub)]
            if mode == "two":
                groups += [("clear", [r for r in sub if r["clear"]])]
            groups += [
                (p, [r for r in sub if r["stage"] == p])
                for p in ("descent", "ascent", "surface")
            ]
            for label, x in groups:
                if x:
                    print(
                        label,
                        mode,
                        level,
                        len(x),
                        *(
                            sum(int(r[key]) for r in x)
                            for key in [
                                "valid",
                                "A",
                                "B",
                                "L",
                                "Apass",
                                "copy",
                                "strict",
                                "correct",
                            ]
                        ),
                    )
            test = [r for r in sub if mode != "two" or r["clear"]]
            if not test:
                print("gate unavailable")
                continue
            key = "correct" if mode == "two" else "strict"
            k = sum(r[key] for r in test)
            n = len(test)
            interval = binomtest(k, n).proportion_ci()
            print(
                "gate",
                k,
                n,
                round(k / n, 4),
                "conditional MC 95%",
                round(interval.low, 4),
                round(interval.high, 4),
                "pass"
                if (k / n >= 0.8 if mode == "two" else k / n <= 0.05)
                else "miss",
            )
            print(
                "  by recording",
                [
                    (
                        rec,
                        sum(r[key] for r in test if r["rec"] == rec),
                        sum(r["rec"] == rec for r in test),
                    )
                    for rec in sorted(set(r["rec"] for r in test))
                ],
            )


if __name__ == "__main__":
    data = Audio(Path(sys.argv[1]))
    report(list(simulate(data, 260312, 600)))
