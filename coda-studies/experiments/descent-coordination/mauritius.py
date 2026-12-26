"""Independent setting. Compare intact rhythms in one CIAN encounter (S130)."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
import sys
import numpy as np
from geometry import closest, score, TOL, STEP
from records import verify, read_csv, PARENT, HERE

SCENES = {3: (81356, 3, 4), 8: (85452, 8, 9), 4: (81356, 6, 5), 9: (85452, 11, 10)}
HZ = 256000


@dataclass(frozen=True)
class Mark:
    index: int
    scene: int
    b: bool
    t: float
    link: object
    loc: float | None = None


def marks(folder, audio=False):
    root = folder / "S130"
    pins = PARENT / "sparring-raw.sha256"
    verify(pins, "5f294e88fff62668748e271187f5e3410142f0dcf9a928a35cccc89e1c17dec4")
    acoustic = []
    optical = defaultdict(list)
    for line in (HERE / "array.sha256").read_text().splitlines():
        h, f = line.split()
        if not audio and f.endswith(".wav"):
            continue
        verify(root / f, h)
        if f.endswith(".wav"):
            with open(root / f, "rb") as wav:
                from hashlib import sha256

                if (
                    sha256(wav.read(44)).hexdigest()
                    != "76b92ca50cf22c8aa09ea63f27a9836cb40c9c5a800838279b885575a62b3108"
                ):
                    raise ValueError(f"WAV header {f}")
    for line in pins.read_text().splitlines():
        h, f = line.split()
        verify(root / f, h)
        count = kept = 0
        for r in read_csv(root / f):
            count += 1
            s = int(r["session_id"])
            if "T_H0_clust" in r:
                if r["T_H0_clust"]:
                    optical[s, Fraction(r["T_H0_clust"])].append(r)
                    kept += 1
            elif r["track"] and r["scene_id"].startswith("scene"):
                scene = int(r["scene_id"][5:])
                if scene in SCENES:
                    sess, a, b = SCENES[scene]
                    track = Fraction(r["track"])
                    if s == sess and track in (a, b):
                        acoustic.append(
                            (scene, track == b, s, track, Fraction(r["T_H0"]))
                        )
                        kept += 1
        print(Path(f).name, "rows, used/keyed, other", count, kept, count - kept)
    out = []
    for i, (scene, b, s, track, t) in enumerate(acoustic):
        possible = optical[s, t]
        link = None
        if len(possible) == 1:
            r = possible[0]
            who = "Daren" if b else "Ali"
            if (
                r["scene_id"] == f"scene{scene}"
                and r["track"]
                and Fraction(r["track"]) == track
                and r["final_ID"] == who
                and r["optical_subset"] == "1"
                and abs(Fraction(r["T_H0_loc"]) - t) <= Fraction(1, 1000)
            ):
                link = [float(r[f"B0{j}_samples"]) for j in (1, 2)]
        out.append(
            Mark(
                i,
                scene,
                b,
                float(t),
                link,
                float(r["T_H0_loc"]) if link is not None else None,
            )
        )
    for scene in SCENES:
        for b in (False, True):
            subset = [m for m in out if m.scene == scene and m.b == b]
            print(
                scene,
                "Daren" if b else "Ali",
                len(subset),
                "linked",
                sum(m.link is not None for m in subset),
            )
    return out


def windows(ms, scene, origin=0.0):
    bins = defaultdict(list)
    for m in ms:
        if m.scene == scene:
            start = ((m.t - origin) // 2) * 2 + origin
            bins[start].append(m)
    for start in sorted(bins):
        yield start, sorted(bins[start], key=lambda m: m.t)


def compare(a, b, radius=100, guard=0.002, signed=False):
    if min(len(a), len(b)) < 3:
        return None, "few"
    if min(a[0], b[0]) < 0 or max(a[-1], b[-1]) >= 2:
        return None, "bin"
    if np.any(np.diff(a) <= 0) or np.any(np.diff(b) <= 0):
        return None, "same"
    q = np.arange(-radius, radius + 1)
    if signed:
        off = b[0] - a[0]
        if abs(off) >= 0.150 or off == 0:
            return None, "start"
        q = np.arange(-601, 602)
        z = off + q * STEP
        low = 0.05 * np.floor(abs(off) / 0.05 + TOL)
        q = q[(z * off > 0) & (abs(z) >= low - TOL) & (abs(z) < low + 0.05 - TOL)]
    shift = q * STEP
    center = np.flatnonzero(q == 0).item()
    ok = (b[0] + shift >= -TOL) & (b[-1] + shift < 2 - TOL)
    if guard is not None:
        clear = closest(a, b + shift[:, None]) > guard + TOL
        if not clear[center]:
            return None, "contact"
        ok &= clear
    duration = np.minimum(a[-1], b[-1] + shift) - np.maximum(a[0], b[0] + shift)
    if duration[center] < 0.100 - TOL:
        return None, "short"
    y = score(a, b, shift)
    if not np.isfinite(y[center]):
        return None, "no-interior"
    ok &= (duration >= 0.100 - TOL) & np.isfinite(y)
    if ok.sum() < 25:
        return None, "choices"
    z = y[ok]
    top = np.count_nonzero(z > y[center] + TOL) * 10 < len(z)
    expected = np.mean(z >= np.sort(z)[::-1][(len(z) - 1) // 10] - TOL)
    gaps = np.diff(
        np.sort(
            np.column_stack(
                (np.broadcast_to(a, (ok.sum(), len(a))), b + shift[ok, None])
            ),
            axis=1,
        ),
        axis=1,
    ).max(axis=1)
    actual = np.diff(np.sort(np.r_[a, b])).max()

    # Cycle the spacings of each animal separately, retaining the two endpoints.
    def rotations(t):
        return np.array(
            [
                t[0] + np.r_[0, np.cumsum(np.roll(np.diff(t), k))]
                for k in range(len(t) - 1)
            ]
        )

    ra, rb = rotations(a), rotations(b)
    rows = np.column_stack((ra.repeat(len(rb), axis=0), np.tile(rb, (len(ra), 1))))
    cycled = np.diff(np.sort(rows, axis=1), axis=1).max(axis=1)
    return [
        int(top),
        expected,
        y[center] - z.mean(),
        actual * 1000,
        1 - actual / gaps.mean(),
        1 - actual / cycled.mean(),
    ], "ok"


def report(ms, scene, origin=0, peaks=None, optical=False, **options):
    out = []
    retained = []
    lost = Counter()
    for start, block in windows(ms, scene, origin):
        if (
            optical
            and min(
                sum(m.link is not None and m.b == b for m in block)
                for b in (False, True)
            )
            < 3
        ):
            lost["link"] += 1
            continue
        trains = [
            np.sort(
                [
                    m.t - start if peaks is None else peaks[m.index] - start
                    for m in block
                    if m.b == b
                ]
            )
            for b in (False, True)
        ]
        result, r = compare(*trains, **options)
        if result is None:
            lost[r] += 1
        else:
            out.append(result)
            retained.append((start, block))
    if out:
        y = np.array(out)
        print(
            scene,
            "n top E gain gap-ms fracSaved(shift,cycle)",
            len(y),
            int(y[:, 0].sum()),
            round(y[:, 1].sum(), 3),
            *np.round(y[:, 2:].mean(axis=0), 5),
            "lost",
            dict(sorted(lost.items())),
        )
    else:
        print(scene, "n 0 lost", dict(sorted(lost.items())))
    return retained


def main(folder):
    ms = marks(folder)
    for label, kwargs in [
        ("primary", {}),
        ("linked", dict(optical=True)),
        ("signed 50 ms", dict(signed=True)),
        ("75ms", dict(radius=300)),
        ("10ms", dict(guard=0.010)),
        ("allow contacts", dict(guard=None)),
    ] + [(f"origin {x}", dict(origin=x)) for x in [0.5, 1, 1.5]]:
        print(label)
        for scene in SCENES:
            report(ms, scene, **kwargs)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
