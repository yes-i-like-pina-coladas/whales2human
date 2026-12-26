"""How often do matched probes recover held-out implants from their own coda?"""

from pathlib import Path
import sys
import numpy as np
from scipy.interpolate import CubicSpline
from field import Audio
from tails import ANCHOR, FS, snippets, spatial_model, alignment, leave_one
from chain import target, long_score, eligible, segments, MS
from chain_plants import add


def echo(x, scale):
    points = np.arange(len(x))
    f = CubicSpline(points, -x)
    y = f(ANCHOR + (points - ANCHOR) / scale)
    y[:, 1] = f(ANCHOR + (points - ANCHOR + 15e-6 * FS) / scale)[:, 1]
    return y


def cases(data, refs, level):
    rng = np.random.default_rng(250326)
    for c in eligible(data):
        u, _ = segments(data, c)
        phase = data.st.stage(c.tag, c.start)
        for i, x in enumerate(u):
            h = spatial_model(u, i)
            where = ANCHOR + rng.integers(5 * MS, 20 * MS + 1)
            noise = [
                x,
                add(x, echo(x, 1), where, level),
                add(x, echo(x, 1.022), where, level),
            ]
            rows = []
            for n in (h, -1, -2):
                off = np.array([np.array(long_score(v, refs, n)).T for v in noise])
                pair = []
                for donor in (0, 1):
                    a = refs[donor]
                    actual = abs(a[ANCHOR - MS : ANCHOR + 16 * MS]).sum(axis=1).max()
                    levels = (actual, level, 0.5 * level, 2 * level)
                    probes = [
                        np.array(
                            long_score(add(x, a, where, p), [refs[1 - donor]], n)
                        ).T[0]
                        for p in levels
                    ]
                    pair.append(np.vstack([off[:, 1 - donor], probes]))
                rows.append(pair)
            yield c.line, phase, where, np.array(rows)


def main(root):
    data = Audio(root)
    u, k, off, refs, b = target(data)
    diff = u[3] - leave_one(u, alignment(u), 3)
    level = abs(diff[k]).sum()
    print(
        "counts per probe for none, echo, stretched echo, native, target, half, twice. First three are all detections then localized (none counts any)"
    )
    for line in (136, 134, 138):
        sample = list(cases(data, snippets(data, data.cs[line])[0][:2], level))
        ids = np.array([row[0] for row in sample])
        down = np.array([row[1] == "descent" for row in sample])
        events = np.array([row[2] for row in sample])
        z = np.stack([row[3] for row in sample])
        cut = []
        for i in ids:
            other = ids != i
            cut.append(
                np.maximum(
                    np.percentile(z[other, :, :, 0, 1], 95, axis=0),
                    np.percentile(z[other & down, :, :, 0, 1], 95, axis=0),
                )
            )
        threshold = np.stack(cut)
        calls = z[:, :, :, :, 1] > threshold[:, :, :, None]
        correct = abs(z[:, :, :, :, 0] - events[:, None, None, None]) <= 42
        correct[:, :, :, 0] = True
        found = calls & correct
        print("donor pair", line, "windows", len(ids), "descent", sum(down))
        for j, label in enumerate(["spatial", "L", "R"]):
            print(
                label,
                "all detections negatives",
                calls[:, j, :, :3].sum(axis=0).tolist(),
            )
            print("  localized by planted click 1/2", found[:, j].sum(axis=0).tolist())
            print("  descent pooled", found[down, j].sum(axis=(0, 1)))
        print("all methods agree", np.all(found, axis=1).sum(axis=(0, 1)))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
