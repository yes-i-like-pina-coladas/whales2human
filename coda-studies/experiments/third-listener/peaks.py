"""Cross-check annotated source overlaps on click detection series. Assess pretrends."""

from pathlib import Path
import io
import sys
import zipfile
from itertools import combinations
from collections import Counter
import numpy as np
from scipy.io import loadmat
from norway import read, ORIGIN
from events import load, support, find
from common import verified, fmt

DIGEST = "8570ec455897b00bd1295b0309d14320a253b2d0811f3d9b9708a76877c5a476"


def read_peaks(root):
    data = {}
    with zipfile.ZipFile(verified(root / "clicks.zip", DIGEST)) as z:
        for key in ORIGIN:
            buf = io.BytesIO(z.read(f"C_table_{key}.mat"))
            m = loadmat(buf, squeeze_me=True, variable_names=["sfromtot"])
            t = m["sfromtot"]
            assert np.all(np.diff(t) > 0)
            data[key] = np.rint((t + ORIGIN[key]) * 1e6).astype(np.int64)
            print(key, "detections", len(t))
    return data


def supported(peaks, s, e):
    i, j = np.searchsorted(peaks, np.array([s, e]) * 100000)
    return j - i >= 5 and peaks[j - 1] - peaks[i] >= 500000


def candidates(events, limits, peaks):
    lo, hi, bad = limits
    test = []
    records = Counter()
    ids = Counter()
    for a, b in combinations(sorted(events), 2):
        c = next(k for k in events if k not in [a, b])
        for x, e in events[a]:
            for y, f in events[b]:
                if min(x, y - 20) < lo or max(e, f + 20) > hi:
                    continue
                q = [(max(x, y + d), min(e, f + d), d) for d in (-20, 0, 20)]
                if min(v - u for u, v, d in q) >= 10:
                    kind = "overlap"
                elif -100 <= q[1][1] - q[1][0] <= 0:
                    kind = "near"
                else:
                    continue
                valid = kind == "overlap" and all(
                    supported(peaks[a], s, r) and supported(peaks[b], s - d, r - d)
                    for s, r, d in q
                )
                records[kind, "all"] += 1
                records[kind, "verified at all shifts"] += int(valid)
                end = max(e, f)
                start = min(x, y)
                test.append((c, kind, start, end))
                if any(u <= end + 20 and v >= end for u, v in events[c]):
                    continue
                records[kind, "scored"] += 1
                records[kind, "scored verified"] += int(valid)
                future = [u for u, v in events[c] if end + 20 < u <= end + 300]
                if future:
                    u = min(future)
                    ids[kind, c, u] += 1
                    records[kind, "post"] += 1
                    records[kind, "post verified pair"] += int(valid)
                    records[kind, "C verified"] += int(supported(peaks[c], u, u + 10))
                    records[kind, "pair and C verified"] += int(
                        valid and supported(peaks[c], u, u + 10)
                    )
    print("peak checks", dict(records))
    print(
        "distinct first C events",
        Counter(k for k, c, u in ids),
        "distinct overall",
        len(set((c, u) for k, c, u in ids)),
    )
    return test


def rotate(events, limits, test, mode):
    print("C event selection", mode)
    lo, hi, _ = limits
    # Use full common baseline. Every query is internal before rotating C.
    lo -= 600
    hi += 600
    shifts = np.r_[0, np.random.default_rng(3002).integers(0, hi - lo, size=9999)]
    result = {k: np.zeros((len(shifts), 3), int) for k in ["overlap", "near"]}
    for c, q in events.items():
        starts, ends = q[(q[:, 0] >= lo) & (q[:, 0] < hi)].T
        assert np.all(np.diff(ends) >= 0)
        x = np.r_[starts - (hi - lo), starts, starts + (hi - lo)]
        v = np.r_[ends - (hi - lo), ends, ends + (hi - lo)]
        assert np.all(np.diff(v) >= 0)
        for tag, k, start, end in test:
            if tag != c:
                continue
            t = (end - shifts - lo) % (hi - lo) + lo
            s = (start - shifts - lo) % (hi - lo) + lo
            valid = np.searchsorted(x, t + 20, "right") == np.searchsorted(v, t, "left")
            if mode == "all":
                valid = np.ones_like(t, dtype=bool)
            elif mode == "symmetric":
                valid &= np.searchsorted(x, s, "right") == np.searchsorted(
                    v, s - 20, "left"
                )
            post = np.searchsorted(x, t + 300, "right") > np.searchsorted(
                x, t + 20, "right"
            )
            pre = np.searchsorted(x, s - 20, "right") > np.searchsorted(
                x, s - 300, "right"
            )
            result[k] += np.column_stack([valid, valid & post, valid & pre])
    actual, _ = find(events, limits)
    for k, w in result.items():
        z = [r for r in actual if r[0] == k]
        if mode == "primary":
            assert list(w[0]) == [len(z), sum(r[2] for r in z), sum(r[3] for r in z)]
        print(k, "scored,post,pre", w[0].tolist())

    def rates(k):
        n, y, b = result[k].T
        assert min(n) > 0
        return y / n, b / n

    a, b = rates("overlap")
    u, v = rates("near")
    for label, q in [
        ("post", a - u),
        ("pre", b - v),
        ("difference in changes", (a - b) - (u - v)),
    ]:
        print(
            label,
            "pp, null 2.5/50/97.5%, upper tail",
            fmt(
                [
                    100 * q[0],
                    *np.percentile(100 * q[1:], [2.5, 50, 97.5]),
                    np.mean(q >= q[0] - 1e-10),
                ]
            ),
        )


if __name__ == "__main__":
    root = Path(sys.argv[1])
    q = load(root)
    limits = support(read(root, 0), q)
    rows = candidates(q, limits, read_peaks(root))
    for mode in ("primary", "all", "symmetric"):
        rotate(q, limits, rows, mode)
