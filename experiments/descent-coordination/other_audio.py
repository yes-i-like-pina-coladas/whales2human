"""S07 outside the 17 pairs and S04 May recordings, separate from the descent test."""

from collections import Counter, defaultdict
import itertools
from pathlib import Path
import sys
import numpy as np
from scipy.signal import butter, sosfiltfilt, resample_poly
import soundfile as sf
import xlrd
from records import PARENT, PRIMARY, Call, verify, screened, stretches, pairs
from field import Audio
from tails import snippets, FS, ANCHOR, peak
from residual import predict, fraction
from geometry import Placement, positions, assemble
from pulses import period, flag

MAY = {
    "inputs.sha256": "6669ad80142cec467dc2a51f1e66f4121cc177c2f696edfbd5130e50f9fabbbb",
    "may-audio.sha256": "79b905ad4ea01a7eb9f2bc1d3777592b3ef12242848f2f08089458058c8f8a86",
    "sensor-shape.sha256": "bf967176bb164c1a0a5417f8783483c2d13f7b7dca2a13dedde3c06201a6baac",
}
SKIP = {"sw140b_Coda_" + str(i) for i in [19, 21, 26, 27]} | {"sw143a_Coda_8"}


def may(root):
    files = {}
    for manifest, digest in MAY.items():
        f = PARENT / manifest
        verify(f, digest)
        for row in f.read_text().splitlines():
            if row.strip():
                h, name = row.split()
                file = Path(name).name
                if file.startswith("sw14") and file.endswith((".flac", ".xls")):
                    if h != files.setdefault(file, h):
                        raise ValueError(file)
    assert len(files) == 60
    for name, h in files.items():
        verify(root / "S04" / name, h)
    group = defaultdict(list)
    counts = Counter()
    for name in sorted(k for k in files if k.endswith(".xls")):
        p = root / "S04" / name
        view = p.stem
        sheet = xlrd.open_workbook(str(p)).sheet_by_index(0)
        rows = sheet.nrows - 1
        counts["files"] += 1
        counts["available"] += rows
        if view in SKIP:
            counts["file exclusions"] += 1
            counts["file exclusion rows"] += rows
            continue
        if set(sheet.col_values(1)[1:]) - {0, 1}:
            counts["unknown files"] += 1
            counts["unknown rows"] += rows
            continue
        meta = sf.info(p.with_suffix(".flac"))
        assert meta.channels == 1 and meta.samplerate == 60000
        for i in range(1, sheet.nrows):
            row = sheet.row_values(i)
            t = tuple(float(v) for v in row[4:] if v != "")
            if len(t) < 3 or len(t) != int(row[0]) or min(np.diff(t)) <= 0:
                counts["incomplete"] += 1
                continue
            if min(t) < 0 or max(t) >= meta.frames / 60000:
                counts["outside"] += 1
                continue
            role = row[1] == 1
            ipi = float(row[3] or 0)
            group[view].append(
                Call(
                    view[2:6],
                    i + 1,
                    view,
                    role,
                    str(int(role)),
                    len(t),
                    t[0],
                    t,
                    tuple(np.diff(t)),
                    t[-1] - t[0],
                    (ipi,),
                )
            )
            counts["kept"] += 1
    print("S04 cohort", dict(counts), "views", len(group))
    return dict(group)


def may_segments(root, c):
    # Crop with .04 s filter guards. Read only the required part of each FLAC.
    f = root / "S04" / (c.rec + ".flac")
    start = max(int((c.start - 0.06) * 60000), 0)
    end = int((c.end + 0.06) * 60000)
    x, fs = sf.read(f, always_2d=True, start=start, stop=end)
    if fs != 60000:
        raise ValueError(c.rec)
    y = sosfiltfilt(
        butter(4, (2000, 25000), fs=FS, btype="bandpass", output="sos"),
        resample_poly(x, 2, 1, axis=0),
        axis=0,
    )
    marks = np.rint(np.array(c.t) * FS).astype(int) - 2 * start
    if marks[0] < ANCHOR + 240 or marks[-1] + 17 * 120 + 240 > len(y):
        return None
    centers = [peak(y, k) for k in marks]
    return np.stack([y[i - ANCHOR : i + 17 * 120] for i in centers]), np.array(
        centers
    ) + 2 * start


def candidates(seq, stereo=None, strict=False):
    wear = [c for c in seq if c.wearer]
    other = [c for c in seq if not c.wearer]
    skip = set(itertools.chain(*stereo)) if stereo else set()
    for w, o in itertools.product(wear, other):
        if stereo is not None and (w.line, o.line) in stereo:
            continue
        if strict and (w.line in skip or o.line in skip):
            continue
        if w.end < o.start - 0.016 or o.end < w.start:
            continue
        for i, t in enumerate(w.t):
            for j, u in enumerate(o.t):
                if 0.002 < u - t <= 0.016:
                    yield w, o, i, j


def audit(data, label, groups, omit=None, strict=False):
    counts = Counter()
    results = []
    for view, seq in sorted(groups.items()):
        cache = {}
        for w, o, i, j in candidates(seq, omit, strict):
            counts["possible"] += 1
            lag = o.t[j] - w.t[i]
            ip = period(w)
            if not np.isfinite(ip):
                counts["no IPI"] += 1
                continue
            hit = min(abs(lag - np.arange(1, 6) * ip)) <= 0.00035 + 1e-10
            if w.n < 3 or not w.complete or min(w.gaps) < 0.025:
                counts["unusable"] += 1
                continue
            if omit is not None:
                if w.line not in cache:
                    seg, _, centers = snippets(data, w)
                    cache[w.line] = seg, centers
                z = cache[w.line]
                mark = data.index(w, o.t[j])
            else:
                if w.line not in cache:
                    cache[w.line] = may_segments(data.root, w)
                z = cache[w.line]
                mark = round(o.t[j] * FS)
            if z is None:
                counts["short"] += 1
                continue
            seg, centers = z
            offset = mark - centers[i]
            center = ANCHOR + offset
            if not 60 <= center <= len(seg[i]) - 60:
                counts["edge"] += 1
                continue
            pred = predict(seg[i], [s for k, s in enumerate(seg) if k != i])
            value = fraction(seg[i], pred, center)
            counts["scored"] += 1
            counts["near peak"] += int(abs(offset) <= 240)
            results.append((view, w, o, hit, value[-1]))
            print(
                label,
                view,
                w.line,
                o.line,
                "marks",
                i + 1,
                j + 1,
                "ms",
                round(lag * 1000, 3),
                "flag",
                bool(hit),
                "within 2 ms",
                bool(abs(offset) <= 240),
                "fit",
                value.round(4),
            )
    print(label, dict(counts))
    for hit in [True, False]:
        vals = [v for view, w, o, h, v in results if h == hit]
        print(
            label,
            "flagged" if hit else "other",
            "n",
            len(vals),
            "≥.8",
            sum(v >= 0.8 for v in vals),
            "≥.9",
            sum(v >= 0.9 for v in vals),
        )


def may_placement(groups):
    days = defaultdict(list)
    funnel = Counter()
    for name, seq in sorted(groups.items()):
        wears = [c for c in seq if c.wearer]
        kept, loss = screened(seq)
        funnel.update(loss)
        others = [c for c in kept if not c.wearer]
        for w, o in itertools.product(wears, others):
            if abs(w.start - o.start) >= 0.15:
                continue
            funnel["near"] += 1
            x, reason = positions(w, o, wears)
            funnel[reason] += 1
            if x:
                days[w.tag[:3]].append(
                    Placement(w.tag, w.tag[:3], 0, w.line, "unknown", w, o, *x)
                )
    print("S04 inside each view", dict(funnel))
    for day in ("140", "143"):
        ps = days[day]
        print(
            "May",
            day,
            len(ps),
            sum(p.best for p in ps),
            "expected",
            round(sum((p.scores >= p.cutoff).mean() for p in ps), 3),
            "gain",
            round(np.mean([p.gain for p in ps]), 5) if ps else None,
        )


def extras(data):
    others = sorted(set(data.by) - set(PRIMARY))
    print(
        "Additional tags, same dates can duplicate. Rows, W/O known IPI, near, any/first flags"
    )
    for tag in others:
        seq = data.by[tag]
        pp = pairs(stretches(seq))
        vals = np.zeros(3, int)
        for s, w, o in pp:
            vals += flag(w, o, np.array([o.start - w.start]))[0]
        print(
            tag,
            len(seq),
            [
                sum(np.isfinite(period(c)) for c in seq if c.wearer == k)
                for k in (True, False)
            ],
            len(pp),
            vals[2],
            vals[0],
        )
    ps = assemble(data.by, data.st)
    print("S19A conditional flags on wearer-to-other path only. First, later, any.")
    for tol in [0.00035, 0.00015]:
        for tag in ["133a", "except 133a"]:
            actual = []
            expected = []
            for p in ps:
                if (p.tag == "133a") != (tag == "133a"):
                    continue
                f = flag(p.w, p.o, p.offsets, tol)
                actual.append(f[p.actual])
                expected.append(f.mean(axis=0))
            print(
                tol,
                tag,
                len(actual),
                np.sum(actual, axis=0),
                np.sum(expected, axis=0).round(4),
            )


def main(root):
    data = Audio(root)
    omit = {(w.line, o.line) for w, o in data.candidates()}
    for strict in (False, True):
        audit(
            data,
            "S07-strict" if strict else "S07-others",
            {"061b": list(data.cs.values())},
            omit,
            strict,
        )
    groups = may(root)
    audit(data, "S04", groups)
    may_placement(groups)
    extras(data)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
