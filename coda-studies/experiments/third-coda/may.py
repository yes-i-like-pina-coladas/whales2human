"""Independent check of nominal May 2018 coverage. No outcomes scored."""

from collections import Counter
from decimal import Decimal
from itertools import combinations, pairwise

import numpy as np
import soundfile as sf
import xlrd
from scipy.signal import butter, sosfiltfilt

from quality import equal_gaps
from records import MS, S, Timeline, Train
from windows import ARMS, Window, arm, copy_or_share, guard

FS = 60000


def load(file):
    s = xlrd.open_workbook(str(file)).sheet_by_index(0)
    meta = sf.info(file.with_suffix(".flac"))
    assert meta.channels == 1 and meta.samplerate == FS
    view = file.stem
    seq = []
    bad = 0
    for i in range(1, s.nrows):
        r = s.row_values(i)
        clicks = tuple(round(Decimal(str(z)) * 10**9) * 10**7 for z in r[4:] if z != "")
        if not clicks:
            bad += 1
            continue
        focal = bool(r[1]) if r[1] in (0, 1) else None
        who = 1 if focal else 2 if focal is False else 0
        gaps = tuple(y - x for x, y in pairwise(clicks))
        seq.append(Train(view[2:6], i + 1, (view,), who, focal, int(r[0]), clicks, gaps))
    panel = "core"
    if view in {"sw140b_Coda_" + str(i) for i in (19, 21, 26)}:
        panel = "extra_view"
    elif view in {"sw140b_Coda_27", "sw143a_Coda_8"}:
        panel = "disputed"
    elif any(x.focal is None for x in seq):
        panel = "unknown"
    return Timeline(seq), meta.frames, panel, bad


def read_marks(seq, file):
    raw = sf.read(file.with_suffix(".flac"))[0]
    y = sosfiltfilt(butter(4, [2000, 25000], fs=FS, btype="bandpass", output="sos"), raw)
    floor = np.median(abs(y))

    def ok(t):
        k = round(t * FS / S)
        if k < 150 or k + 150 >= len(y):
            return None
        j = k - 120 + np.argmax(abs(y[k - 120 : k + 121]))
        if abs(y[j]) > 10 * floor and max(abs(raw[j - 30 : j + 31])) < 0.999:
            return int(j)

    return y, [[ok(t) for t in x.clicks] for x in seq]


def analyze(out, paths):
    data = {p: load(p) for p in paths if p.suffix == ".xls"}
    assert len(data) == 30 and len(paths) == 60
    total = Counter()
    for file, (tl, frames, panel, bad) in data.items():

        def valid(x):
            return x.full and min(x.gaps) > 0 and x.t >= 0 and x.end * FS < frames * S

        out.put(
            "may_files",
            "file panel rows untimed complete_inside known_role nonwearer",
            file.stem,
            panel,
            len(tl.calls) + bad,
            bad,
            sum(valid(x) for x in tl.calls),
            sum(x.focal is not None for x in tl.calls),
            sum(x.focal is False for x in tl.calls),
        )
        if bad:
            continue
        for a, b in pairwise(tl.calls):
            k = arm(a, b) if valid(a) and valid(b) else "invalid"
            if not k or k == "invalid":
                total[panel, k or "outside_class", "skip"] += 1
                continue
            t = max(a.end, b.end) + S
            w = Window(a, b, 1, k, t, 10 * S)
            if tl.tied(a) or tl.tied(b):
                reason = "tie"
            elif a.focal is None or b.focal is None:
                reason = "unknown_roles"
            elif a.focal or b.focal:
                reason = "wearer_in_pair"
            elif copy_or_share(a, b):
                reason = copy_or_share(a, b)
            elif a.t < 30 * S or (t + 14 * S) * FS > frames * S:
                reason = "clip_edge"
            elif any(x.focal is None and x.end >= a.t - 10 * S and x.t <= t for x in tl.calls):
                reason = "unknown_activity"
            else:
                reason = guard(tl, w) or "candidate"
            total[panel, k, reason] += 1
            if (
                reason == "candidate" or (panel == "core" and a.focal is False and b.focal is False)
            ) and k == "near":
                matching_views = []
                for other, (track, n, _, _) in data.items():
                    if file == other or file.stem[:5] != other.stem[:5]:
                        continue
                    u = [x for x in track.calls if equal_gaps(a, x)]
                    v = [x for x in track.calls if equal_gaps(b, x)]
                    if any(x != y and abs((x.t - a.t) - (y.t - b.t)) <= S for x in u for y in v):
                        matching_views.append(other.stem)
                seq = [a, b] + [x for x in tl.calls if x.focal and x.t < a.t <= x.end]
                y, peaks = read_marks(seq, file)
                if panel == "core":
                    detail(out, file.stem, a, b, peaks, y)
                out.put(
                    "may_marks",
                    "file panel a_row b_row a_marks b_marks a_strong b_strong other_views",
                    file.stem,
                    panel,
                    a.line,
                    b.line,
                    a.n,
                    b.n,
                    *[sum(i is not None for i in v) for v in peaks[:2]],
                    len(matching_views),
                )
    for group in sorted({v[2] for v in data.values()}):
        for kind in (*ARMS, "invalid", "outside_class"):
            tab = {k: n for (p, g, k), n in total.items() if p == group and g == kind}
            reasons = "skip tie unknown_roles wearer_in_pair copy shared clip_edge unknown_activity prior_active through_b during guard candidate"
            out.put(
                "may_funnel",
                "panel kind total " + reasons,
                group,
                kind,
                sum(tab.values()),
                *(tab.get(k, 0) for k in reasons.split()),
            )


def similarity(y, i, j, early, late, shift):
    v = y[i - early : i + late]
    windows = np.lib.stride_tricks.sliding_window_view(
        y[j - early - shift : j + late + shift], len(v)
    )
    return max((windows @ v) / (np.linalg.norm(windows, axis=1) * np.linalg.norm(v)))


def detail(out, file, a, b, peaks, y):
    lags = [v - u for u, v in zip(a.clicks, b.clicks)]
    best = max(sum(lo <= v <= lo + 4 * MS for v in lags) for lo in lags)
    d = b.t - a.t
    left = peaks[2] if len(peaks) == 3 else None
    diff = (left[-1] - peaks[0][0]) * 1000 / FS if left and left[-1] and peaks[0][0] else None
    out.put(
        "may_pair",
        "file start_ms min_delta_ms max_delta_ms best_translated_hits robust_2ms C_n C_strong C_end_after_A_ms",
        file,
        d / MS,
        min(lags) / MS,
        max(lags) / MS,
        best,
        0 < d - 4 * MS and d + 4 * MS < 150 * MS,
        len(left) if left else None,
        sum(z is not None for z in left) if left else None,
        diff,
    )
    if any(i is None for seq in peaks[:2] for i in seq):
        return
    times, who = zip(*sorted((t, k) for k, seq in enumerate(peaks[:2]) for t in seq))
    n = len(who)
    u, v = np.triu_indices(n, 1)
    parts = list(combinations(range(n), sum(who)))
    mask = np.array([[i in z for i in range(n)] for z in parts])
    runs = (mask[:, 1:] != mask[:, :-1]).sum(axis=1) + 1
    total = parts.index(tuple(i for i in range(n) if who[i]))
    within = mask[:, u] == mask[:, v]
    for width, params in [("short", (15, 45, 6)), ("long", (60, 420, 24))]:
        scores = np.array([similarity(y, times[i], times[j], *params) for i, j in zip(u, v)])
        inside = within @ scores / within.sum(axis=1)
        across = (~within) @ scores / (~within).sum(axis=1)
        d = inside - across
        win = d >= d[total] - 1e-12
        keep = runs == runs[total]
        out.put(
            "may_similarity",
            "file window within across balanced equal_or_larger runs run_preserving equal_or_larger_given_runs",
            file,
            width,
            inside[total],
            across[total],
            len(win),
            int(sum(win)),
            int(runs[total]),
            int(sum(keep)),
            int(sum(win[keep])),
        )
