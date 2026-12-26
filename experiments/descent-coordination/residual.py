"""Post-selection tests of the loud-click tail, with earlier sounds and extra implants."""

from pathlib import Path
import sys
import numpy as np
from scipy.signal import butter, sosfiltfilt, find_peaks, correlate
from field import Audio
from tails import (
    FS,
    ANCHOR,
    SEARCH,
    WIDTH,
    ARMS,
    snippets,
    peak,
    alignment,
    leave_one,
    l2,
    channels,
    heldout,
)
from records import roster, pairs
from geometry import assemble, brief


def clips(data, c, variant="standard"):
    seg, _, centers = snippets(data, c)
    if variant != "standard":
        raw, _ = data.read(c)
        if variant == "raw":
            x = raw
        else:
            assert variant == "narrow"
            x = sosfiltfilt(
                butter(4, [4000, 30000], btype="bandpass", fs=FS, output="sos"),
                raw,
                axis=0,
            )
        seg = np.array([x[i - ANCHOR : i + 17 * 120] for i in centers])
        seg -= seg.mean(axis=1, keepdims=True)
    return seg, centers


def fraction(x, pred, center, half=60):
    rng = slice(center - half, center + half)
    obs, est = x[rng], pred[rng]
    return 1 - np.array(
        [
            (l2((obs - est)[:, i]) / l2(obs[:, i])) ** 2
            for i in (*range(obs.shape[1]), slice(None))
        ]
    )


def predict(x, library):
    seg = np.array([x, *library])
    return leave_one(seg, alignment(seg), 0)


def other_loud(data):
    print(
        "0–16ms cases. Channel 1, channel 2, both. Fraction of squared amplitude explained"
    )
    for w, o in data.candidates():
        for i, a in enumerate(w.t):
            for j, b in enumerate(o.t):
                if not 0 < b - a <= 0.016:
                    continue
                seg, centers = clips(data, w)
                ctr = ANCHOR + data.index(w, b) - centers[i]
                refs = [s for k, s in enumerate(seg) if k != i]
                pred = predict(seg[i], refs)
                f = fraction(seg[i], pred, ctr)
                g = fraction(seg[i], predict(seg[i], seg[:i]), ctr) if i else None
                print(
                    w.line,
                    o.line,
                    i + 1,
                    j + 1,
                    "all others",
                    f.round(4),
                    "past in train",
                    g.round(4) if g is not None else "none",
                )


def past(data):
    w, o = data.cs[137], data.cs[136]
    for variant in ["standard", "narrow", "raw"]:
        seg, c = clips(data, w, variant)
        x = seg[3]
        center = ANCHOR + data.index(w, o.t[2]) - c[3]
        for name, other in [
            ("four", seg[[0, 1, 2, 4]]),
            ("earlier three", seg[:3]),
            ("135", clips(data, data.cs[135], variant)[0]),
        ]:
            pred = predict(x, other)
            default = fraction(x, pred, center)
            alt = [
                fraction(x, pred, center + h, d)[-1]
                for h in (-18, 0, 18)
                for d in (30, 60, 120)
            ]
            print(
                variant,
                name,
                "per-channel & both",
                default.round(5),
                "shifted/window range",
                np.round([min(alt), max(alt)], 5),
            )


def setup(data):
    w, o = data.cs[137], data.cs[136]
    refs = snippets(data, o)[0][:2]
    loud = snippets(data, w)
    lag = data.index(w, o.t[2]) - loud[2][3]
    target = list(heldout(data, w, refs, lag))[3]
    rows = []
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
            rows.append((k, phase, row["scores"], row["energy"]))
    return refs, lag, target, rows


def validation(rows, target):
    lines = np.array([k for k, phase, z, e in rows])
    down = np.array([phase == "descent" for k, phase, z, e in rows])
    controls = np.array([z for k, ph, z, e in rows])
    e = np.array([e for k, ph, z, e in rows])
    results = []
    for scope in ("leave-train-out", "use only other stages"):
        tests = []
        for i, (k, ph, z, y) in enumerate(rows):
            train = (lines != k) if scope == "leave-train-out" else ~down
            if scope != "leave-train-out" and not down[i]:
                continue
            cut = np.percentile(controls[train, 0], 95, axis=(0, 1))
            tests.append((k, ph, z > cut))
        results.append(tests)
        for label in ("all", "descent") if scope == "leave-train-out" else ("descent",):
            sub = [(k, z) for k, ph, z in tests if label == "all" or ph == "descent"]
            ids = sorted(set(k for k, z in sub))
            print(scope, label, "trains", len(ids))
            for i, arm in enumerate(ARMS):
                values = np.stack([z[i] for k, z in sub])
                group = np.stack(
                    [np.sum([z[i] for k, z in sub if k == v], axis=(0, 1)) for v in ids]
                )
                print(
                    arm,
                    values.sum(axis=(0, 1)),
                    "of",
                    len(values) * 2,
                    "per-train range of 10",
                    group.min(axis=0),
                    group.max(axis=0),
                )
    for label, q in [
        ("all", np.ones(len(rows), bool)),
        ("down", down),
        ("other", ~down),
    ]:
        print(
            "target energy loss",
            round(target["energy"], 5),
            label,
            "ref 5/50/95",
            np.quantile(e[q], [0.05, 0.5, 0.95]).round(4),
            "rank <=",
            sum(e[q] <= target["energy"]),
            "of",
            sum(q),
        )
        print(
            "two-template maximum target",
            target["scores"][0].max(axis=0).round(5),
            "95% of control maxima",
            np.percentile(controls[q, 0].max(axis=1), 95, axis=0).round(5),
        )
    return np.percentile(controls[:, 0].max(axis=1), 95, axis=0)


def extra(data, refs, lag, target, cut):
    center = ANCHOR + lag
    for case in [136, 134, 138]:
        donors = refs if case == 136 else snippets(data, data.cs[case])[0]
        print("extra signal from", case, len(donors), "donors, 85 shifts each")
        for arm in ARMS[1:]:
            scores = []
            for j, donor in enumerate(donors):
                template = donor[ANCHOR - 144 : ANCHOR + 144]
                gain = (
                    1
                    if arm == "native"
                    else 10 ** (int(arm) / 20) / np.max(abs(template))
                )
                for q in range(-SEARCH, SEARCH + 1):
                    x = target["wave"].copy()
                    x[center + q - 144 : center + q + 144] += gain * template
                    ans = channels(x, target["pred"], target["h"], center, refs)
                    scores.append(ans[1 - j] if case == 136 else ans.max(axis=0))
            print(
                arm,
                "above max-template threshold",
                np.sum(np.array(scores) > cut, axis=0),
                "of",
                len(scores),
            )


def unmarked(data):
    print("strong peaks outside exclusion windows")
    for line in (134, 136, 138, 141, 142, 144):
        c = data.cs[line]
        _, y = data.read(c)
        z = abs(y).sum(axis=1)
        ix = np.arange(len(y))
        t = ix / FS - 0.5
        use = (t >= -0.1) & (t <= 0.5)
        listed = np.array(
            [
                data.index(c, b)
                for a in data.by[c.tag]
                for b in a.t
                if -0.15 < b - c.start < 0.55
            ]
        )
        mask = np.any(
            (ix[:, None] >= listed[None, :] - 240)
            & (ix[:, None] <= listed[None, :] + 2400),
            axis=1,
        )
        observed = np.array([peak(y, data.index(c, x)) for x in c.t])
        floor = 0.5 * min(z[observed[:2]])
        peaks = find_peaks(z, distance=1200, height=floor)[0]
        select = peaks[use[peaks] & ~mask[peaks]]
        print(
            line,
            len(select),
            "strongest (ms, relative to threshold)",
            sorted(
                [
                    (round(t[p] * 1000, 2).item(), round(z[p] / floor, 3).item())
                    for p in select
                ],
                key=lambda a: -a[1],
            )[:5],
        )
        if line == 136:
            # Exclude two templates themselves, but show template matches inside
            # the other marked intervals as well as outside them.
            templates = [y[k - WIDTH : k + WIDTH] for k in observed[:2]]
            scores = [
                sum(
                    correlate(y[:, i], x[:, i], mode="same", method="fft")
                    for i in [0, 1]
                )
                / l2(x)
                for x in templates
            ]
            score = np.max(scores, axis=0)
            for name, q in [("unmarked", use & ~mask), ("marked", use & mask)]:
                q &= np.all(abs(ix[:, None] - observed[None, :2]) > 240, axis=1)
                k = np.argmax(np.where(q, score, -np.inf))
                print(
                    name,
                    "max projection ms, value",
                    round(t[k] * 1000, 3),
                    round(score[k], 5),
                )


def flags(w, o, z):
    def exposed(source, target, d):
        ipi = [v for v in source.ipi if 1 <= v <= 6]
        if not ipi:
            return np.zeros(len(z), bool), False
        gaps = (
            target.rel[None, None, :, None]
            + d[:, None, None, None]
            - source.rel[None, :, None, None]
        )
        pulses = np.arange(1, 6) * np.median(ipi) * 0.001
        return np.min(abs(gaps - pulses), axis=(1, 2, 3)) <= 0.00035 + 1e-10, True

    a, aw = exposed(w, o, z)
    b, bo = exposed(o, w, -z)
    return np.column_stack((a, b, a | b)), (aw, bo)


def distribution(data):
    st, by = data.st, data.by
    rows = pairs(roster(by))
    values = []
    for s, w, o in rows:
        mask, ok = flags(w, o, np.array([o.start - w.start]))
        values.append([*mask[0], *ok, w.line in data.cs and o.line in data.cs])
    y = np.array(values)
    print(
        "all",
        len(y),
        "flags wearer to other, reverse, either, IPI coverage both roles, stereo",
        y.sum(axis=0),
    )
    print("of flagged, without stereo", sum(y[:, 2] & ~y[:, 5]))
    ps = assemble(by, st)
    keep = []
    for down in (True, False):
        obs = []
        expected = []
        for p in ps:
            if p.down != down:
                continue
            f, ok = flags(p.w, p.o, p.offsets)
            obs.append(f[p.actual])
            expected.append(f.mean(axis=0))
            if not f[p.actual, 2]:
                keep.append(p)
        print(
            "down" if down else "other",
            len(obs),
            np.sum(obs, axis=0),
            np.sum(expected, axis=0).round(3),
        )
    print("exclude flagged from the observed cohort without changing the shift grid")
    brief(keep)


def report(root):
    data = Audio(root)
    other_loud(data)
    past(data)
    refs, lag, target, rows = setup(data)
    cut = validation(rows, target)
    extra(data, refs, lag, target, cut)
    unmarked(data)
    distribution(data)


if __name__ == "__main__":
    report(Path(sys.argv[1]))
