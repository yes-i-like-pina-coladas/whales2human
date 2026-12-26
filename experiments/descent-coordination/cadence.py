"""Between-coda clocks. A history-conditioned expectation and next-start prediction."""

from collections import Counter, defaultdict
from pathlib import Path
import sys
import numpy as np
from scipy.special import ndtr
from records import Stages, calls, check, roster, SEVEN
from geometry import interval
from onset import by_date, summary, exposures


def history(s, c, through, length):
    seq = s.wear if c.wearer else s.other
    seq = [
        x.start
        for x in seq
        if x.rec == c.rec and x.start <= through and (c.wearer or x.label == c.label)
    ]
    if len(seq) < length + 1:
        return None
    d = np.diff(seq[-(length + 1) :])
    if min(d) < 0.8 or max(d) > 10:
        return None
    return seq[-1], float(np.median(d))


def predictions(ss, length):
    mu = {}
    last = {}
    for s in ss:
        for c in s.other:
            h = history(s, c, c.start - 1e-10, length)
            if h is not None:
                last[c.line] = h[0]
                mu[c.line] = h[0] + h[1]
    return mu, last


def cdf(x, errors):
    return ndtr((np.asarray(x)[..., None] - errors) / 0.1).mean(axis=-1)


def density(ss, st, length):
    mu, last = predictions(ss, length)
    other = [c for s in ss for c in s.other if c.line in mu]
    print(
        "history",
        length,
        "other starts with period",
        len(other),
        "of",
        sum(len(s.other) for s in ss),
    )
    train = {}
    funnel = Counter()
    rows = []
    for s in ss:
        if s.tag not in SEVEN:
            continue
        grp = st.group[s.tag]
        if grp not in train:
            train[grp] = np.array(
                [c.start - mu[c.line] for c in other if st.group[c.tag] != grp]
            )
        residual = train[grp]
        m = exposures(s)
        offsets = np.zeros((len(s.wear), 2))
        for j, c in enumerate(s.other):
            ready = c.line in mu and len(residual) >= 30
            for i in np.flatnonzero(m["observed"][:, j]):
                phase = st.stage(s.tag, s.wear[i].start)
                funnel[phase == "descent", ready] += 1
            if not ready:
                continue
            origins = np.arange(10) / 10
            a = np.floor(np.round(c.start - origins, 9)) + origins
            b = a + 1.0
            forecast = mu[c.line]
            total = cdf(b - forecast, residual) - cdf(a - forecast, residual)
            stable = a - last[c.line] >= 0.15
            for i in np.flatnonzero(m["block1"][:, j] > 0):
                w = s.wear[i]
                lo = np.maximum(a, w.start - 0.15)
                hi = np.maximum(lo, np.minimum(b, w.start + 0.15))
                base = hi - lo
                assert abs(base.mean() - m["block1"][i, j]) < 1e-8
                between = cdf(hi - forecast, residual) - cdf(lo - forecast, residual)
                diff = 0.8 * np.where(
                    total >= 1e-8, between / np.maximum(total, 1e-8) - base, 0.0
                )
                offsets[i, 0] += diff.mean()
                offsets[i, 1] += (diff * stable).mean()
        for i, w in enumerate(s.wear):
            phase = st.stage(s.tag, w.start)
            if phase == "unknown":
                continue
            value = m["block1"][i].sum()
            rows.append(
                dict(
                    tag=s.tag,
                    down=phase == "descent",
                    observed=m["observed"][i].sum(),
                    uniform=value,
                    renewal=value + offsets[i, 0],
                    stable=value + offsets[i, 1],
                )
            )
    print(
        "training sizes",
        sorted(len(x) for x in train.values()),
        "near (descent, available)",
        dict(funnel),
    )
    for control in ("uniform", "renewal", "stable"):
        table = by_date(rows, control)
        print(control, *sum(table.values()).round(5), *np.round(summary(table, st), 5))


def forecast(s, c, length):
    cut = c.start + 0.15
    if any(c.start < x.start <= cut or (x.start == c.start and x != c) for x in s.wear):
        return "intervening", None
    own = history(s, c, c.start, length)
    if own is None:
        return "own history", None
    seq = [x for x in s.other if x.rec == c.rec and cut - 10 <= x.start <= cut]
    if not seq or (len(seq) > 1 and seq[-2].start == seq[-1].start):
        return "no unique other", None
    other = history(s, seq[-1], cut, length)
    if other is None:
        return "other history", None
    self_time = c.start + own[1]
    rate = c.start + (own[1] + other[1]) / 2

    def synth(steps):
        beats = other[0] + steps * other[1]
        beats = beats[beats > cut]
        assert len(beats)
        next_beat = beats[np.argmin(abs(beats - self_time))]
        return 0.5 * (self_time + next_beat)

    joint = synth(np.arange(1, 26))
    placebo = synth(np.arange(26) + 0.5)
    return "scored", np.array([self_time, rate, placebo, joint])


def sequences(ss, st, length):
    cnt = Counter()
    errors = []
    for s in ss:
        for i, c in enumerate(s.wear):
            stage = st.stage(c.tag, c.start)
            if stage == "unknown":
                continue
            kind = "down" if stage == "descent" else "other"
            status, p = forecast(s, c, length)
            if p is None:
                cnt[kind, status] += 1
                continue
            if (
                i + 1 == len(s.wear)
                or s.wear[i + 1].rec != c.rec
                or s.wear[i + 1].start > c.start + 10.15
            ):
                cnt[kind, "no follow-up"] += 1
                continue
            cnt[kind, "scored"] += 1
            errors.append((kind, c.tag, np.abs(p - s.wear[i + 1].start)))
    print("next start", length, "waits", dict(sorted(cnt.items())))
    for kind in ["down", "other"]:
        dates = sorted({tag for stage, tag, e in errors if stage == kind})
        print(
            kind,
            "scored cases",
            [
                (d, sum(tag == d and stage == kind for stage, tag, e in errors))
                for d in dates
            ],
        )
        if not dates:
            continue
        for cap in (2.0, np.inf):
            groups = defaultdict(list)
            for tag in dates:
                e = np.stack([e for k, t, e in errors if k == kind and t == tag])
                groups[st.group[tag]].append(np.minimum(e, cap).mean(axis=0))
            err = np.stack([np.mean(e, axis=0) for e in groups.values()])
            print(
                "  cap",
                cap,
                "mean seconds own, pace only, shifted, joint",
                np.mean(err, axis=0).round(5),
            )
            for i, name in enumerate(["own", "pace", "shifted"]):
                print("   ", name, interval(err[:, i] - err[:, 3]))


def main(root):
    check(root)
    st = Stages()
    ss = roster(calls(root))
    for length in (2, 1):
        density(ss, st, length)
        sequences(ss, st, length)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
