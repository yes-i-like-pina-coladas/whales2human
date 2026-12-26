"""Internal-pulse timing flags for audit. They do not label false positives."""

from pathlib import Path
import sys
import numpy as np
from records import Stages, calls, check, roster, pairs, stereo_files, SEVEN
from geometry import assemble, interval
from onset import by_date, row_data, fit


def period(c):
    values = [v for v in c.ipi if 1 <= v <= 6]
    return np.median(values) / 1000 if values else np.nan


def flag(source, target, offset, tolerance=0.00035, phase=0):
    """Output columns are first, later and any mark of the receiving label."""
    lag = (
        target.rel[None, None, :, None]
        + offset[:, None, None, None]
        - source.rel[None, :, None, None]
    )
    pulses = period(source) * (np.arange(1, 6) + phase)
    hits = np.any(abs(lag - pulses) <= tolerance + 1e-10, axis=(1, 3))
    return np.column_stack(
        (hits[:, 0], np.any(hits[:, 1:], axis=1), np.any(hits, axis=1))
    )


def sensitivity(ps, tolerance, phase):
    observed = []
    expected = []
    for p in ps:
        a = flag(p.w, p.o, p.offsets, tolerance, phase)
        b = flag(p.o, p.w, -p.offsets, tolerance, phase)
        vals = np.column_stack([a, b])
        observed.append(vals[p.actual])
        expected.append(vals.mean(axis=0))
    u, v = np.array(observed), np.array(expected)
    print("tol ms, phase", round(1000 * tolerance, 2), phase)
    for name, q in [
        ("down", np.array([p.down for p in ps])),
        ("other", np.array([not p.down for p in ps])),
        ("all", np.ones(len(ps), bool)),
    ]:
        print(name, sum(q), u[q].sum(axis=0), v[q].sum(axis=0).round(3))
    if tolerance == 0.00035 and phase == 0:
        names = sorted({p.group for p in ps})
        groups = []
        for group in names:
            keep = np.array([p.group == group for p in ps])
            print(group, sum(keep), u[keep].sum(axis=0), v[keep].sum(axis=0).round(3))
            groups.append((u[keep] - v[keep]).mean(axis=0))
        for label, sample in zip(
            ["wearer→other", "other→wearer"], np.array(groups).T[[2, 5]]
        ):
            print(label, "any", interval(sample))


def censor(by, st, ids):
    new = {k: [c for c in seq if c.line not in ids] for k, seq in by.items()}
    ss = roster(new)
    rows = row_data(ss, st)
    print("deleting other lines", len(ids), "remaining near", len(pairs(ss)))
    for ctrl in ["published", "block1"]:
        z = by_date(rows, ctrl)
        print(ctrl, len(z), sum(z.values()).round(5), round(fit(list(z.values())), 5))


def report(root):
    check(root)
    st = Stages()
    by = calls(root)
    ss = roster(by)
    ps = assemble(by, st)
    print("first later any × wearer→other then reverse")
    for tol, phase in ((0.00035, 0), (0.00015, 0), (0.00050, 0), (0.00035, -0.5)):
        sensitivity(ps, tol, phase)
    hits = []
    clips = stereo_files(by)
    for s, w, o in pairs(ss):
        z = np.array([o.start - w.start])
        a = flag(w, o, z)[0]
        b = flag(o, w, -z)[0]
        if a[2] or b[2]:
            print(
                s.tag,
                w.line,
                o.line,
                "first & later",
                a[:2].astype(int),
                b[:2].astype(int),
                "stereo" if w.line in clips and o.line in clips else "-",
            )
            hits.append((s, w, o, a, b))
    # Check all earlier wearer's marks, including omitted stretches and near pairs.
    near = {o.line for s, w, o in pairs(ss)}
    eligible = [o for s in ss for o in s.other]
    table = []
    for tag in {s.tag for s in ss}:
        earlier = [(t, period(w)) for w in by[tag] if w.wearer for t in w.t]
        for c in eligible:
            if c.tag != tag:
                continue
            lags = [(c.start - t, dt) for t, dt in earlier if 0 < c.start - t <= 0.03]
            hit = any(
                min(abs(t - np.arange(1, 6) * dt)) <= 0.00035 + 1e-10 for t, dt in lags
            )
            table.append((c, c.line in near, len(lags) > 0, hit))
    for label, q in [("all", table), ("near", [x for x in table if x[1]])]:
        print(
            "first mark",
            label,
            len(q),
            "preceded ≤30ms",
            sum(x[2] for x in q),
            "matches",
            sum(x[3] for x in q),
            "matched rows",
            sorted(c.line for c, n, g, h in q if h),
        )
    for name, ids in [
        ("first, all preceding", [c.line for c, n, g, h in table if h]),
        ("wearer→other any", [o.line for s, w, o, a, b in hits if a[2]]),
        ("either direction any", [o.line for s, w, o, a, b in hits]),
        ("three strongly reconstructed tails", [43, 136, 189]),
    ]:
        print(
            name,
            "in original seven",
            sum(c.line in ids and c.tag in SEVEN for c in eligible),
        )
        censor(by, st, ids)


if __name__ == "__main__":
    report(Path(sys.argv[1]))
