"""Can a projected half-cycle improve the fourth-click forecast?"""

from pathlib import Path
import sys
import numpy as np
from geometry import assemble, interval, weights
from records import PRIMARY, Stages, calls, check, screened

CONTROLS = ("own model", "last interval", "beat", "away")


def model(by, st):
    cache = {}
    for tag in PRIMARY:
        for role in [True, False]:
            key = (st.group[tag], role)
            if key in cache:
                continue
            train = [
                r
                for t in PRIMARY
                if st.group[t] != key[0]
                for r in screened(by[t])[0]
                if r.complete and r.n >= 4 and r.wearer == role
            ]
            assert len(train) >= 25
            x = np.array([r.gaps[:3] for r in sorted(train, key=lambda r: r.line)])
            cache[key] = (np.log(x[:, :2]), x[:, 2] / x[:, 1])
    return cache


def own_estimator(first_three, train):
    x, ratio = train
    g = np.diff(first_three)
    idx = np.argsort(np.sum((x - np.log(g)) ** 2, axis=1), kind="stable")[:25]
    return np.median(ratio[idx]) * g[1]


def nearest_pos(anchor, period, target, phase):
    # Time in seconds relative to the focal third click.
    k = max(0, int(np.floor((target - anchor) / period - phase)))
    c = anchor + (k + phase) * period
    return c if c > 0 and target - c <= c + period - target else c + period


def forecast(first_three, other, train, margin):
    t = first_three[2]
    base = own_estimator(first_three, train)
    last = t - first_three[1]
    obs = np.array([v - t for v in other if v <= t - margin])
    ok = len(obs) >= 2 and obs[-1] >= -0.5
    delta = beat = 0.0
    if ok:
        period = np.median(np.diff(obs[-3:]))
        delta = 0.25 * (nearest_pos(obs[-1], period, base, 0.5) - base)
        beat = 0.25 * (nearest_pos(obs[-1], period, base, 0) - base)
    return ok, 1000 * np.array([base, last, base + beat, base - delta, base + delta])


def samples(ps, library, margin):
    for p in ps:
        for f, b in ((p.w, p.o), (p.o, p.w)):
            if len(f.t) < 4:
                continue
            ok, est = forecast(f.t[:3], b.t, library[p.group, f.wearer], margin)
            yield p, ok, est, 1000 * (f.t[3] - f.t[2])


def average(rows, down=True, contrast=False):
    by = {}
    for i, (p, *_) in enumerate(rows):
        by.setdefault((p.w.line, p.o.line), []).append(i)
    ps = [rows[v[0]][0] for v in by.values()]
    w = np.zeros((len(by), len(rows)))
    for i, cols in enumerate(by.values()):
        w[i, cols] = 1 / len(cols)
    g, a = weights(ps, down, contrast)
    return g, a @ w


def simulate(rows):
    rng = np.random.default_rng(247025)
    u = average(rows)[1].mean(axis=0)
    estimates = np.stack([r[2] for r in rows])
    for gain in [0, 1, 2]:
        means = estimates[:, 0] + gain * (estimates[:, -1] - estimates[:, 0])
        y = rng.normal(means, 10, size=(5000, len(rows)))
        mae = np.abs(y[:, :, None] - estimates[None, :, :])
        ae = np.einsum("ijk,j->ik", mae, u)
        d = ae[:, :-1] - ae[:, [-1]]
        print(
            "sim",
            gain,
            "mean gains",
            np.round(np.mean(d, axis=0), 3),
            "all >0/10",
            *(int(np.sum(np.min(d, axis=1) > a)) for a in [0, 10]),
            "of 5000",
        )


def summary(rows, detail):
    allp = np.stack([r[2] for r in rows])
    ae = np.abs(allp - np.array([r[3] for r in rows])[:, None])
    diff = ae[:, :-1] - ae[:, [-1]]
    bound = np.abs(allp[:, -1] - allp[:, 0])
    assert np.all(np.abs(diff[:, 0]) <= bound + 1e-8)
    for name, args in [
        ("descent", (True, False)),
        ("other", (False, False)),
        ("difference", (True, True)),
    ]:
        g, m = average(rows, *args)
        if not len(g):
            print(name, "empty")
            continue
        if not args[1]:
            keep = m.sum(axis=0) > 0
            use = keep & np.array([r[1] for r in rows])
            print(
                name,
                "N",
                int(keep.sum()),
                "use",
                int(use.sum()),
                "win/loss on use",
                int(sum(diff[use, 0] > 1e-8)),
                int(sum(diff[use, 0] < -1e-8)),
                "G",
                len(g),
                "mean AE ms",
                np.round((m @ ae).mean(axis=0), 4),
                "max gain vs own",
                round((m @ bound).mean(), 4),
            )
        for i, k in enumerate(CONTROLS):
            if (detail and name == "descent") or (name != "other" and i == 0):
                print(name, k, interval(m @ diff[:, i]))
        if detail and name == "descent":
            print("by group", *zip(g, (m @ diff[:, 0]).round(4).tolist()))


def main(root):
    check(root)
    st = Stages()
    by = calls(root)
    ps = assemble(by, st)
    library = model(by, st)
    print("MAEs ordered", *CONTROLS, "gap center")
    print(
        "library min max",
        min(len(r) for x, r in library.values()),
        max(len(r) for x, r in library.values()),
    )
    for margin in [0.05, 0, 0.1]:
        rows = list(samples(ps, library, margin))
        print("margin seconds", margin, "all completed fourth clicks")
        summary(rows, True)
        print("updated only")
        summary([r for r in rows if r[1]], False)
        if margin == 0.05:
            simulate(rows)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
