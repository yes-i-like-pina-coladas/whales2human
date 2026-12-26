"""Search and then predict. The time of an injection is used for scoring only."""

from pathlib import Path
import sys
import numpy as np
from field import Audio
from chain import target, eligible, segments, MS, long_score
from chain_plants import add
from self_plants import echo
from tails import ANCHOR, snippets, alignment, leave_one, spatial_model
from prediction import Bank


def scan(y, h, refs):
    return np.array([long_score(y, refs, a) for a in (h, -1, -2)]).transpose(2, 0, 1)


def threshold(background, down, train):
    assert np.any(train & down)
    return np.maximum(
        np.percentile(background[train], 95, axis=0),
        np.percentile(background[train & down], 95, axis=0),
    )


def decision(y, pred, parent, probe, reading, cut):
    at = reading[:, 0].astype(int)
    scores = reading[:, 1]
    if np.ptp(at) > 42 or not np.all(scores > cut):
        return np.zeros(3, dtype=bool)
    residual = y - pred
    weak = probe.evaluate(residual, at[0])
    rival = parent.evaluate(residual, at[0])
    return np.r_[True, weak > np.maximum(0, rival)]


def main(root):
    data = Audio(root)
    u, k, off, refs, _ = target(data)
    pred = leave_one(u, alignment(u), 3)
    level = abs((u[3] - pred)[k]).sum()
    refs = np.concatenate(
        [refs] + [snippets(data, data.cs[i])[0][:2] for i in [134, 138]]
    )
    bank = [Bank(r) for r in refs]
    controls = []
    for c in eligible(data):
        z, _ = segments(data, c)
        up = alignment(z)
        for j, x in enumerate(z):
            h = spatial_model(z, j)
            controls.append((c, x, leave_one(z, up, j), h, scan(x, h, refs)))
    ids = np.array([c.line for c, *_ in controls])
    rec = np.array([c.rec for c, *_ in controls])
    down = np.array([data.st.stage(c.tag, c.start) == "descent" for c, *_ in controls])
    here = rec == data.cs[137].rec
    bg = np.array([q[:, :, -1] for *_, q in controls])
    print(
        "control windows and calls",
        len(ids),
        len(set(ids)),
        "same recording",
        here.sum(),
        len(set(ids[here])),
    )
    real = scan(u[3], spatial_model(u, 3), refs[:2])
    parent = Bank(pred)
    for label, mask in [("all", ids >= 0), ("other recording", ~here)]:
        cuts = threshold(bg, down, mask)
        for r, q in enumerate(real):
            result = decision(u[3], pred, parent, bank[r], q, cuts[r])
            print(
                label,
                r + 1,
                "ms after start",
                ((q[:, 0] - off) / MS).round(5),
                "scores",
                q[:, 1].round(5),
                "limits",
                cuts[r].round(5),
                "scan, scalar, filter",
                result,
            )
    rng = np.random.default_rng(250326)
    outcome = np.zeros((len(ids), 6, 4, 3), bool)
    for i, (_, x, p, h, base) in enumerate(controls):
        parent = Bank(p)
        cut = threshold(bg, down, ids != ids[i])
        pos = ANCHOR + rng.integers(5 * MS, 20 * MS + 1)
        b = echo(x, 1.022)
        color = b + 0.5 * np.pad(b[:-4], ((4, 0), (0, 0)))
        v = [x, add(x, b, pos, level), add(x, color, pos, level)]
        checks = [base] + [scan(y, h, refs) for y in v[1:]]
        for r, probe in enumerate(bank):
            for j, (y, test) in enumerate(zip(v, checks)):
                outcome[i, r, j] = decision(y, p, parent, probe, test[r], cut[r])
            y = add(x, refs[r ^ 1], pos, level)
            read = scan(y, h, refs[r : r + 1])[0]
            if np.all(abs(read[:, 0] - pos) <= 42):
                outcome[i, r, 3] = decision(y, p, parent, probe, read, cut[r])
    print(
        "columns none, stretch, colored stretch (any call), genuine (all positions within 0.35 ms)"
    )
    for f, line in enumerate((136, 134, 138)):
        print("probe pair", line)
        for m, name in enumerate(["scan", "scalar", "filter"]):
            trial = outcome[:, 2 * f : 2 * f + 2, :, m]
            for label, mask in [
                ("all", ids >= 0),
                ("down", down),
                ("other", ~down),
                ("same rec", here),
            ]:
                print(" ", name, label, 2 * mask.sum(), trial[mask].sum(axis=(0, 1)))
            by_train = np.array(
                [trial[ids == k].any(axis=(0, 1)) for k in sorted(set(ids))]
            )
            rate = trial.mean(axis=(0, 1))
            print(
                "  trains",
                len(by_train),
                by_train.sum(axis=0),
                "both targets",
                rate[-1] >= 0.80 and rate[:-1].max() <= 0.05,
            )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
