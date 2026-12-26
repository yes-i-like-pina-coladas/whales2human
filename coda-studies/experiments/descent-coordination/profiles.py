"""Does repetition of the whole click profile support either acoustic path?"""

from collections import Counter
import sys
from pathlib import Path
import numpy as np
from scipy.ndimage import shift, gaussian_filter1d
from field import Audio, keystr
from tails import peak
from acoustics import FS, assess, group_key, delay_scores, measure, extract
from local import local
from plant import anchors

SAMPLES = 1560
SCHEDULE = np.array([0, 0.045, 0.109, 0.173, 0.266, 0.350, 0.423, 0.534])
IS_W = np.array([True, False, True, False, True, True, False, True])


def profiles(y, locations, r):
    center = np.array([peak(y, k, r) for k in locations])
    p = np.stack([y[i - 48 : i + 1512] for i in center])
    return p, center, delay_scores(np.stack([y[i - 120 : i + 120] for i in center]))[0]


def similarity(x, y):
    def norm(z):
        return z / np.maximum(np.sqrt(np.sum(z * z, axis=(1, 2), keepdims=True)), 1e-14)

    x, y = norm(x), norm(y)

    def energy(x):
        return np.sqrt(np.sum(x.reshape(len(x), 65, -1) ** 2, axis=2))

    e = energy(x) @ energy(y).T
    # Zero-padded linear alignment. Shift both channels together.
    pad = np.pad(y, ((0, 0), (18, 18), (0, 0)))
    sim = np.full((len(x), len(y)), -np.inf)
    for k in range(37):
        c = x.reshape(len(x), -1) @ pad[:, k : k + SAMPLES].reshape(len(y), -1).T
        sim = np.maximum(sim, c)
    return (e + sim) / 2


class Reference:
    def __init__(self, data):
        self.data = data
        self.store = {}
        self.avail = list(data.refs)
        for i in self.avail:
            c = data.cs[i]
            raw, y = data.read(c)
            positions = [data.index(c, t) for t in c.t]
            ok = measure([extract(raw, y, k) for k in positions]).valid
            assert sum(ok) == len(data.refs[i].valid)
            for r in (42, 240):
                self.store[i, r] = profiles(y, positions, r)[0][ok]

    def compare(self, x, rec, t, omit=(), r=240, past=False):
        references = [self.data.cs[i] for i in self.avail if i not in omit]
        refs = [
            c
            for c in references
            if c.rec == rec and abs(c.start - t) < 30 and (not past or c.end < t)
        ]
        if len(set(c.wearer for c in refs)) < 2:
            return None, None
        z = similarity(x, np.concatenate([self.store[c.line, r] for c in refs]))
        sims = [[], []]
        i = 0
        for c in refs:
            n = len(self.store[c.line, r])
            sims[int(c.wearer)].append(
                np.sort(z[:, i : i + n], axis=1)[:, -2:].mean(axis=1)
            )
            i += n
        a, b = [np.max(v, axis=0) for v in sims]
        return b > a, np.column_stack([a, b])


def alter(raw, switch):
    y = -0.5 * gaussian_filter1d(raw, 1.0, axis=0)
    if switch:
        y[216:] += 0.32 * raw[:-216]
    y[:, 1] = shift(y[:, 1], 15e-6 * FS, order=3)
    return y


def challenge(data, ref):
    scores = []
    combos = anchors(data)
    for j, k, clear in combos:
        c = data.cs[j]
        omit = [j, k]
        sub = []
        for r in (240, 42):
            x = np.empty((8, SAMPLES, 2))
            x[IS_W] = ref.store[j, r][:5]
            x[~IS_W] = ref.store[k, r][:3]
            y, _ = ref.compare(x, c.rec, c.start, omit, r)
            assert y is not None
            sub.append(np.array_equal(y, IS_W))
        assert np.all(IS_W[[0, 2, 4, 5, 7]])
        for label in ("mixture", "copy", "switch"):
            if label == "mixture":
                seq = x.copy()
                seq[IS_W] = ref.store[j, 240][:5]
                seq[~IS_W] = ref.store[k, 240][:3]
                raw = np.empty((8, *data.raw[j].shape[1:]))
                raw[IS_W] = data.raw[j][:5]
                raw[~IS_W] = data.raw[k][:3]
            else:
                seq = ref.store[j, 240][np.arange(8) % data.cs[j].n]
                raw = data.raw[j][np.arange(8) % data.cs[j].n]
                for i in np.flatnonzero(~IS_W):
                    seq[i] = alter(seq[i], label == "switch")
                    raw[i] = alter(raw[i], label == "switch")
            y, _ = ref.compare(seq, c.rec, c.start, omit)
            plus = 3 <= int(sum(y)) <= 5
            from acoustics import filtered

            f = filtered(raw.reshape(-1, 2)).reshape(raw.shape)
            m = measure(list(zip(raw, f)))
            base = assess(m, SCHEDULE, [])
            vote = local(m, SCHEDULE, base, None)
            combined = plus and vote["pair"] and group_key(y) == base["A"]
            result = np.array_equal(y, IS_W) if label == "mixture" else plus
            scores.append(
                (
                    label,
                    clear,
                    c.rec,
                    result,
                    bool(combined and result),
                    sub[1] if label == "mixture" else False,
                )
            )
    for label in ("mixture", "copy", "switch"):
        print(label, "N, profile, with local gates, ±.35 ms (positive arm only)")
        rows = [z for z in scores if z[0] == label]
        for kind in ["all", "clear", *sorted(set(r[2] for r in rows))]:
            sub = [
                q[3:]
                for q in rows
                if kind == "all" or (kind == "clear" and q[1]) or kind == q[2]
            ]
            print(kind, len(sub), np.sum(sub, axis=0))
    counts = Counter()
    for i in ref.avail:
        c = data.cs[i]
        if len(ref.store[i, 240]) != c.n:
            counts["partial"] += 1
            continue
        counts["seen"] += 1
        y, _ = ref.compare(ref.store[i, 240], c.rec, c.start, [i])
        if y is None:
            continue
        counts["available"] += 1
        counts["exact"] += int(np.all(y == c.wearer))
        if c.n >= 6:
            counts["six-plus"] += 1
            counts["spurious"] += int(min(sum(y), sum(~y)) >= 3)
    print("isolated", dict(counts))


def rolekey(y):
    return keystr(None if y is None else list(map(int, y)))


def real(data, ref):
    cnt = Counter()
    for w, o in data.candidates():
        s = data.readpair(w, o)
        t = s["t"]
        role = np.array([p in w.t for p in t])
        cnt["all"] += 1
        if min(np.diff(t)) < 0.016:
            print(w.line, o.line, "too close")
            continue
        options = []
        for a in [w, o]:
            _, y = data.read(a)
            indices = np.array([data.index(a, v) for v in t])
            margin = min(indices[0], len(y) - indices[-1])
            if margin > 1800:
                options.append((margin, -a.line, y, indices))
        if not options:
            print(w.line, o.line, "no crop")
            continue
        _, _, y, indices = max(options, key=lambda b: b[:2])
        cnt["eligible"] += 1
        print(
            w.line,
            o.line,
            "wearer=1",
            rolekey(role),
            "predictions [all, earlier], varying peak radius",
        )
        for r in (240, 42):
            x, pos, delay = profiles(y, indices, r)
            choices = []
            for past in [False, True]:
                guess, sim = ref.compare(x, w.rec, t[0], r=r, past=past)
                choices.append(rolekey(guess))
                if guess is not None:
                    cnt[r, past, "n"] += 1
                    cnt[r, past, "correct"] += int(np.array_equal(guess, role))
                    vote = local(s["p"], s["t"], s, s["truth"])
                    cnt[r, past, "combined"] += int(
                        np.array_equal(guess, role) and vote["success"]
                    )
                if w.line == 143:
                    print(
                        "  scores",
                        r,
                        past,
                        "vs other and wearer",
                        sim.round(3).tolist() if sim is not None else "—",
                    )
            print("  radius", r, *choices)
            if w.line == 143:
                print("  shift / us", np.round((pos - indices) * 1e6 / FS, 2))
                print("  channel lag us NCC & PHAT", delay.round(2).tolist())
                for k in (0, 1):
                    q = delay[role == k]
                    print(
                        "   role",
                        k,
                        "min, max, median",
                        np.round(
                            [q.min(axis=0), q.max(axis=0), np.median(q, axis=0)], 2
                        ).tolist(),
                    )
    print("summary all, eligible", cnt["all"], cnt["eligible"])
    for r in (240, 42):
        for past in (False, True):
            print(
                "radius",
                r,
                "past only",
                past,
                "available, correct, combined",
                [cnt[r, past, k] for k in ("n", "correct", "combined")],
            )


def main(root):
    data = Audio(root)
    ref = Reference(data)
    challenge(data, ref)
    real(data, ref)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
