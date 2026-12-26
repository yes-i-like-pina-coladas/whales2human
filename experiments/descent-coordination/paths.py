"""Two-clock audit and receiver-offset sensitivity on reciprocal annotations."""

from collections import Counter
import itertools
from pathlib import Path
import sys
import numpy as np
from records import Stages, calls, check, roster, pairs, PRIMARY
from context import Sensor
from geometry import score, closest, TOL, STEP

FINE = 0.00005


def similar(a, b):
    return (
        min(a.n, b.n) >= 4
        and a.complete
        and b.complete
        and a.n == b.n
        and all(abs(x - y) <= 0.002 + TOL for x, y in zip(a.gaps, b.gaps))
    )


def counterparts(by, st, pp):
    for tag in PRIMARY:
        primary = [(w, o) for s, w, o in pp if s.tag == tag]
        for tag2 in sorted(k for k in by if k != tag and st.date[k] == st.date[tag]):
            links = [
                (a, b) for a, b in itertools.product(by[tag], by[tag2]) if similar(a, b)
            ]
            if not links:
                print(tag, tag2, "no links")
                continue
            mode, votes = Counter(
                round(b.start - a.start) for a, b in links
            ).most_common(1)[0]
            print(
                tag,
                tag2,
                "near candidates",
                len(primary),
                "links, modal offset, votes",
                len(links),
                mode,
                votes,
                end=" ",
            )
            if votes < 5:
                print("no clock")
                continue
            used = Counter(x.line for link in links for x in link)
            bad = set(c.line for x, y in links if x.wearer and y.wearer for c in [x, y])
            unique = {x.line: y for x, y in links if used[x.line] == used[y.line] == 1}

            def both(delta):
                candidates = {
                    k: v
                    for k, v in unique.items()
                    if abs(
                        v.start
                        - next(x.start for x in by[tag] if x.line == k)
                        - mode
                        - delta
                    )
                    <= 1.5
                }
                return [
                    (w, o, candidates[w.line], candidates[o.line])
                    for w, o in primary
                    if w.line in candidates and o.line in candidates
                ]

            print(
                "unique",
                len(unique),
                "both, decoys ±30s",
                *[len(both(q)) for q in (0, -30, 30)],
            )
            for w, o, u, v in both(0):
                reciprocal = (
                    not u.wearer
                    and v.wearer
                    and w.line not in bad
                    and v.line not in bad
                )
                yield w, o, u, v, reciprocal


def drift(a, b, rate):
    x = np.sort(a)
    d = np.sort(b) - x
    return 0.5 * np.max(abs(d[:, None] - d) - rate * abs(x[:, None] - x)) * 1000


def paths(a, b, c, d):
    x = sorted(a.t + b.t)
    y = sorted(c.t + d.t)
    out = []
    for v in (0.006, 0.012):
        removes = min(
            drift(np.delete(x, i), np.delete(y, j), v)
            for i, j in itertools.product(range(len(x)), range(len(y)))
        )
        out.append([drift(a.t, c.t, v), drift(b.t, d.t, v), drift(x, y, v), removes])
    return np.array(out)


def valid(a, b, z, radius=0):
    length = np.minimum(a[-1], b[-1] + z) - np.maximum(0, z)
    clear = closest(a, b[None, :] + z[:, None])
    return (length >= 0.1 + radius - TOL) & (clear > 0.002 + radius + TOL)


def allowed(a, b, ref):
    offsets = ref + np.arange(-6001, 6002) * FINE
    z = offsets[(abs(offsets) < 0.15 - TOL) & (abs(offsets) > TOL)]
    y = score(a, b, z)
    good = valid(a, b, z) & np.isfinite(y)
    z, y = z[good], y[good]
    win = np.zeros(len(z), bool)
    # A 50 us lattice consists of five interleaved 250 us lattices.
    key = np.column_stack(
        [np.sign(z), np.floor(abs(z) / 0.05 + TOL), np.rint((z - ref) / FINE) % 5]
    )
    for k in np.unique(key, axis=0):
        use = np.all(key == k, axis=1)
        if sum(use) >= 25:
            win[use] = y[use] >= np.sort(y[use])[::-1][(sum(use) - 1) // 10] - TOL
    return z, win


def recorded(a, b, d):
    z = d + STEP * np.arange(-200, 201)
    q = np.floor(abs(z) / 0.05 + TOL) == np.floor(abs(d) / 0.05 + TOL)
    z = z[q & (d * z > 0) & valid(a, b, z)]
    if not len(z) or np.min(abs(z - d)) > TOL:
        return None
    y = score(a, b, z)
    return sum(y > y[np.argmin(abs(z - d))] + TOL), len(z)


def entire(a, b, left, right):
    """Prove that every eligible true offset in [left,right] misses the top tenth.

    Subdivide the interval within each signed bin. Outside the collision region
    both memberships and participating gap counts are unchanged at this scale.
    Each triangular score is Lipschitz with constant 2/minimum gap.
    """
    K = 2 / min(min(np.diff(a)), min(np.diff(b)))
    for k in range(-3, 3):
        lower, upper = k * 0.05, (k + 1) * 0.05
        lower_edge, h = max(left, lower), min(right, upper)
        if lower_edge > h:
            continue
        edges = np.linspace(lower_edge, h, 2 + int((h - lower_edge) / FINE))
        for lo, hi in zip(edges, edges[1:]):
            middle = 0.5 * (lo + hi)
            r = (hi - lo) / 2
            if closest(a, b[None, :] + middle)[0] < 0.002 - r - TOL:
                continue
            claim = score(a, b, np.array([middle]))[0]
            if not np.isfinite(claim):
                return False
            moves = STEP * np.arange(-200, 201)
            z = middle + moves[(lo + moves > lower + TOL) & (hi + moves < upper - TOL)]
            z = z[valid(a, b, z, r + 2 * TOL)]
            if sum(score(a, b, z) > claim + 2 * K * r + 1e-8) < 20:
                return False
    return True


def geometry(w, o, u, v):
    d1 = o.start - w.start
    d2 = v.start - u.start
    print("relative onset at A and B ms", np.round(1000 * np.array([d1, d2]), 5))
    for a, b in [(w, o), (u, v)]:
        assert not (
            a.n == b.n and all(abs(x - y) <= 0.01 for x, y in zip(a.gaps, b.gaps))
        )
        z, win = allowed(a.rel, b.rel, d1)
        delta = (min(abs(z[win] - d1)) * 1000) if win.any() else np.inf
        print(
            "view",
            a.tag,
            "strictly better, grid size recorded",
            recorded(a.rel, b.rel, b.start - a.start),
            "nearest success to tag A, ms",
            round(delta, 4),
        )
        for radius in (0, 5, 10, 20):
            for err in (0, 0.002):
                low = d2 - 2 * radius / 1450 - err
                high = d1 + 2 * radius / 1450 + err
                if high < low:
                    print("empty", radius, err)
                    continue
                q = (z >= low - TOL) & (z <= high + TOL)
                found = sum(win & q)
                cert = "—" if found else entire(a.rel, b.rel, low, high)
                print(
                    radius,
                    err * 1000,
                    "ms bounds",
                    np.round([1000 * low, 1000 * high], 3),
                    "hits",
                    found,
                    "of",
                    sum(q),
                    "continuous exclusion",
                    cert,
                )


def main(root):
    check(root)
    st = Stages()
    by = calls(root)
    pp = pairs(roster(by))
    matched = list(counterparts(by, st, pp))
    print("matched, reciprocal", len(matched), sum(x[-1] for x in matched))
    tags = sorted({c.tag for w, o, u, v, k in matched if k for c in [w, v]})
    sensors = {
        tag: Sensor(file, st.wear[tag])
        for tag, file in check(root, sensors=tags).items()
    }
    print(
        "lines, descent label, reciprocal. 6/12 ms/s: first, second, pooled, best after omitting one per view"
    )
    for w, o, u, v, ok in matched:
        print(
            (w.line, o.line, u.line, v.line),
            st.stage(w.tag, w.start),
            ok,
            paths(w, o, u, v).round(5).tolist(),
        )
        if not ok:
            continue
        for c in (w, v):
            p = sensors[c.tag].before(c.start)
            print(
                c.tag,
                "wearer phase",
                st.stage(c.tag, c.start),
                "prior depth / slope",
                np.round(p[:2], 3),
            )
        geometry(w, o, u, v)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
