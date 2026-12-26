"""Screen references matched to nearly the same nonreference arrival.
William A. Watkins Collection, courtesy of the New Bedford Whaling Museum and WHOI.
"""

import argparse
import csv
import gzip
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path


# Units are microseconds in this module.
def collisions(points, sign, tolerance=100):
    """Yield (track, reference, partner) pairs. No waveform or answer labels needed."""
    if sign not in (-1, 1):
        raise ValueError("specify which member is reference")
    mapped = sorted((t + sign * d, t, j) for t, d, j in points)
    for i, (p, t, j) in enumerate(mapped):
        q = i + 1
        while q < len(mapped) and mapped[q][0] - p <= tolerance:
            k, v, h = mapped[q]
            if j != h and abs(t - v) >= 1000:
                yield (j, t, p), (h, v, k)
            q += 1


def index(pairs):
    by = defaultdict(lambda: defaultdict(set))
    for (j, t, p), (h, v, k) in pairs:
        by[j, t][h].add(v)
        by[h, v][j].add(t)
    return by


def warning(track, times, by):
    count = Counter(k for t in times for k in by.get((track, t), {}))
    return max(count.values(), default=0) >= max(3, (len(times) + 1) // 2)


def within(tracks, by):
    for (a, x), (b, y) in combinations(tracks, 2):
        if a == b:
            continue
        left = {t for t in x if by.get((a, t), {}).get(b, set()).intersection(y)}
        right = {v for v in y if by.get((b, v), {}).get(a, set()).intersection(x)}
        if min(len(left), len(right)) >= 3:
            return True
    return False


def train_check(tracks, by):
    return any(warning(i, ts, by) for i, ts in tracks) or within(tracks, by)


def read_table(path):
    with gzip.open(path, "rt") if path.suffix == ".gz" else path.open() as f:
        return [
            (round(float(r["t_s"]) * 1e6), round(float(r["delay_ms"]) * 1000), int(r["source"]))
            for r in csv.DictReader(f)
        ]


def local_flag(now, history):
    from echo import TOL, compare, gaps, mode, veto
    from records import MS, S

    # now in A,B,C order. history includes past, cue, and all track detections.
    a = now[0].t
    for x, y in combinations(now, 2):
        u, v = ([t for t in history[m.who] if a - 30 * S <= t < a] for m in (x, y))
        train = mode(gaps(u, v))
        if train is not None:
            lag = train[0]
            cut = [t for t in x.clicks if t + lag - TOL >= a + 10 * MS]
            if veto(compare(cut, history[y.who], lag, TOL), len(cut)):
                return True
    return False


def audit(out, panels, annotations, channels):
    from corroborate import locate
    from echo import SHIFTS
    from partner import US, closest
    from records import S
    from watkins import check

    for name, file in sorted(check().items()):
        short, trios, tracks = panels[name]
        history = defaultdict(list)
        for z in tracks:
            history[z.who].extend(z.clicks)
        placements = []
        assigned = []
        oriented = {"90040_12": -1, "90040_34": 1}.get(name)
        if oriented:
            placements, _ = locate(tracks, annotations)
            ch = channels[:2] if name.endswith("_12") else channels[2:]
            ref, other = [list(map(lambda t: round(float(t) * 1e6), ts)) for ts in ch[::oriented]]
        for x in short:
            assigned.append((x.who, {t // US for t in x.clicks}))
        lookup = dict(zip(short, assigned))
        points = read_table(file)
        for sign in (-1, 1):
            for tol in (100, 500):
                pairs = list(collisions(points, sign, tol))
                by = index(pairs)
                flagged = {x for x in short if warning(*lookup[x], by)}
                n = Counter()
                for abc in trios:
                    a, b, c = abc
                    prior = any(x.who == c.who and x.t <= a.t <= x.end for x in tracks)
                    occupied = prior or any(a.t <= v <= b.t for v in history[c.who])
                    delay = local_flag(abc, history)
                    trio = within([lookup[z] for z in abc], by)
                    bad = any(x in flagged for x in abc)
                    n["member"] += bad
                    n["between"] += trio
                    n["either"] += bad or trio
                    n["remaining"] += not (occupied or delay or bad or trio)
                for t, dt in placements:
                    at = [x for x in short if abs(x.t / S - t) <= 0.05]
                    complete = [
                        x
                        for x in at
                        if x.n == len(dt)
                        and all(abs((b - x.t) / S - h) <= 0.002 for b, h in zip(x.clicks, dt))
                    ]
                    n["timed"] += bool(at)
                    n["timed_flag"] += any(x in flagged for x in at)
                    n["exact"] += bool(complete)
                    n["exact_flag"] += any(x in flagged for x in complete)
                cols = "member between either remaining timed timed_flag exact exact_flag"
                out.put(
                    "flag_cost",
                    "table sign supported tolerance_us short train_flags trios " + cols,
                    name,
                    sign,
                    None if oriented is None else sign == oriented,
                    tol,
                    len(short),
                    len(flagged),
                    len(trios),
                    *(
                        n[k]
                        if k in ("member", "between", "either", "remaining") or placements
                        else None
                        for k in cols.split()
                    ),
                )
                if sign == oriented and tol == 100:
                    for spacing in (1000, 15000, 20000):
                        sample = [
                            (t, u, p, q) for (j, t, p), (k, u, q) in pairs if abs(t - u) >= spacing
                        ]
                        for res in (500, 1000):
                            first = last = 0
                            links = Counter()
                            for t, u, p, q in sample:
                                v, w = closest(ref, t), closest(ref, u)
                                two = v != w and abs(v - t) <= res and abs(w - u) <= res
                                first += two
                                for shift in (0, *SHIFTS):
                                    a, b = p + 1000 * shift, q + 1000 * shift
                                    v, w = closest(other, a), closest(other, b)
                                    same = v == w and abs(v - a) <= res and abs(w - b) <= res
                                    if not shift:
                                        last += same
                                    links[shift] += two and same
                            out.put(
                                "peak_reuse",
                                "table min_spacing_us tolerance_us pairs distinct_reference common_partner joint m10 m5 m2 p2 p5 p10",
                                name,
                                spacing,
                                res,
                                len(sample),
                                first,
                                last,
                                *(links[s] for s in (0, *SHIFTS)),
                            )


def main():
    parser = argparse.ArgumentParser(
        description="Diagnose cross-track arrival reuse in a permitted #2762-format development table. No reassignments."
    )
    parser.add_argument("table", type=Path)
    parser.add_argument("--reference", choices=["first", "second"], required=True)
    parser.add_argument("--us", type=int, choices=[100, 500], default=100)
    args = parser.parse_args()
    data = read_table(args.table)
    pairs = list(collisions(data, 1 if args.reference == "first" else -1, args.us))
    print(
        "detections", len(data), "collision pairs", len(pairs), "involved events", len(index(pairs))
    )
    print("Check tracks before interpreting calls. Coincident true arrivals can be flagged too.")


if __name__ == "__main__":
    main()
