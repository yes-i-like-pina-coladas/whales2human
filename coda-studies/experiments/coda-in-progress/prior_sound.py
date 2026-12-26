"""Rank earlier sounds without guaranteeing the labeled role or direction is offered."""

from collections import defaultdict
from functools import lru_cache
from itertools import permutations
from pathlib import Path
import sys
import numpy as np
from scipy.signal import resample_poly, sosfiltfilt
import soundfile as sf

from archive import files
from pacific import annotate, Files, table
from pacific_rival import Search
from pacific_sound import hardware
from pending import MS, S, ticks, write
from sound_order import PASS, WIDTHS, average, describe, loss, tests
from stereo import bank

TRIO = ((429, 2), (430, 1), (431, 1))
KEY = ((417, 2), (418, 1), (417, 4), (418, 3)) + TRIO
FOCUS = (417, 418, 429, 430, 431)
PANEL = (22, 23)
WEIGHTS = np.array([1 / 0.28, 1 / 0.08])


def preceding(seq, freeze, noaa):
    options = [
        r
        for r in seq
        if 40 * MS <= freeze.start - r.marks[-1] <= 120 * S
        and (r.name == freeze.name if noaa else r.scene[1] == freeze.scene[1])
    ]
    return sorted(options, key=lambda r: (r.marks[-1], r.start, r.line), reverse=True)


def raw_cuts(root):
    """Emit one measured cut per mark and phone. No features are saved."""
    seq, waves, _ = bank(root)
    for x in seq:
        raw = waves[x.line].astype(float) / 32768
        for j, t in enumerate(x.marks, 1):
            at = round((t - x.start + S // 2) * 120000 / S)
            yield (x.line, j), x.scene[1], 120000, raw, [at, at], [t, t], True
    paths = {p.stem: p for k in ("HICEAS", "HICEAS_prior") for p in files(root, k)}
    items = [r for g in annotate()[0].values() for r in g]
    rows = {r.line: r for r in items if r.line in FOCUS}
    for i in [417, 429]:
        earlier = preceding(items, rows[i], True)
        assert len(earlier) == (14 if i == 417 else 18)
        assert min(rows[i].start - r.marks[-1] for r in earlier) > S
        rows.update((r.line, r) for r in earlier)
    tape = Files()
    starts = {r["file"]: ticks(r["start"]) for r in table("hawaii-codas-minutes.csv")}
    w = hardware(paths["survey"], rows.values())[rows[417].name]
    tasks = defaultdict(list)
    for x in rows.values():
        for j, t in enumerate(x.marks, 1):
            stem = tape.lookup(x.name, t)
            idx = round((t - starts[stem]) * 500 / MS)
            tasks[stem].append((idx, x, j))
    sweep = Search(defaultdict(list))
    for stem in sorted(tasks):
        with sf.SoundFile(paths[stem]) as src:
            assert src.samplerate == 500000 and src.channels == 6
            lo = hi = -1
            for idx, x, j in sorted(tasks[stem]):
                if idx < 40000 or idx + 40000 > len(src):
                    continue
                if lo < 0 or idx + 40000 > hi:
                    lo = idx - 40000
                    src.seek(lo)
                    buf = src.read(1500000)
                    hi = lo + len(buf)
                raw = buf[idx - 40000 - lo : idx + 40000 - lo]
                times = [None] * 6
                good = True
                for phones in ("first", "spare"):
                    peak = sweep(raw, 80.0, w, x, j, phones, 0, "main")
                    good &= peak.why == "hit"
                    for h, t in zip(w.setup(phones), peak.times, strict=True):
                        times[h] = round(t * 500)
                marks = [starts[stem] + (idx - 40000 + v) * (MS // 500) for v in times]
                yield (x.line, j), x.name, 500000, raw, times, marks, good


def extract(root):
    signals = {}
    meta = {}
    per = defaultdict(list)
    for key, rec, fs, raw, centers, times, good in raw_cuts(root):
        if min(centers) < fs // 50 or max(centers) + fs // 50 > len(raw):
            continue
        clipped = False
        for h, (t, instant) in enumerate(zip(centers, times, strict=True)):
            per[rec, h].append((instant, key))
            v = raw[t - fs // 50 : t + fs // 50, h]
            clipped |= max(abs(v[18 * fs // 1000 : 29 * fs // 1000])) >= 0.999
            y = sosfiltfilt(PASS, resample_poly(v, 50000, fs))
            for w in WIDTHS:
                sig = describe(y, w)
                if sig is not None:
                    signals[w, key, h] = sig
        meta[key] = [int(good), int(clipped), 1000 * MS, len(centers)]
    for sensor in per.values():
        seq = sorted(sensor)
        for (u, p), (v, q) in zip(seq, seq[1:]):
            for x in (p, q):
                meta[x][2] = min(meta[x][2], v - u)
    return meta, signals


def selection(root):
    car, _, _ = bank(root)
    pac = [r for g in annotate()[0].values() for r in g]
    lib = {x.line: x for x in car + [r for r in pac if r.line in FOCUS]}
    for i in [417, 429]:
        lib.update((r.line, r) for r in preceding(pac, lib[i], True))
    return lib


def templates(lib, start, mode, query):
    noaa = query in FOCUS
    avail = [x for x in lib.values() if (x.line > 219) == noaa]
    pool = defaultdict(list)
    for r in preceding(avail, lib[start], noaa):
        label = r.line if noaa else r.role
        if len(pool[label]) < 3:
            pool[label].append(r.line)
    if mode == "distractors":
        for r in sorted(avail, key=lambda x: (x.start, x.line)):
            if r.scene[1] != lib[start].scene[1] and r.role >= 3:
                label = r.role
                if len(pool[label]) < 3:
                    pool[label].append(r.line)
    if mode == "withhold":
        pool.pop(lib[query].role, None)
    return dict(pool)


def requests(lib, out):
    for i in FOCUS:
        for j in range(1, len(lib[i].marks) + 1):
            yield "NOAA", 417 if i < 429 else 429, (i, j), "prior"
    for i in PANEL:
        for j in range(1, len(lib[i].marks) + 1):
            for mode in ("prior", "distractors", "withhold"):
                yield "sequence", 22, (i, j), mode
    for i in sorted(lib):
        if i <= 219:
            for mode in ("prior", "withhold"):
                yield "first", i, (i, 1), mode
    checked = set()
    for t in tests(out):
        if t.sensors != 2 or t.source == "late":
            continue
        start = min([t.C, t.B], key=lambda i: (lib[i].start, i))
        for key in [(t.C, t.k), (t.B, t.j)]:
            if (t.source, start, key) not in checked:
                checked.add((t.source, start, key))
                yield t.source, start, key, "prior"


def relation(lib, i, label):
    if i <= 219:
        return "close" if lib[i].role == label else "distant"
    gap = abs(round(lib[i].delay * 1000) - round(lib[label].delay * 1000))
    return "close" if gap <= 300 else "distant" if gap >= 1000 else "unresolved"


def assess(lib, out, meta, signals, width, guard):
    rows = defaultdict(list)
    for key, (good, clip, d, n) in sorted(meta.items()):
        if guard and (not good or clip or d < guard * MS):
            continue
        if all((width, key, h) in signals for h in range(n)):
            rows[key[0]].append(key)

    @lru_cache(maxsize=16384)
    def vector(v, h):
        return average([signals[width, k, h] for k in v])

    @lru_cache(maxsize=120000)
    def sim(q, v, h):
        return float(loss(vector((q,), h), vector(tuple(v), h)) @ WEIGHTS)

    prior = []
    ledger = []
    for task, start, key, mode in requests(lib, out):
        i, j = key
        count = 6 if i in FOCUS else 2
        pools = templates(lib, start, mode, i)
        links = {
            ref: tuple(z for line in ids if len(rows[line]) >= 2 for z in rows[line])
            for ref, ids in pools.items()
        }
        links = {k: t for k, t in links.items() if t}
        close = [k for k in links if relation(lib, i, k) == "close"]
        outside = bool(links) and all(relation(lib, i, k) == "distant" for k in links)
        ok = key in rows[i]
        common = dict(
            task=task, library=mode, guard=guard, width=width, start=start, line=i, mark=j
        )
        covered = ok and len(links) >= 2
        wins = []
        gaps = []
        choices = []
        for h in range(count) if covered else ():
            ranking = sorted(
                ((sim(key, v, h), ref) for ref, v in links.items()), key=lambda z: (-z[0], z[1])
            )
            gap = ranking[0][0] - ranking[1][0]
            who = ranking[0][1]
            wins.append(who)
            gaps.append(gap)
            choices.append(relation(lib, i, who))
            if task == "sequence" or key in KEY:
                for rank, (score, ref) in enumerate(ranking, 1):
                    ledger.append(
                        dict(
                            **common,
                            phone=h,
                            rank=rank,
                            template=ref,
                            lines=" ".join(map(str, pools[ref])),
                            marks=len(links[ref]),
                            score=score,
                            relation=relation(lib, i, ref),
                        )
                    )
        same = covered and len(set(wins)) == 1 and min(gaps) > 0
        prior.append(
            dict(
                **common,
                role=None if i in FOCUS else lib[i].role,
                target=int(ok),
                candidates=len(pools),
                measured=len(links),
                near=len(close),
                outside=int(outside),
                scored=int(covered),
                winners=" ".join(map(str, wins)),
                least=min(gaps, default=None),
                consistent=int(same),
                strict=int(same and min(gaps) > 1.5),
                all_close=int(covered and min(gaps) > 0 and set(choices) == {"close"}),
                label=choices[0] if same else "",
            )
        )
    triple = []
    refs = [tuple(y for y in rows[row] if y != (row, j)) for row, j in TRIO]
    ok = all(key in rows[key[0]] for key in TRIO) and min(map(len, refs)) >= 2
    for h in range(6):
        result = dict(
            guard=guard,
            width=width,
            phone=h,
            measured=int(ok),
            references=" ".join(str(len(s)) for s in refs),
        )
        vector_scores = [[sim(key, r, h) for r in refs] for key in TRIO] if ok else []
        for a, (i, _) in enumerate(TRIO):
            for b, (k, _) in enumerate(TRIO):
                result[f"q{i}_r{k}"] = vector_scores[a][b] if ok else None
        if ok:
            wins = sum(
                y[t] > max(z for j, z in enumerate(y) if j != t)
                for t, y in enumerate(vector_scores)
            )
            vals = [
                sum(vector_scores[i][j] for i, j in enumerate(perm))
                for perm in permutations(range(3))
            ]
            separation = vals[0] - max(vals[1:])
        else:
            wins = separation = None
        triple.append(dict(**result, own=wins, margin=separation))
    return prior, ledger, triple


def report(prior):
    grouped = defaultdict(list)
    for r in prior:
        grouped[r["task"], r["library"], r["guard"], r["width"]].append(r)
    for (task, mode, guard, width), q in sorted(grouped.items()):
        s = [x for x in q if x["scored"]]
        offered = {
            (v["start"], v["line"], v["mark"])
            for v in grouped[task, "prior", guard, width]
            if v["near"]
        }
        removed = [
            v for v in s if mode == "withhold" and (v["start"], v["line"], v["mark"]) in offered
        ]
        yield dict(
            task=task,
            library=mode,
            guard=guard,
            width=width,
            n=len(q),
            target=sum(x["target"] for x in q),
            scored=len(s),
            represented=sum(x["near"] > 0 for x in s),
            outside=sum(x["outside"] for x in s),
            consistent=sum(x["consistent"] for x in s),
            all_close=sum(x["all_close"] for x in s),
            strict=sum(x["strict"] for x in s),
            strict_close=sum(x["strict"] * (x["label"] == "close") for x in s),
            strict_distant=sum(x["strict"] * (x["label"] == "distant") for x in s),
            strict_outside=sum(x["strict"] * x["outside"] for x in s),
            newly_outside=len(removed),
            strict_newly_outside=sum(x["strict"] for x in removed),
        )


def run(root, out):
    lib = selection(root)
    meta, signals = extract(root)
    records, ledger, third = [], [], []
    for w in WIDTHS:
        for guard in (9, 0):
            a, b, c = assess(lib, out, meta, signals, w, guard)
            records.extend(a)
            ledger.extend(b)
            third.extend(c)
    write(
        out,
        "prior_templates",
        (
            dict(
                line=i,
                channels=(2 if i <= 219 else 6),
                reference_only=int(i > 219 and i not in FOCUS),
                total=len(x.marks),
                seen=sum(v[0] == i for v in meta),
                admitted=sum(
                    v[0] == i and g and not c and r >= 9 * MS for v, (g, c, r, n) in meta.items()
                ),
            )
            for i, x in sorted(lib.items())
        ),
    )
    write(out, "prior_choices", records)
    write(out, "prior_rank", ledger)
    write(out, "prior_three", third)
    write(out, "prior_votes", report(records))


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]))
