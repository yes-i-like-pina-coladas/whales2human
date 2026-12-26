"""Rebuild earlier template membership, scores and votes given the measured cuts."""

import csv
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import permutations
from pathlib import Path
import sys
import numpy as np

from pacific import annotate
from pending import MS, S, read
from prior_sound import raw_cuts
from verify_sound_order import convert, describe, scores


def table(out, name):
    with (out / (name + ".tsv")).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def close(x, y):
    if x is None:
        assert not y
    else:
        assert abs(float(y) - x) < 1e-6, (x, y)


def measurements(root, out):
    sig = {}
    raw = {}
    by = defaultdict(list)
    sweeps = defaultdict(list)
    for r in table(out, "rival_pulses"):
        if r["band"] == "main":
            sweeps[int(r["line"]), int(r["mark"])].append(r["status"] == "hit")
    for key, scene, fs, wave, loc, tag, accepted in raw_cuts(root):
        if key in sweeps:
            assert accepted == all(sweeps[key])
        clip = False
        for phone, i in enumerate(loc):
            a = wave[i - fs // 50 : i + fs // 50, phone]
            assert len(a) == fs // 25
            clip |= np.any(np.abs(wave[i - fs // 500 : i + 9 * fs // 1000, phone]) >= 0.999)
            y = convert(a, fs)
            for w in [30, 75]:
                sig[key, phone, w] = describe(y, w)
        by[scene].append(key)
        raw[key] = (np.array(tag, dtype=object), accepted and not clip)
    strict = set()
    for items in by.values():
        for i, k in enumerate(items):
            v, admit = raw[k]
            if admit and not any(min(abs(v - raw[y][0])) < 9 * MS for y in items if k != y):
                strict.add(k)
    for r in table(out, "prior_templates"):
        line = int(r["line"])
        assert sum(k[0] == line for k in raw) == int(r["seen"])
        assert sum(k[0] == line for k in strict) == int(r["admitted"])
    return sig, {9: strict, 0: set(raw)}


def verify(root, out):
    sig, allowed = measurements(root, out)
    car = {c.line: c for c in read(root)[0][:218]}
    sea = {c.line: c for batch in annotate()[0].values() for c in batch}
    trials = set()
    for row in table(out, "stereo") + [
        r for r in table(out, "inside_audio") if r["internal"] == "0"
    ]:
        i, k, j = int(row["C"]), int(row["k"]), int(row["B"])
        task = row.get("panel", "interior")
        z = int(row["j"]) + 1 if task == "interior" else 2 if task == "news" else 1
        start = min((i, j), key=lambda n: (car[n].start, n))
        trials.add((task, "prior", start, i, k + 1))
        trials.add((task, "prior", start, j, z))
    for i, c in car.items():
        trials.update(("first", mode, i, i, 1) for mode in ("prior", "withhold"))
        if i in (22, 23):
            trials.update(
                ("sequence", m, 22, i, j + 1)
                for j in range(len(c.marks))
                for m in ["prior", "withhold", "distractors"]
            )
    for i in [417, 418, 429, 430, 431]:
        trials.update(
            ("NOAA", "prior", 417 if i < 429 else 429, i, j + 1) for j in range(len(sea[i].marks))
        )
    templates = defaultdict(list)
    for r in table(out, "prior_rank"):
        k = (
            r["task"],
            r["library"],
            *(int(r[z]) for z in ("start", "line", "mark", "width", "guard", "phone")),
        )
        templates[k].append(r)

    @lru_cache(maxsize=60000)
    def score(w, k, h, candidates):
        a, b = scores(sig[k, h, w], [sig[q, h, w] for q in candidates])[0]
        return a / 0.28 + b / 0.08

    @lru_cache(maxsize=1200)
    def library(t, mode):
        m = car if t in car else sea
        end = m[t].start
        by = defaultdict(list)
        for i, c in sorted(m.items(), key=lambda z: (z[1].marks[-1], z[1].start, z[0])):
            if not end - 120 * S <= c.marks[-1] <= end - 40 * MS:
                continue
            if t in car:
                if c.scene[1] == m[t].scene[1]:
                    by[c.role].insert(0, i)
            elif c.name == m[t].name:
                by[i].append(i)
        if mode == "distractors":
            for i, c in sorted(car.items(), key=lambda z: (z[1].start, z[0])):
                if c.scene[1] != car[t].scene[1] and c.role >= 3:
                    by[c.role].append(i)
        return {k: v[:3] for k, v in by.items()}

    todo = {(t, w, g) for t in trials for w in [30, 75] for g in [0, 9]}
    groups = defaultdict(Counter)
    n = 0
    for v in table(out, "prior_choices"):
        task, mode = v["task"], v["library"]
        t, i, j, w, g = [int(v[a]) for a in ("start", "line", "mark", "width", "guard")]
        case = (task, mode, t, i, j)
        todo.remove((case, w, g))
        pool = library(t, mode)
        roles = {}
        for a, items in pool.items():
            kept = []
            for row in items:
                eligible = sorted(x for x in allowed[g] if x[0] == row)
                if len(eligible) >= 2:
                    kept.extend(eligible)
            if kept:
                roles[a] = tuple(kept)
        if mode == "withhold":
            removed = roles.pop(car[i].role, None) is not None
        else:
            removed = False
        actual = len(pool) - int(mode == "withhold" and car[i].role in pool)
        assert actual == int(v["candidates"]) and len(roles) == int(v["measured"])

        def kind(a):
            if i in car:
                return "close" if car[i].role == a else "distant"
            delta = abs(sea[i].delay - sea[a].delay)
            return (
                "close" if delta < 0.30000001 else "distant" if delta > 0.99999999 else "unresolved"
            )

        outside = bool(roles) and all(kind(a) == "distant" for a in roles)
        ct = sum(kind(a) == "close" for a in roles)
        assert ct == int(v["near"]) and int(v["outside"]) == outside
        ok = (i, j) in allowed[g]
        scored = ok and len(roles) >= 2
        q = groups[task, mode, g, w]
        q["n"] += 1
        q["target"] += int(ok)
        q["scored"] += int(scored)
        assert ok == int(v["target"]) and scored == int(v["scored"])
        if not scored:
            assert not v["least"] and not v["winners"] and v["strict"] == "0"
            continue
        lead = []
        chosen = []
        for h in range(2 if i in car else 6):
            order = sorted(roles, key=lambda a: (-score(w, (i, j), h, roles[a]), a))
            lead.append(score(w, (i, j), h, roles[order[0]]) - score(w, (i, j), h, roles[order[1]]))
            chosen.append(order[0])
            k = (*case, w, g, h)
            if k in templates:
                records = templates.pop(k)
                assert len(records) == len(roles)
                for pos, (a, test) in enumerate(zip(order, records, strict=True), 1):
                    assert int(test["template"]) == a and test["relation"] == kind(a)
                    assert int(test["rank"]) == pos and len(roles[a]) == int(test["marks"])
                    assert list(map(int, test["lines"].split())) == pool[a]
                    close(score(w, (i, j), h, roles[a]), test["score"])
                    n += 1
        close(min(lead), v["least"])
        assert chosen == list(map(int, v["winners"].split()))
        same = len(set(chosen)) == 1 and min(lead) > 0
        passed = same and min(lead) > 1.5
        all_close = all(kind(a) == "close" for a in chosen) and min(lead) > 0
        assert (
            int(v["consistent"]) == same
            and int(v["strict"]) == passed
            and int(v["all_close"]) == all_close
        )
        assert v["label"] == (kind(chosen[0]) if same else "")
        q.update(
            dict(
                represented=int(ct > 0),
                outside=int(outside),
                consistent=int(same),
                all_close=int(all_close),
                strict=int(passed),
                strict_close=int(passed and all_close),
                strict_distant=int(passed and kind(chosen[0]) == "distant"),
                strict_outside=int(passed and outside),
                newly_outside=int(removed),
                strict_newly_outside=int(passed and removed),
            )
        )
    assert not todo and not templates
    for v in table(out, "prior_votes"):
        q = groups.pop((v["task"], v["library"], int(v["guard"]), int(v["width"])))
        assert all(q[k] == int(val) for k, val in list(v.items())[4:]), (q, v)
    assert not groups
    checks = 0
    trio = ((429, 2), (430, 1), (431, 1))
    for r in table(out, "prior_three"):
        g, w, h = [int(r[k]) for k in ["guard", "width", "phone"]]
        sets = [tuple(sorted(a for a in allowed[g] if a[0] == b[0] and a != b)) for b in trio]
        assert list(map(int, r["references"].split())) == list(map(len, sets))
        possible = set(trio) <= allowed[g] and min(map(len, sets)) >= 2
        assert int(r["measured"]) == possible
        if not possible:
            continue
        X = np.array([[score(w, key, h, refs) for refs in sets] for key in trio])
        for a in range(3):
            for b in range(3):
                close(X[a, b], r[f"q{429 + a}_r{429 + b}"])
                checks += 1
        own = X.diagonal()
        assert sum(np.sum(X >= own[:, None], axis=1) == 1) == int(r["own"])
        close(
            np.trace(X) - max(np.trace(X[:, p]) for p in permutations(range(3)) if p != (0, 1, 2)),
            r["margin"],
        )
    print(
        len(trials) * 4, "template choices,", n, "rankings and", checks, "three-way scores checked"
    )


if __name__ == "__main__":
    verify(Path(sys.argv[1]), Path(sys.argv[2]))
