"""Independent decimal reconstruction. Standard library only, no study imports."""

import csv
import hashlib
import sys
from collections import Counter, defaultdict
from decimal import Decimal as D
from itertools import accumulate, pairwise
from pathlib import Path
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
DATA = "17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856"
WEAR = "a0b497060102af95b64392ffe0b38e2e4267d6804df58b6800853fcb45f6a4ee"
ORIGINS = "106a 114b 119a 061b 078a 085a 090a 091a 097a 100b 103a 115b 133a 134a".split()


def read(path, digest):
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"{path} differs")
    with path.open(encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f)


def parse(i, r):
    n = int(D(r["nClicks"]))
    ts = D(r["TsTo"])
    dt = []
    for j in range(1, n):
        v = D(r.get("ICI" + str(j)) or 0)
        if v <= 0:
            break
        dt.append(v)
    clicks = list(accumulate([ts] + dt))
    return SimpleNamespace(
        id=i,
        tag=r["Tag"][2:],
        ts=ts,
        stop=clicks[-1],
        n=n,
        dt=dt,
        full=len(clicks) == n and n >= 3,
        marks=clicks,
        wearer=D(r["Focal"]) == 1 if r["Focal"] else None,
        scene=(r["REC"], r["Bout"]),
        voice=r["Whale"],
    )


def last(xs):
    if xs and (len(xs) < 2 or xs[-1].ts > xs[-2].ts):
        return xs[-1]


def choose(tape, when, role, comparison, margin=1, horizon=10):
    counts = Counter(x.ts for x in tape)
    options = []
    for a, b in pairwise(tape):
        if not (a.full and b.full and a.scene == b.scene and a.voice != b.voice):
            continue
        if None in (a.wearer, b.wearer) or counts[a.ts] > 1 or counts[b.ts] > 1:
            continue
        if D(".15") <= b.ts - a.stop <= D(".5"):
            k = "stagger"
        elif min(a.stop, b.stop) - b.ts >= D(".1") and b.ts - a.ts <= D(".5"):
            k = "near" if b.ts - a.ts < D(".15") else "offset"
        else:
            continue
        if k not in ("near", comparison):
            continue
        if role == "wearer":
            if a.wearer or b.wearer:
                continue
            who = "1"
        else:
            third = last(
                [
                    x
                    for x in tape
                    if a.ts - 30 <= x.ts < a.ts
                    and x.scene == a.scene
                    and x.wearer is not None
                    and x.voice not in {a.voice, b.voice}
                ]
            )
            if not third:
                continue
            who = third.voice
        if any(min(abs(t - u) for u in b.marks) <= D(".002") for t in a.marks):
            continue
        if (
            a.n == b.n
            and b.ts <= a.ts + 2
            and max(abs(r - s) for r, s in zip(a.dt, b.dt)) <= D(".01")
        ):
            continue
        end = b.ts + D(".2") if margin == "fast" else max(a.stop, b.stop) + margin
        if a.ts - 30 < when[0] or end + horizon + 4 > when[1]:
            continue
        live = [
            x for x in tape if x.ts <= end and x.voice == who and (who == "1" or x.scene == a.scene)
        ]
        if any(x.stop >= a.ts or (not x.full and x.ts >= a.ts - 10) for x in live):
            continue
        options.append((end, a.ts, a.id, a, b, who, k))
    until = D("-Infinity")
    for end, start, i, a, b, who, k in sorted(options):
        if start <= until:
            continue
        until = end + horizon
        yield a, b, who, k, end, until


def label(tape, off, a, b, who, end, until):
    after = [x for x in tape if end < x.ts <= until]
    other = min((x.ts for x in after if x.scene != a.scene), default=D("Infinity"))
    c = next((x for x in after if x.voice == who), None)
    if other <= until and (c is None or other <= c.ts):
        return None, "boundary"
    if c is None:
        return None, "unlisted"
    if sum(x.ts == c.ts for x in after) > 1:
        return None, "tied"
    if not c.full:
        return None, "partial"
    if c.stop > off:
        return None, "off"
    return c, "five" if c.n == 5 else "other"


def witness(tape, when, role, comparison, margin=1, horizon=10):
    for a, b, who, k, end, until in choose(tape, when, role, comparison, margin, horizon):
        c, status = label(tape, when[1], a, b, who, end, until)
        pr = last(
            [x for x in tape if a.ts - 10 <= x.ts < a.ts and x.voice == who and x.scene == a.scene]
        )
        if pr and not (pr.full and pr.stop < a.ts):
            pr = None
        yield [
            role,
            comparison,
            a.tag,
            a.scene[1],
            k,
            a.id,
            b.id,
            c.id if c else "NA",
            pr.id if pr else "NA",
            a.n,
            b.n,
            c.n if c else "NA",
            pr.n if pr else "NA",
            int(who == "1"),
            status,
            int(tape.index(c) == tape.index(b) + 1) if c else "NA",
            int(not any(end < x.ts < c.ts for x in tape)) if c else "NA",
            tape.index(c) - tape.index(b) - 1 if c else "NA",
        ]


def check_common(tags, periods, results):
    """Hide the wearer only for cue construction. Recalculate on decimal times."""
    observed = []
    for contrast in ["stagger", "offset", "joint"]:
        for tag in ORIGINS:
            on, off = periods[tag]
            all_rows = tags[tag]
            quiet = [x for x in all_rows if x.wearer is not True]
            counts = Counter(x.ts for x in quiet)
            seen = Counter(x.ts for x in all_rows)
            until = on
            for x, y in pairwise(quiet):
                if not x.full or not y.full or not (x.wearer is False and y.wearer is False):
                    continue
                if x.scene != y.scene or x.ts <= until or x.voice == y.voice:
                    continue
                if counts[x.ts] != 1 or counts[y.ts] != 1 or x.ts < on + 30 or x.ts + 14 > off:
                    continue
                if D(".15") <= y.ts - x.stop <= D(".5"):
                    kind = "stagger"
                elif min(x.stop, y.stop) >= y.ts + D(".1") and y.ts - x.ts <= D(".50"):
                    kind = "near" if y.ts < x.ts + D(".15") else "offset"
                else:
                    continue
                if contrast != "joint" and kind not in ("near", contrast):
                    continue
                if any(abs(t - u) <= D(".002") for u in y.marks for t in x.marks):
                    continue
                if (
                    y.n == x.n
                    and y.ts <= x.ts + 2
                    and all(abs(t - u) <= D(".01") for t, u in zip(x.dt, y.dt))
                ):
                    continue
                if any(
                    r.wearer
                    and r.ts < x.ts
                    and (r.stop >= x.ts or (not r.full and r.ts >= x.ts - 10))
                    for r in all_rows
                ):
                    continue
                until = x.ts + 10
                window = [r for r in all_rows if x.ts <= r.ts <= until]
                c = next((r for r in window if r.wearer), None)
                line = "NA"
                if any(r.scene != x.scene and (not c or r.ts <= c.ts) for r in window):
                    stage = "boundary"
                elif c is None:
                    stage = "unlisted"
                elif seen[c.ts] != 1:
                    stage = "tied"
                elif not c.full:
                    stage = "partial"
                elif c.stop > off:
                    stage = "off"
                else:
                    line = str(c.id)
                    if c.ts < y.ts:
                        stage = "before_B"
                    elif c.ts <= max(y.stop, x.stop):
                        stage = "during"
                    elif c.ts <= 1 + max(y.stop, x.stop):
                        stage = "guard"
                    else:
                        stage = "later"
                observed.append([contrast, kind, tag, str(x.id), str(y.id), stage, line])
    with (results / "fixed_cases.tsv").open() as f:
        target = [row[:7] for row in list(csv.reader(f, delimiter="\t"))[1:]]
    if target != observed:
        raise AssertionError("common clock, timing phases or outcomes differ")
    return len(target)


def run(root, results):
    path = root / "S19A" / "dswp-2014-2016-retagged-maor-2025.csv"
    periods = {
        r["tag"][-4:]: (D(r["on_whale_s"]), D(r["off_whale_s"]))
        for r in read(HERE.parent / "behaviour-labels" / "deployments.csv", WEAR)
    }
    tags = defaultdict(list)
    for i, r in enumerate(read(path, DATA), 2):
        tags[r["Tag"][-4:]].append(parse(i, r))
    for tape in tags.values():
        tape.sort(key=lambda x: (x.ts, x.id))
    with open(results / "cases.tsv") as f:
        evidence = list(csv.reader(f, delimiter="\t"))[1:]
    with open(results / "contrasts.tsv") as f:
        checks = {
            (r["role"], r["control"], r["sample"]): r for r in csv.DictReader(f, delimiter="\t")
        }
    reconstructed = []
    counts = 0
    for role in ["wearer", "prior"]:
        for comparator in ["stagger", "offset"]:
            for margin, horizon in [(1, 10), ("fast", 10), (0, 10), (2, 10), (1, 5), (1, 20)]:
                ans = [
                    r
                    for t in ORIGINS
                    for r in witness(tags[t], periods[t], role, comparator, margin, horizon)
                ]
                key = f"guard_{margin}_horizon_{horizon}"
                if (margin, horizon) == (1, 10):
                    reconstructed.extend([list(map(str, r)) for r in ans])
                    key = "primary"
                row = checks[role, comparator, key]
                for kind, prefix in [("near", "near"), (comparator, "alt")]:
                    got = Counter(r[14] for r in ans if r[4] == kind)
                    want = [int(row[prefix + "_" + v]) for v in ("n", "known", "5")]
                    if want != [sum(got.values()), got["five"] + got["other"], got["five"]]:
                        raise AssertionError((role, kind, key, want, got))
                    counts += 1
    if reconstructed != evidence:
        raise AssertionError("case list, order, previous form, outcome or intervening calls differ")
    extra = check_common(tags, periods, results)
    print(
        f"Verified {len(evidence)} panel rows, {counts} timing-arm summaries and {extra} common-clock rows with Decimal."
    )


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]) if len(sys.argv) > 2 else HERE / "results")
