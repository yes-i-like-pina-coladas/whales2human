"""Whales2human T02. Count third-coda forms directly from two pinned inputs.
No network, study imports, prepared answers, statistical packages or audio.
Run: python3 -I -S quick.py CODAS_CSV DEPLOYMENTS_CSV
"""

import csv
import hashlib
import sys
from collections import Counter
from decimal import Decimal as D
from itertools import accumulate, pairwise
from pathlib import Path
from types import SimpleNamespace

PRIMARY = "106a 114b 119a 061b 078a 085a 090a 091a 097a 100b 103a 115b 133a 134a".split()
LABELS = "17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856"
WEAR = "a0b497060102af95b64392ffe0b38e2e4267d6804df58b6800853fcb45f6a4ee"


def read(path, digest):
    if hashlib.sha256(Path(path).read_bytes()).hexdigest() != digest:
        raise ValueError(f"{path} differs from the specified version")
    with open(path, newline="", encoding="utf-8-sig") as src:
        yield from csv.DictReader(src)


def parse(i, r):
    # All times in milliseconds. Stop at the first missing interval.
    start = 1000 * D(r["TsTo"])
    n = int(D(r["nClicks"]))
    gaps = []
    for j in range(1, n):
        d = D(r.get(f"ICI{j}") or 0)
        if d <= 0:
            break
        gaps.append(1000 * d)
    times = list(accumulate([start] + gaps))
    return SimpleNamespace(
        line=i,
        tag=r["Tag"][-4:],
        scene=(r["REC"], r["Bout"]),
        wearer=D(r["Focal"]) == 1 if r["Focal"] else None,
        role=r["Whale"],
        n=n,
        form=r["guy_coda_type"].strip(),
        start=start,
        end=times[-1],
        complete=n >= 3 and n == len(times),
        times=times,
        gaps=gaps,
    )


def classify(a, b):
    if a.scene != b.scene or a.role == b.role or not (a.complete and b.complete):
        return
    if a.wearer is not False or b.wearer is not False:
        return
    lag = b.start - a.start
    if min(abs(t - u) for t in a.times for u in b.times) <= 2:
        return
    if lag <= 2000 and a.n == b.n and all(abs(x - y) <= 10 for x, y in zip(a.gaps, b.gaps)):
        return
    if 150 <= b.start - a.end <= 500:
        return "stagger"
    if min(a.end, b.end) - b.start >= 100 and lag <= 500:
        return "near" if lag < 150 else "offset"


def eligible(tape, bounds, common):
    # On the common clock hide C for pairing and use only past C for eligibility.
    visible = [x for x in tape if not (common and x.wearer)]
    counts = Counter(x.start for x in visible)
    for a, b in pairwise(visible):
        if counts[a.start] != 1 or counts[b.start] != 1:
            continue
        arm = classify(a, b)
        if not arm:
            continue
        cut = a.start if common else max(a.end, b.end) + 1000
        if a.start - 30000 < bounds[0] or cut + 14000 > bounds[1]:
            continue
        prior = [x for x in tape if x.wearer and (x.start < cut if common else x.start <= cut)]
        if any(x.end >= a.start or (not x.complete and x.start >= a.start - 10000) for x in prior):
            continue
        yield cut, a, b, arm


def first_c(tape, off, a, cut, common):
    # No replacement after a scene boundary, ambiguous mark or incomplete coda.
    later = [
        x for x in tape if (x.start >= cut if common else x.start > cut) and x.start <= cut + 10000
    ]
    c = next((x for x in later if x.wearer), None)
    if not c or not c.complete or c.end > off:
        return
    if any(x.scene != a.scene and x.start <= c.start for x in later):
        return
    if sum(x.start == c.start for x in later) == 1:
        return c


def panel(all_rows, wear, alt, common):
    for tag in PRIMARY:
        tape = sorted((r for r in all_rows if r.tag == tag), key=lambda r: (r.start, r.line))
        options = eligible(tape, wear[tag], common)
        lock = D("-Infinity")
        for cut, a, b, arm in sorted(options, key=lambda row: (row[0], row[1].start, row[1].line)):
            if arm not in ("near", alt) or a.start <= lock:
                continue
            lock = cut + 10000
            c = first_c(tape, wear[tag][1], a, cut, common)
            yield arm, a, b, c, (tape.index(c) - tape.index(b) - 1 if c else None)


def summarize(rows, arm):
    group = [r for r in rows if r[0] == arm]
    listed = [r for r in group if r[3]]
    live = [(a, b, c, k) for _, a, b, c, k in listed if c.start > b.start]
    if not live:
        raise ValueError("No post-B answers")
    five = sum(c.n == 5 for a, b, c, k in live)
    same = sum(c.form in (a.form, b.form) for a, b, c, k in live)
    print(
        f"{arm:<8} {len(group):>6} {len(listed):>6} {len(listed) - len(live):>6} {len(live):>7} "
        f"{five:>5} {same:>8} {sum(k == 0 for a, b, c, k in live):>7}"
    )
    return five / len(live)


def run(codas, deployment):
    data = [parse(i, r) for i, r in enumerate(read(codas, LABELS), 2)]
    wear = {
        r["tag"][-4:]: tuple(D(r[k]) * 1000 for k in ("on_whale_s", "off_whale_s"))
        for r in read(deployment, WEAR)
    }
    main = list(panel(data, wear, "stagger", False))
    dates = [{a.tag for arm, a, b, c, _ in main if arm == k and c} for k in ("near", "stagger")]
    shared = dates[0] & dates[1]
    print(
        "S19A. First listed C. Tags with returns under both main timings:",
        ", ".join(sorted(shared)),
    )
    comparisons = [
        ("Wait after both", main, "stagger"),
        ("Wait, only dates with both", [r for r in main if r[1].tag in shared], "stagger"),
        ("Wait, later overlap", list(panel(data, wear, "offset", False)), "offset"),
        ("Ten seconds from A", list(panel(data, wear, "stagger", True)), "stagger"),
    ]
    for title, rows, alt in comparisons:
        print("\n" + title)
        print("arm       total listed   by B after B  five   match    next")
        x = summarize(rows, "near")
        y = summarize(rows, alt)
        print(
            f"Difference in fives among first C calls after B: {100 * (x - y):+.1f} percentage points"
        )
    print("\nMain returns. CSV line numbers count the header as 1.")
    print("tag   arm          A     B     C  clicks  intervening")
    for arm, a, b, c, k in main:
        if c:
            print(f"{a.tag}  {arm:<8} {a.line:5} {b.line:5} {c.line:5} {c.n:7} {k:12}")
    print("\nMatch = same type as A or B. Next = no intervening start.")
    print("Both refer to the first C only when it follows B. Missing labels do not imply silence.")
    print("Timing is at the recorder. Caller identities and causal influence remain unresolved.")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    run(*sys.argv[1:])
