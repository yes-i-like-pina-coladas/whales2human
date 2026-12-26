"""Independent Excel scan, integer time polling and May timing controls."""

from argparse import ArgumentParser
from bisect import bisect_left, bisect_right
from collections import Counter
import csv
from decimal import Decimal
from fractions import Fraction
from pathlib import Path
import random

import soundfile
import xlrd

MS = 10**13


def load(root):
    for j, path in enumerate(sorted((root / "S04").glob("*.xls")), 1):
        if path.stem in (
            "sw140b_Coda_19",
            "sw140b_Coda_21",
            "sw140b_Coda_26",
            "sw140b_Coda_27",
            "sw143a_Coda_8",
        ):
            continue
        sheet = xlrd.open_workbook(str(path)).sheet_by_index(0)
        data = [sheet.row_values(i) for i in range(1, sheet.nrows)]
        if any(r[1] not in (0, 1) for r in data):
            continue
        f = soundfile.info(path.with_suffix(".flac"))
        end = f.frames * (1000 * MS) // f.samplerate
        wearer = {}
        rest = []
        for i, row in enumerate(data, 2):
            times = [
                int((Decimal(str(t)) * 1_000_000_000).to_integral_value()) * 10**7
                for t in row[4:]
                if t != ""
            ]
            if int(row[1]):
                wearer[10000 * j + i] = times
            else:
                rest.append(times[0])
        yield end, wearer, rest


def prepare(files):
    for end, wearer, other in files:
        eligible = {}
        # Rank controls once per ordinal with exact rational ratios.
        for i, t in wearer.items():
            for k in range(2, min(len(t), 4) + 1):
                keys = []
                for j, u in wearer.items():
                    if j == i or len(u) < k:
                        continue
                    ratio = max(
                        Fraction(max(x, y), min(x, y))
                        for x, y in ((t[g] - t[g - 1], u[g] - u[g - 1]) for g in range(1, k))
                    )
                    if ratio <= Fraction(6, 5):
                        keys.append((ratio, abs(t[0] - u[0]), j))
                eligible[i, k] = [j for _, _, j in sorted(keys)]
        yield end, wearer, other, eligible


def tally(t, k, elapsed):
    if k == len(t):
        return 300 * MS
    return min(300 * MS, max(0, t[k] - t[k - 1] - elapsed - 100 * MS))


def scan(tables, trial=-1, local=False):
    rng = random.Random((25122598 if local else 25122597) + trial)
    for end, wearer, other, eligible in tables:
        offset = rng.randrange(-200 * MS, 200 * MS + 1) if local else rng.randrange(1, end)
        if trial < 0:
            offset = 0
        if not other:
            continue
        starts = sorted([t[0] for t in wearer.values()] + [(t + offset) % end for t in other])
        external = {(t + offset) % end for t in other}
        latest = {}
        for i, c in wearer.items():
            j = bisect_left(starts, c[0])
            latest[i] = starts[j + 1] if j + 1 < len(starts) else end + 1
        for line, t in wearer.items():
            cue = latest[line]
            if (
                cue not in external
                or cue - t[0] > 2000 * MS
                or starts.count(cue) > 1
                or cue + 400 * MS > end
            ):
                continue
            k = bisect_right(t, cue)
            elapsed = cue - t[k - 1]
            if not (2 <= k <= 4 and 35 * MS <= elapsed <= 350 * MS):
                continue
            pool = []
            for j in eligible[line, k]:
                u = wearer[j]
                at = u[k - 1] + elapsed
                if at - u[0] > 2000 * MS or at >= latest[j] or at + 400 * MS > end:
                    continue
                if k == bisect_right(u, at):
                    pool.append(j)
                    if len(pool) == 5:
                        break
            if pool:
                v = tally(t, k, elapsed) * 60 - sum(tally(wearer[j], k, elapsed) for j in pool) * (
                    60 // len(pool)
                )
                yield line, pool, v


def results(out, file):
    with open(out / file) as f:
        yield from csv.DictReader(f, delimiter="\t")


def recount(root, out):
    inputs = list(prepare(load(root)))
    pairs = list(scan(inputs))
    listed = {
        int(x["C"]): x
        for x in results(out, "transfer_cases.tsv")
        if x["panel"] == "core_wearer" and x["controls"]
    }
    for i, alts, v in pairs:
        x = listed.pop(i)
        assert ",".join(map(str, alts)) == x["controls"]
        assert abs(v / (60 * MS) - float(x["delta"])) < 1e-8
    assert not listed
    count = len(pairs)
    total = sum(x[2] for x in pairs)
    print(len(inputs), count, total / (count * 60 * MS))
    for local in (False, True):
        stats = Counter()
        for i in range(9999):
            seq = [v for _, _, v in scan(inputs, i, local)]
            if not seq:
                continue
            for key in ("all", "matched") if len(seq) >= count else ("all",):
                stats[key, "scored"] += 1
                stats[key, "as_high"] += int(sum(seq) * count >= total * len(seq))
                stats[key, "signs"] += int(min(seq) >= 0 and sum(v > 0 for v in seq) >= 7)
        check = list(results(out, "local.tsv" if local else "may_shifts.tsv"))
        for j, key in enumerate(("all", "matched")):
            for field in ("as_high", "scored", "signs"):
                assert int(check[j][field]) == stats[key, field], (j, key, stats, check[j])
        print("local" if local else "file", stats["all", "as_high"], stats["all", "signs"])


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("use Python without -O")
    cmd = ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    recount(args.data, args.out)
