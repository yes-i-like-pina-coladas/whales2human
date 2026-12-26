"""Re-enumerate the two sixth-click comparisons in milliseconds."""

from bisect import bisect_right
from collections import defaultdict, Counter
from decimal import Decimal as D
from fractions import Fraction
from pathlib import Path
import sys
import xlrd
import soundfile as sf
from audit import load, read, ratio


def archives(root, mask):
    seq, on, off = read(root, mask)
    older = defaultdict(list)
    for i, r in enumerate(load(root / "S01/sperm-whale-dialogues.csv"), 2):
        tag = r["REC"][2:6]
        if not any(z[0] == tag for z in seq):
            continue
        times = [D(r["TsTo"]) * 1000]
        for j in range(1, min(29, int(D(r["nClicks"])))):
            v = D(r.get(f"ICI{j}") or 0)
            if v <= 0:
                break
            times.append(times[-1] + v * 1000)
        role = r["Whale"]
        older[tag, r["REC"], "s01"].append(
            (i, times, role, "" if not int(role or 0) else str(int(role == "1")))
        )
    for source, rows in [("S19A", seq), ("S01", older)]:
        for mode in ("first", "raw"):
            for (tag, _, _), v in rows.items():
                samples = {}
                for i, t, r, f in v:
                    if mode == "first":
                        t = [t[0]] + [y for x, y in zip(t, t[1:]) if y - x >= D(".008")]
                    samples[i] = (t, int(D(f)) if f else None)
                yield source + " " + mode, on[tag], off[tag] + 400, samples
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
        MAY = {}
        for i in range(1, sheet.nrows):
            _, f, _, _, *vals = sheet.row_values(i)
            if f not in (0, 1):
                break
            MAY[(i + 1) + 10000 * j] = (
                [(D(str(v)) * 1000).quantize(D(".000001")) for v in vals if v != ""],
                int(f),
            )
        else:
            info = sf.info(path.with_suffix(".flac"))
            yield "May", 0, D(info.frames) * 1000 / info.samplerate, MAY


def choose(data, lo, hi, allowed=None, entry_only=False):
    times = {i: t for i, (t, f) in data.items() if f == 1 and t[0] >= lo}
    starts = Counter(v[0] for v, f in data.values())
    soon = {i: min((z for z in starts if z > t[0]), default=hi + 1) for i, t in times.items()}
    for i, t in times.items():
        when = soon[i]
        if when > hi or starts[when] != 1 or starts[t[0]] != 1:
            continue
        (rival,) = [h for h, (v, f) in data.items() if v[0] == when]
        if data[rival][1] != 0:
            continue
        k = bisect_right(t, when)
        u = when - t[k - 1]
        entry = 2 <= k <= 4 and 35 <= u <= 350 and when <= min(hi - 400, t[0] + 2000)
        fifth = len(t) >= 5 and t[4] <= min(hi - 550, t[0] + 2000) and when + 136 <= t[4]
        for setting, ok in (("entry", entry), ("fifth", fifth), ("restricted", entry and fifth)):
            if not ok or (entry_only and setting != "entry"):
                continue
            if allowed and not allowed(i, rival, when if setting == "entry" else t[4]):
                continue
            yield ("eligible", setting), None
            count = k if setting == "entry" else 5
            ranks = []
            for j, x in times.items():
                if i == j or starts[x[0]] != 1 or len(x) < count:
                    continue
                cutoff = x[count - 1] + (u if setting == "entry" else 0)
                if (
                    cutoff > x[0] + 2000
                    or soon[j] <= cutoff
                    or cutoff > hi - (400 if setting == "entry" else 550)
                ):
                    continue
                if bisect_right(x, cutoff) != count:
                    continue
                if allowed and not allowed(j, None, cutoff):
                    continue
                r = ratio(t, x, count)
                if r <= Fraction(6, 5):
                    ranks.append((r, abs(x[0] - t[0]), j))
            for panel in ("earlier", "all"):
                match = [j for _, _, j in sorted(ranks) if panel == "all" or times[j][0] < t[0]][:5]
                if not match:
                    continue
                outcomes = []
                for v in [i] + match:
                    x = times[v]
                    end = x[0] + 3000 if setting == "entry" else x[4] + 550
                    if end > hi:
                        break
                    outcomes.append(int(bisect_right(x, end) >= 6))
                else:
                    yield (panel, setting), (i, rival, k, match, outcomes)


def run(root, mask, out):
    expected = {
        (r["data"], r["screen"], r["at"], int(r["C"])): r for r in load(out / "extension_cases.tsv")
    }
    totals = Counter()
    for data, lo, hi, rows in archives(root, mask):
        for (screen, at), test in choose(rows, lo, hi):
            totals[data, screen, at] += 1
            if test is None:
                continue
            c, b, k, others, values = test
            row = expected.pop((data, screen, at, c))
            assert int(row["B"]) == b and int(row["k"]) == k
            assert list(map(int, row["controls"].split())) == others
            assert values[0] == int(row["reached"])
            assert abs(sum(values[1:]) / len(others) - float(row["control"])) < 5.1e-9
    assert not expected
    for r in load(out / "extension_rates.tsv"):
        if r["screen"] in ("earlier", "all"):
            assert int(r["eligible"]) == totals[r["data"], "eligible", r["at"]]
            assert int(r["cases"]) == totals[r["data"], r["screen"], r["at"]]
    print(
        sum(n for (_, s, _), n in totals.items() if s != "eligible"),
        "sets, matched lines and sixth marks agree",
    )


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
