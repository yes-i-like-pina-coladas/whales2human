"""Independent check of isolated comparisons and every fixed displacement."""

from bisect import bisect_left
from collections import defaultdict
from decimal import Decimal as D
from fractions import Fraction
from pathlib import Path
import sys
import audit
from verify_extension import choose


def run(root, mask, out):
    d, on, off = audit.read(root, mask)
    samples = {}
    signals = defaultdict(list)
    for (tag, rec, bout), seq in d.items():
        rows = {}
        for i, v, r, f in seq:
            times = [v[0]] + [b for a, b in zip(v, v[1:]) if b - a >= D(".008")]
            rows[i] = (times, int(float(f)) if f else None)
            signals[tag].extend((t, i) for t in times)
        samples[tag, rec, bout] = rows
    for v in signals.values():
        v.sort()
    earlier = {
        (int(r["look_ms"]), r["at"], int(r["C"])): r
        for r in audit.load(out / "extension_alone.tsv")
    }
    size = len(earlier)
    for look in (0, 500):
        for (tag, _, _), rows in samples.items():

            def allowed(i, rival, cutoff):
                before = rows[i][0][0] - look
                if before < on[tag]:
                    return False
                v = signals[tag]
                return all(
                    h in (i, rival)
                    for t, h in v[bisect_left(v, (before,)) : bisect_left(v, (cutoff, 99999))]
                )

            for (panel, at), test in choose(rows, on[tag], off[tag] + 400, allowed):
                if panel != "all" or at == "restricted":
                    continue
                i, rival, k, match, scores = test
                r = earlier.pop((look, at, i))
                assert (
                    int(r["B"]) == rival
                    and int(r["k"]) == k
                    and list(map(int, r["controls"].split())) == match
                )
                assert (
                    abs(float(r["contrast"]) - (scores[0] - sum(scores[1:]) / len(match))) < 5.1e-9
                )
                if at == "entry":
                    u = rows[rival][0][0] - rows[i][0][k - 1]
                    baseline = [audit.score(rows[z][0], k, u) for z in [i] + match]
                    assert (
                        abs(float(r["wait"]) - float(baseline[0] - sum(baseline[1:]) / len(match)))
                        < 5.1e-9
                    )
    assert not earlier
    offsets = audit.load(out / "extension_displacement.tsv")
    for row in offsets:
        scores = defaultdict(list)
        delta = int(row["ms"])
        for (tag, _, _), sequence in samples.items():
            moved = {
                i: ([t + delta for t in v] if f != 1 else v, f) for i, (v, f) in sequence.items()
            }
            g = {"091a": "090", "100b": "097", "134a": "133"}.get(tag, tag[:3])
            for (panel, at), test in choose(moved, on[tag], off[tag] + 400, entry_only=True):
                if panel != "all":
                    continue
                i, rival, k, match, values = test
                scores[g].append(values[0] - Fraction(sum(values[1:]), len(match)))
        n = sum(len(v) for v in scores.values())
        assert n == int(row["cases"])
        means = [sum(v) / len(v) for v in scores.values()]
        assert abs(float(row["mean"]) - float(sum(means) / len(means))) < 5.1e-9
        assert abs(float(row["pooled"]) - float(sum(map(sum, scores.values())) / n)) < 5.1e-9
    print(size, "isolated sets and", len(offsets), "rescheduled comparisons match")


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
