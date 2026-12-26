"""Last mark in one second after C2, and what changing the overlap width could buy."""

from collections import defaultdict
from fractions import Fraction
from pathlib import Path
import sys

from after_two import versions, cases, library, timing, middle, ms, adjust
from flags import contact
from pending import MS, S, scenes, wear, write


def end(times):
    return max(t - times[1] for t in times if t - times[1] <= S)


def bound(spec, baseline, y, floor, shifts, d0):
    """For C1175 the two movements increase separation and A moves farther."""
    a, b, e = 2 * shifts["A"], 2 * shifts["B"], baseline - y
    assert a >= b > 0 and 2 * shifts["joint"] == a + b
    assert floor <= baseline - a - b and y + 5 * MS < S and y - 5 * MS > floor
    assert e > (a + b) / 2
    # In the open interval a < q < a+b, joint can move by any amount
    # between ka and k(a+b). At q=a+b/2 it is halfway between them.
    k = Fraction(2 * e, 2 * a + b)
    q = a + b / 2
    assert 0 < k <= 1 and k * q == e
    gain = min(abs(e - v * k) for v in (0, a, b, a + b))
    assert gain == k * b / 2
    # Uniformly winning requires two midpoints strictly more than 10 ms
    # apart. Their distance is B/2, at most b/2 even for mixtures.
    assert b <= 20 * MS
    return dict(
        **spec,
        own_minus_target_ms=ms(e),
        a_ms=ms(a),
        b_ms=ms(b),
        half_max_advance_ms=ms((a + b) / 2),
        half_max_margin_ms=0,
        hindsight_k=f"{float(k):.13f}",
        hindsight_width_ms=d0 + ms(q),
        hindsight_margin_ms=ms(gain),
        midpoint_span_limit_ms=ms(b / 2),
        required_span_ms=10,
        robust_strict_win=0,
    )


def score(data, out):
    masks = wear()
    rows = defaultdict(list)
    for version, seq, broken in versions(data):
        marks = defaultdict(list)
        for x in seq:
            marks[x.tag].extend((x.line, t) for t in x.marks)
        _, shared = contact(seq, 10)
        for (tag, _, _), section in scenes(seq).items():
            for a, b, c in cases(section, masks[tag]):
                n, m, solo, all_c = library((a, b, c), section, marks[tag], broken, masks[tag])
                floor = max(0, 136 * MS - c.marks[1] + max(a.marks[1], b.marks[1]))

                def clipped(v):
                    return adjust(v, floor, S)

                for reading in ("listed", "omit"):
                    later = [
                        t
                        for j, t in enumerate(c.marks, 1)
                        if j <= 2 or reading == "listed" or j not in shared.get(c.line, ())
                    ]
                    raw = end(later)
                    y = clipped(raw)
                    key = dict(source=version, A=a.line, B=b.line, C=c.line, reading=reading)
                    audit = dict(
                        **key, last_ms=ms(raw), changed=int(end(c.marks) != raw), scored_ms=ms(y)
                    )
                    for name, group in (("isolated", solo), ("all", all_c)):
                        for size in (1, 3):
                            v = (
                                clipped(middle(end(x.marks) for x in group[:size]))
                                if group
                                else None
                            )
                            audit[name + str(size) + "_ms"] = ms(v)
                            audit[name + str(size) + "_error_ms"] = ms(v - y) if group else None
                    rows["tail_cases"].append(audit)
                    if not solo:
                        continue
                    base = end(solo[0].marks)
                    for feat, changes in timing(a, b, n, m, c.marks[1]):
                        err = {name: clipped(base + v) - y for name, v in changes.items()}
                        benefit = min(abs(v) for name, v in err.items() if name != "joint") - abs(
                            err["joint"]
                        )
                        rows["tail_comparison"].append(
                            dict(
                                **key,
                                feature=feat["feature"],
                                **{name + "_error_ms": ms(v) for name, v in err.items()},
                                gain_ms=ms(benefit),
                            )
                        )
                        if c.line == 1175 and version == "S19A" and feat["feature"] == "separation":
                            rows["tail_bounds"].append(
                                bound(key, base, y, floor, changes, feat["expected_ms"])
                            )
    for name, r in rows.items():
        write(out, name, r)
        print(name, len(r))


if __name__ == "__main__":
    score(*map(Path, sys.argv[1:]))
