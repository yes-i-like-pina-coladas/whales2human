"""Export the earlier reference and the two partner timings, never C's continuation."""

from collections import defaultdict
from pathlib import Path
import sys

from after_two import cases, gap, ids, library, middle, ms, versions
from pending import MS, S, scenes, wear, write
from tail_time import end


def prefix(x):
    return x._replace(marks=x.marks[:2])


def measurements(root):
    masks = wear()
    for name, calls, broken in versions(root):
        tagged = defaultdict(list)
        for x in calls:
            tagged[x.tag].extend((x.line, t) for t in x.marks)
        for (tag, _, _), rows in scenes(calls).items():
            mask = masks[tag]
            combinations = list(cases([prefix(x) for x in rows], mask))
            assert combinations == [tuple(map(prefix, xyz)) for xyz in cases(rows, mask)]
            for a, b, c in combinations:
                earliest = min(a.start, c.start)
                earlier = [x for x in rows if x.start < earliest and x.marks[-1] < earliest]
                marks = [(j, t) for j, t in tagged[tag] if t < earliest]
                n, m, solo, all_c = library((a, b, c), earlier, marks, broken, mask)
                assert (n, m, solo, all_c) == library((a, b, c), rows, tagged[tag], broken, mask)
                t = c.marks[1]

                def predicted(x, prior):
                    if prior:
                        return ms(x.start + middle(gap(z) for z in prior) - t)

                yield dict(
                    source=name,
                    tag=tag,
                    A=a.line,
                    B=b.line,
                    C=c.line,
                    starts="near" if b.start - a.start < 150 * MS else "offset",
                    history_A=ids(n),
                    history_B=ids(m),
                    isolated=ids(solo),
                    prior_A_ms=predicted(a, n),
                    prior_B_ms=predicted(b, m),
                    now_A_ms=ms(a.marks[1] - t),
                    now_B_ms=ms(b.marks[1] - t),
                    floor_ms=ms(max(0, 136 * MS - t + max(a.marks[1], b.marks[1]))),
                    cap_ms=ms(S),
                    own_ms=ms(end(solo[0].marks)) if solo else None,
                    scorable=int(bool(n and m and solo)),
                )


if __name__ == "__main__":
    root, out = map(Path, sys.argv[1:])
    rows = list(measurements(root))
    write(out, "opportunities", rows)
    print(
        len(rows),
        "prefixes,",
        sum(x["scorable"] for x in rows),
        "with all references across both annotations",
    )
