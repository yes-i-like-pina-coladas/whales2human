"""Which second clicks arrived too late, regardless of location?

Direct arrivals and correct labels only. Use with quick.py and its two files.
The timing margin in milliseconds is 15 + 1.0001 * 20 / 1.435.
"""

import sys
from collections import defaultdict
from decimal import Decimal as D

import quick


def too_late(stimulus, reply):
    return int((stimulus - reply - 15) * D("1.435") > 20 * D("1.0001"))


def run(codas, deployments):
    tags = defaultdict(list)
    for i, record in enumerate(quick.read(codas, quick.LABELS), 2):
        c = quick.parse(i, record)
        tags[c.tag].append(c)
    wear = {
        r["tag"][-4:]: tuple(D(r[k]) * 1000 for k in ("on_whale_s", "off_whale_s"))
        for r in quick.read(deployments, quick.WEAR)
    }
    out = defaultdict(list)
    print(
        "PAIR arm tag A B C phase A2_too_late B2_too_late Aend_too_late_for_C Bend_too_late_for_C".replace(
            " ", "\t"
        )
    )
    for tag in quick.PRIMARY:
        tape = sorted(tags[tag], key=lambda x: (x.start, x.line))
        for t, a, b, arm in quick.eligible(tape, wear[tag], True):
            c = quick.first_c(tape, wear[tag][1], a, t, True)
            x = too_late(a.times[1], b.start)
            y = too_late(b.times[1], a.start)
            phase = first = second = "NA"
            if c is not None:
                phase = "before" if c.start < b.start else "after"
                first = too_late(a.end, c.start)
                second = too_late(b.end, c.start)
            print(
                "PAIR",
                arm,
                tag,
                a.line,
                b.line,
                c.line if c else "NA",
                phase,
                x,
                y,
                first,
                second,
                sep="\t",
            )
            out[arm].append((tag, phase, x * y, first, second))
    print(
        "TOTAL arm dates pairs neither C_after neither_if_C_after at_least_one_end_too_late_for_C_after".replace(
            " ", "\t"
        )
    )
    for k in ["near", "offset", "stagger"]:
        rows = out[k]
        post = [r for r in rows if r[1] == "after"]
        print(
            "TOTAL",
            k,
            len({r[0] for r in rows}),
            len(rows),
            sum(r[2] for r in rows),
            len(post),
            sum(r[2] for r in post),
            sum(max(r[3:]) for r in post),
            sep="\t",
        )


if __name__ == "__main__":
    run(*sys.argv[1:])
