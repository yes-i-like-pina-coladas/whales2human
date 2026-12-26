"""Audit within-row intervals shorter than one sample at both reported clock rates."""

import argparse
from collections import Counter
from decimal import Decimal
from fractions import Fraction
from pathlib import Path
import numpy as np

from archive import sheets
from credit import earlier_version
from direction import detect, frame
from flags import contact
from pending import MS, S, MAIN, MAIN_SHA, read, records, write
from spectra import linked, dbs, rms
from stereo import bank, FS

TINY = MS * 8 // 1000


def gaps(c):
    return [t - s for s, t in zip(c.marks, c.marks[1:])]


def tiny(c, width=TINY):
    return any(d < width for d in gaps(c))


def alter(c, method, width=TINY):
    if not tiny(c, width) or method == "raw":
        return c
    if method == "omit":
        return None
    if method == "first":
        marks = [c.start] + [t for t, g in zip(c.marks[1:], gaps(c), strict=True) if g >= width]
    elif method == "last":
        marks = [t for t, g in zip(c.marks, gaps(c)) if g >= width] + [c.marks[-1]]
    elif method == "interval":
        marks = [c.start]
        for g in gaps(c):
            if g >= width:
                marks.append(marks[-1] + g)
    else:
        raise ValueError(method)
    return c._replace(marks=tuple(marks))


def census(name, rows):
    for desc, width in [
        ("8us", TINY),
        ("sample", Fraction(S, 120000)),
        ("0.1ms", MS // 10),
        ("1ms", MS),
        ("5ms", 5 * MS),
        ("10ms", 10 * MS),
    ]:
        hit = [x for x in rows if tiny(x, width)]
        yield dict(
            table=name,
            limit=desc,
            total=len(rows),
            marked=sum(len(x.marks) for x in rows),
            lines=len(hit),
            tags=len({x.tag for x in hit}),
            focal=sum(bool(x.focal) for x in hit),
            pairs=sum(v < width for x in hit for v in gaps(x)),
            shorter_than_three=sum(len(alter(x, "first", width).marks) < 3 for x in hit),
        )


def match(c, older):
    rows = sorted(
        (abs(z.start - c.start), z)
        for z in older
        if z.tag == c.tag and z.role == c.role and abs(z.start - c.start) <= 5 * MS
    )
    if not rows:
        return "absent", None
    if len(rows) > 1 and rows[0][0] == rows[1][0]:
        return "tie", None
    return "linked", rows[0][1]


def paired(c, q):
    if q is None or len(c.marks) != len(q.marks):
        return dict(same_n=0, exact=0, near=0, worst_ms=None)
    d = max(abs(x - c.start - y + q.start) for x, y in zip(c.marks, q.marks, strict=True))
    return dict(same_n=1, exact=int(gaps(c) == gaps(q)), near=int(d <= MS // 100), worst_ms=d / MS)


def links(seq, old):
    for x in seq:
        status, z = match(x, old)
        for option in ("raw", "first", "last", "interval"):
            c = alter(x, option)
            yield dict(
                tag=x.tag,
                line=x.line,
                raw=len(x.marks),
                source=status,
                previous=z.line if z else None,
                old_count=len(z.marks) if z else None,
                rule=option,
                new_count=len(c.marks),
                **paired(c, z),
            )


def properties(calls, meta, band, labels):
    for x in calls:
        i = x.line
        r = meta[i]
        for j, g in enumerate(gaps(x), 1):
            a, b = [Decimal(r.get(f"IPI{k}") or 0) for k in (j, j + 1)]
            ok = a > 0 and b > 0
            values = band.get(i, {})
            yield dict(
                tag=x.tag,
                line=i,
                position=j,
                tiny=int(g < TINY),
                microseconds=g * 1000 / MS if g < TINY else None,
                ipi_pair=int(ok),
                same_ipi=int(ok and a == b),
                near_ipi=int(ok and abs(a - b) <= Decimal(".01")),
                link=int(i in band),
                spectrum=rms(values[j], values[j + 1]) if i in band else None,
                same_code=int(labels[i][j] == labels[i][j + 1]) if i in labels else None,
            )


def waveforms(root, calls):
    seq, raw, index = bank(root)
    near = contact(calls, 10)[1]
    for x in seq:
        if not tiny(x):
            continue
        a = raw[x.line]
        grid = [FS // 2 + frame(t - x.start) for t in x.marks]
        for method in ("strong", "early"):
            v = [
                detect(a, k, j in near.get(x.line, ()), method == "early")
                for j, k in enumerate(grid, 1)
            ]
            for j, g in enumerate(gaps(x), 1):
                u = v[j - 1]
                w = v[j]

                def cut(q):
                    return a[q.sample - 60 : q.sample + 60]

                yield dict(
                    line=x.line,
                    clip=index[x.line],
                    method=method,
                    position=j,
                    tiny=int(g < TINY),
                    frame_diff=grid[j] - grid[j - 1],
                    peak_diff=w.sample - u.sample,
                    identical=int(np.array_equal(cut(u), cut(w))),
                    overlap=int(abs(w.sample - u.sample) < 120),
                    clipped=int(
                        max(abs(cut(u).astype(int)).max(), abs(cut(w).astype(int)).max()) >= 32767
                    ),
                    before=u.reason,
                    after=w.reason,
                )


def run(root, out):
    calls, broken = read(root)
    old = list(earlier_version(root))
    core = [x for info, seq, _ in sheets(root, "S04") if info["panel"] == "core" for x in seq]
    write(
        out,
        "tiny_counts",
        (
            r
            for name, rows in [("S19A", calls), ("S01", old), ("S04", core)]
            for r in census(name, rows)
        ),
    )
    records_by = dict(enumerate(records(root / MAIN, MAIN_SHA), 2))
    band, labels, _ = linked(calls, broken, records_by, dbs(root))
    hits = list(filter(tiny, calls))
    matches = list(links(hits, old))
    write(out, "tiny_links", matches)
    tally = []
    for rule in ("raw", "first", "last", "interval"):
        seq = [z for z in matches if z["rule"] == rule]
        counts = Counter(r["source"] for r in seq)
        tally.append(
            dict(
                rule=rule,
                affected=len(seq),
                absent=counts["absent"],
                tie=counts["tie"],
                linked=counts["linked"],
                **{k: sum(r[k] for r in seq) for k in ("same_n", "exact", "near")},
            )
        )
    write(out, "tiny_summary", tally)
    write(out, "tiny_pairs", properties(hits, records_by, band, labels))
    write(out, "tiny_audio", waveforms(root, calls))


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
