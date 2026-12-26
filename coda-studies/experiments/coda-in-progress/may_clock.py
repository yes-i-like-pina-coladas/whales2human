"""What happens after the apparent missing short interval?"""

import argparse
from collections import defaultdict
from pathlib import Path

from archive import sheets, scene_set
from choice import long
from flags import contact
from news import gap
from pending import MS, S, panel, write
from score import compare

FOCUS = (70018, 110062)


def remaining(c, x, edit):
    # Return three times relative to the named anchor, first gaps and count difference.
    target = c.marks[1:] if edit == "drop_C1" else c.marks
    ref = x.marks[:2] + x.marks[3:] if edit == "drop_X3" else x.marks
    i = 0 if edit == "drop_C1" else 1
    a, b = target[1] - target[0], ref[1] - ref[0]
    return (
        tuple(t - target[i] for t in target[i + 1 : i + 4]),
        tuple(t - ref[i] for t in ref[i + 1 : i + 4]),
        a,
        b,
        len(target) - len(ref),
    )


def detail(c, x):
    for edit in ("plain", "drop_X3", "drop_C1"):
        v, w, a, b, n = remaining(c, x, edit)
        for scaled in (False, True):
            delta = [(t * b - u * (a if scaled else b)) / (b * MS) for t, u in zip(v, w)]
            best = max(map(abs, delta)) if len(delta) == 3 else None
            yield dict(
                C=c.line,
                X=x.line,
                long=long(x),
                clock=edit,
                scale=int(scaled),
                length_diff=n,
                **{f"delta{i + 1}": delta[i] if i < len(delta) else None for i in range(3)},
                worst=best,
                **{f"fit{z}": int(best <= z) if best is not None else None for z in (10, 25, 50)},
            )


def shape(seq, x, b, recipient, flags):
    prior = [z for z in seq if z.role == x.role and z.focal == x.focal and z.start < x.start]
    other = [z for z in seq if z.start > x.start and z.role != x.role and z.focal != x.focal]
    nxt = min((z.start for z in other), default=None)
    before = [t for t in x.marks if nxt is not None and t < nxt]
    return dict(
        C=recipient.line,
        row=x.line,
        B=b.line if x == recipient else None,
        gap_1=gap(x) / MS,
        ratio_2=(x.marks[2] - x.marks[1]) / gap(x) if len(x.marks) > 2 else None,
        ratio_3=(x.marks[3] - x.marks[2]) / gap(x) if len(x.marks) > 3 else None,
        n=len(x.marks),
        added=sum(x.marks[1] < t <= x.marks[1] + S for t in x.marks),
        previous_ms=(x.start - max(z.start for z in prior)) / MS if prior else None,
        next_other_ms=(nxt - max(before)) / MS if before else None,
        near2=int(x.line in flags[2]),
        near15=int(x.line in flags[15]),
    )


def run(root, out):
    collection = {
        info["name"]: (xs, limits)
        for info, xs, limits in sheets(root, "S04")
        if info["panel"] == "core"
    }
    by, masks = scene_set(collection, False)
    all_calls = [v for seq in by.values() for v in seq]
    flags = {k: contact(all_calls, k)[0] for k in (2, 15)}
    targets = [p for p in panel(by, masks) if p.c.line in FOCUS]
    assert len(targets) == 2
    data = defaultdict(list)
    for p in targets:
        c, b = p.c, p.b
        for x in (c, b, *p.controls):
            data["may_form"].append(shape(by[c.scene], x, b, c, flags))
        for x in p.controls:
            data["may_alignment"].extend(detail(c, x))
        offsets = [(t - v) / MS for t, v in zip(b.marks, c.marks)]
        data["may_copy"].append(
            dict(
                C=c.line,
                B=b.line,
                n_c=len(c.marks),
                n_b=len(b.marks),
                min_ms=min(offsets),
                max_ms=max(offsets),
                fixed=int(len(c.marks) == len(b.marks) and max(offsets) - min(offsets) <= 20),
                B_after_C2=",".join(f"{(t - c.marks[1]) / MS:.4f}" for t in b.marks),
            )
        )
    for subset in ((), FOCUS[:1], FOCUS[1:], FOCUS):
        change = {v.line for p in targets if p.c.line in subset for v in (p.c, p.b)}
        altered = {
            s: [
                x._replace(role=3 - x.role, focal=not x.focal) if x.line in change else x
                for x in seq
            ]
            for s, seq in by.items()
        }
        matches = [p for p in panel(altered, masks) if p.controls]
        data["may_swaps"].append(
            compare(
                ",".join(map(str, subset)) or "original", matches, groups={k: "May" for k in masks}
            )
        )
    for key, rows in data.items():
        write(out, key, rows)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
