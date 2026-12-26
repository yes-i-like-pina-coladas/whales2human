"""Cohort and coverage only. No listener outcomes from unverified roles."""

from pathlib import Path
import sys
import itertools
from collections import Counter
from scipy.io import loadmat
from records import Stages, calls, check, roster, pairs, stereo_files, PRIMARY, PAIRED


def coverage_windows(by):
    clips = stereo_files(by)
    return {
        c.line: (c.rec, c.start - 0.5, c.start + c.duration + 0.5)
        for c in by["061b"]
        if c.line in clips
    }


def covered(clips, rec, a, b):
    # Nominal union of cropped recordings, allowing at most a sample of rounding.
    end = a
    for start, stop in sorted((u, v) for k, u, v in clips.values() if k == rec):
        if start <= end + 1 / 120000:
            end = max(stop, end)
    return end >= b


def listed_c(by, ss, st, clips):
    out = Counter()
    for s, w, o in pairs(ss):
        down = st.stage(s.tag, w.start) == "descent"

        def add(kind):
            out["any", kind] += 1
            if down:
                out["down", kind] += 1

        add("all")
        if w.label == o.label or w.rec != o.rec or not (w.complete and o.complete):
            continue
        add("two")
        seq = [
            c for c in by[s.tag] if c.rec == w.rec and c.label not in [w.label, o.label]
        ]
        a = min(w.start, o.start)
        end = max(w.end, o.end) + 1
        previous = sorted(
            [c for c in seq if a - 30 <= c.start < a], key=lambda c: c.start
        )
        if not previous or (
            len(previous) > 1 and previous[-1].start == previous[-2].start
        ):
            continue
        add("third-role")
        role = previous[-1].label
        if any(c.label == role and c.end >= a and c.start <= end for c in seq):
            continue
        add("at risk")
        if w.line not in clips or o.line not in clips:
            continue
        add("stereo pair")
        if covered(clips, w.rec, a, end + 10):
            add("nominal continuous")
    print("C selected by earlier label", dict(sorted(out.items())))


def clear(w, o):
    if min(w.n, o.n) < 3 or not (w.complete and o.complete):
        return False
    if min(abs(a - b) for a, b in itertools.product(w.t, o.t)) <= 0.002 + 1e-10:
        return False
    return not (w.n == o.n and all(abs(x - y) <= 0.01 for x, y in zip(w.gaps, o.gaps)))


def wearer_c(by, ss, st, clips, stops):
    cnt = Counter()
    dates = Counter()
    for s in ss:
        seq = sorted(s.wear + s.other, key=lambda x: (x.start, x.line))
        for w, o in itertools.pairwise(seq):
            if w.wearer or o.wearer or w.label == o.label or w.rec != o.rec:
                continue
            delta = o.start - w.start
            if not (0 < delta <= 1.5):
                continue
            label = "near" if delta < 0.150 else "far"
            phase = st.stage(s.tag, w.start)

            def add(name):
                cnt[label, name] += 1
                if phase == "descent":
                    cnt[label + "-C-down", name] += 1

            add("two")
            if not clear(w, o):
                continue
            add("distinct marks")
            a = w.start
            end = max(w.end, o.end) + 1
            if any(c.wearer and c.end >= a and c.start <= end for c in by[s.tag]):
                continue
            add("at risk")
            start, stop = st.wear[s.tag]
            if a - 30 < start or end + 10 > min(stop, stops[s.tag]):
                continue
            add("depth")
            dates[label, s.tag] += 1
            if s.tag in PAIRED:
                add("3-tag date")
                if concurrent(st, stops, s.tag, a - 30, end + 10, 10):
                    add("3-tag window")
            if w.line in clips and o.line in clips:
                add("stereo pair")
                if covered(clips, w.rec, a, end + 10):
                    add("nominal continuous")
    keys = [
        "two",
        "distinct marks",
        "at risk",
        "depth",
        "3-tag date",
        "3-tag window",
        "stereo pair",
        "nominal continuous",
    ]
    print("wearer as C", keys)
    for label in ["near", "near-C-down", "far", "far-C-down"]:
        print(label, [cnt[label, x] for x in keys])
    print("depth cohort tag counts", dict(sorted(dates.items())))


def concurrent(st, stops, tag, a, b, margin):
    for k, d in {tag: 0, **PAIRED[tag]}.items():
        lo, hi = st.wear[k]
        if a + d - margin < lo or b + d + margin > min(hi, stops[k]):
            return False
    return True


def clocks(by, ss, st, clips, stops):
    for tag in PAIRED:
        print(
            tag, "S19A coverage", [(k, len(by.get(k, []))) for k in [tag, *PAIRED[tag]]]
        )
        for margin in [0, 5, 10]:
            valid = Counter()
            for s, w, o in pairs(ss):
                if s.tag != tag:
                    continue
                a = min(w.start, o.start)
                end = max(w.end, o.end) + 1
                if concurrent(st, stops, s.tag, a - 30, end + 10, margin):
                    label = "down" if st.stage(tag, w.start) == "descent" else "other"
                    valid[label] += 1
                    if w.line in clips and o.line in clips:
                        valid[label + "-stereo"] += 1
                        if covered(clips, w.rec, a - 30, end + 10):
                            valid[label + "-full"] += 1
            print(
                "  margin", margin, "nominal three sensors", dict(sorted(valid.items()))
            )


def main(root):
    st = Stages()
    tags = sorted(set(PRIMARY).union(*[set(x) for x in PAIRED.values()]))
    files = check(root, True, tags)
    stops = {}
    for tag, file in files.items():
        d = loadmat(file, variable_names=["p", "fs"])
        stops[tag] = d["p"].size / float(d["fs"].item())
    print("checked S06 time limits", len(stops), "files")
    by = calls(root)
    ss = roster(by)
    clips = coverage_windows(by)
    listed_c(by, ss, st, clips)
    wearer_c(by, ss, st, clips, stops)
    clocks(by, ss, st, clips, stops)
    print(
        "S07 coverage limited to tag 061b. No third independently identified, continuously recorded receiver."
    )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
