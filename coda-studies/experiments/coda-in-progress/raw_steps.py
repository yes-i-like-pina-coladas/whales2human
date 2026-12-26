"""Independent short-window estimates from the two public audio subsets."""

import argparse
from collections import Counter
from fractions import Fraction
from pathlib import Path
from statistics import median

import numpy as np
from scipy.stats import spearmanr
import soundfile as sf

from archive import sheets, scene_set
from flags import contact
from pending import GROUP, MAIN, MAIN_SHA, S, panel, read, records, scenes, wear, write
from spectra import (
    UNIT,
    buckets,
    center,
    comparison,
    dbs,
    examples,
    extract,
    linked,
    pairs_table,
    rms,
)
from stereo import bank


def estimate(raw, fs, locations):
    radius = fs // 500
    half = fs // 2000
    size = {60000: 512, 120000: 1024}[fs]
    window = np.hanning(half * 2)
    bins = buckets(np.fft.rfftfreq(size, d=1 / fs))
    for j, t in enumerate(locations, 1):
        a = round(Fraction(t * fs, S))
        if a < radius or a + radius >= len(raw):
            yield j, None, "edge"
            continue
        search = raw[a - radius : a + radius + 1]
        peak = a - radius + np.argmax(abs(search - search.mean()))
        if peak < half or peak + half > len(raw):
            yield j, None, "edge"
            continue
        v = raw[peak - half : peak + half]
        if len(v) != 2 * half:
            raise ValueError("incomplete cut")
        power = abs(np.fft.rfft(window * (v - v.mean()), n=size)) ** 2
        y = center(power, bins)
        flag = "invalid" if y is None else "clipped" if np.max(abs(v)) >= 0.999 else "ok"
        yield j, y, flag


def audio(root):
    by, masks = scene_set(
        {r["name"]: (seq, span) for r, seq, span in sheets(root, "S04") if r["panel"] == "core"},
        False,
    )

    def monaural():
        for key, seq in by.items():
            raw, fs = sf.read(root / "S04" / (key[0] + ".flac"))
            for c in seq:
                if c.focal:
                    yield c, estimate(raw, fs, c.marks)

    calls, broken = read(root)
    yield (
        "S04",
        monaural(),
        panel(by, masks),
        {key[0]: "May" for key in by},
        [x for seq in by.values() for x in seq],
    )
    seq, raw, _ = bank(root)

    def stereo():
        for c in seq:
            if c.focal:
                t = [v - c.start + S // 2 for v in c.marks]
                yield c, estimate(raw[c.line][:, 0] / 32768.0, 120000, t)

    pairs = [p for p in panel(scenes(calls), wear()) if p.c.line <= 219 and p.b.line <= 219]
    yield ("S07", stereo(), pairs, GROUP, calls)


def association(measure, band, code, near, quality):
    entries = []
    for i, rec in measure.items():
        spec = band.get(i, {})
        label = code.get(i, {})
        for j in rec:
            if j + 1 not in rec or j not in spec or j + 1 not in spec:
                continue
            switch = int(label[j] != label[j + 1]) if j in label and j + 1 in label else None
            entries.append(
                (
                    rms(rec[j], rec[j + 1]) / UNIT,
                    rms(spec[j], spec[j + 1]) / UNIT,
                    switch,
                    {j, j + 1}.isdisjoint(near.get(i, ())),
                    i,
                )
            )
    for key in ("all", "far", "switch", "stable"):
        rows = [
            r
            for r in entries
            if key == "all"
            or key == "far"
            and r[3]
            or (key == "switch" and r[2] == 1)
            or (key == "stable" and r[2] == 0)
        ]

        def rank(k, other):
            a = [r[k] for r in rows if r[k] is not None and r[other] is not None]
            b = [r[other] for r in rows if r[k] is not None and r[other] is not None]
            return float(spearmanr(a, b).statistic) if min(len(set(a)), len(set(b))) > 1 else None

        yield dict(
            quality=quality,
            subset=key,
            steps=len(rows),
            lines=len({x[-1] for x in rows}),
            median_raw=median([r[0] for r in rows]) if rows else None,
            median_published=median([r[1] for r in rows]) if rows else None,
            rank_steps=rank(0, 1),
            rank_raw_switch=rank(0, 2),
            rank_published_switch=rank(1, 2),
        )


def run(root, out):
    calls, broken = read(root)
    rows = dict(enumerate(records(root / MAIN, MAIN_SHA), 2))
    band, code, _ = linked(calls, broken, rows, dbs(root))
    stats, counts, details, relation, singles = [], [], [], [], []
    for name, tracks, panel_rows, groups, all_calls in audio(root):
        unclipped = {}
        total = {}
        tally = Counter()
        for c, seq in tracks:
            a, b = {}, {}
            for j, value, flag in seq:
                tally[flag] += 1
                if value is not None:
                    b[j] = value
                    if flag == "ok":
                        a[j] = value
            unclipped[c.line] = a
            total[c.line] = b
        counts.append(
            dict(
                archive=name,
                rows=len(total),
                marks=sum(tally.values()),
                ok=tally["ok"],
                clipped=tally["clipped"],
                edge=tally["edge"],
                invalid=tally["invalid"],
            )
        )
        near = contact(all_calls, 10)[1]
        pairs = [p for p in panel_rows if p.controls]
        for rule, profile in [("unclipped", unclipped), ("all", total)]:
            if name == "S07":
                relation.extend(association(profile, band, code, near, rule))
                singles.extend(examples(all_calls[:218], profile, code, near, name + "_" + rule))
            for far in [False, True]:
                for ords, step in [
                    ((0, 1), "across"),
                    ((-1, 0, 1), "complete"),
                    ((0, 2), "0 to 2"),
                    ((1, 2), "1 to 2"),
                ]:
                    sets = list(extract(pairs, profile, ords, exclude=near if far else None))
                    ans = comparison(sets, ords[-2:], groups)
                    ans["verdict"] = "descriptive"
                    stats.append(dict(source=name, quality=rule, far=int(far), step=step, **ans))
                    if step == "complete":
                        ans = comparison(sets, (-1, 0), groups)
                        ans["verdict"] = "descriptive"
                        stats.append(
                            dict(source=name, quality=rule, far=int(far), step="before", **ans)
                        )
                    elif step == "across":
                        details.extend(
                            dict(source=name, quality=rule, far=int(far), **r)
                            for r in pairs_table(sets, groups)
                        )
    for label, values in [
        ("stats", stats),
        ("counts", counts),
        ("details", details),
        ("correlations", relation),
        ("examples", singles),
    ]:
        write(out, "raw_" + label, values)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
