"""Independent check of short intervals using Decimal, wave and direct integration.

Requires only the standard library and the two earlier independent checks.
"""

from collections import defaultdict
from decimal import Decimal as D
from itertools import accumulate
from pathlib import Path
import struct
import sys
import wave

import audit
from verify_later import excess, integral, equal


def seq(row, nmax):
    for j in range(1, min(nmax + 1, int(D(row["nClicks"])))):
        gap = D(row[f"ICI{j}"] or 0)
        if gap <= 0:
            return
        yield gap


def peaks(data, j):
    pixels = data[j - 1440 : j + 1200]
    n = len(pixels)
    if n != 2640:
        raise ValueError("crop")
    a = sum(x for x, _ in pixels)
    b = sum(y for _, y in pixels)
    values = [abs(x * n - a) + abs(y * n - b) for x, y in pixels]
    high = max(range(1200, 1681), key=lambda q: values[q])
    for q in range(1200, 1681):
        if (
            2 * values[q] >= values[high]
            and values[q] > values[q - 1]
            and values[q] >= values[q + 1]
        ):
            return j - 1440 + high, j - 1440 + q
    return (j - 1440 + high,) * 2


def raw(root, out, rows, gaps):
    inventory = {r["path"]: r["sha256"] for r in audit.load(Path(__file__).parent / "inputs.tsv")}
    order = list(dict.fromkeys(r["REC"] for r in rows[:218]))
    ids = sorted(
        range(2, 220), key=lambda i: (order.index(rows[i - 2]["REC"]), int(rows[i - 2]["Whale"]))
    )
    clips = dict(zip(ids, [n for n in range(1204, 1423) if n != 1390], strict=True))
    records = {
        (int(r["line"]), int(r["position"]), r["method"]): r
        for r in audit.load(out / "tiny_audio.tsv")
    }
    hits = 0
    import hashlib

    for i, clip in clips.items():
        v = gaps[i]
        if not v or min(v) >= D("8e-6"):
            continue
        file = f"S07/{clip}.wav"
        if hashlib.sha256((root / file).read_bytes()).hexdigest() != inventory[file]:
            raise ValueError(clip)
        with wave.open(str(root / file), "rb") as f:
            if (f.getframerate(), f.getsampwidth(), f.getnchannels()) != (120000, 2, 2):
                raise ValueError("format")
            pcm = list(struct.iter_unpack("<hh", f.readframes(f.getnframes())))
        marks = [round(60000 + 120000 * z) for z in accumulate(v, initial=D(0))]
        indices = [peaks(pcm, j) for j in marks]
        for j, gap in enumerate(v, 1):
            for m, method in enumerate(("strong", "early")):
                z = records.pop((i, j, method))
                assert int(z["clip"]) == clip
                assert int(z["frame_diff"]) == marks[j] - marks[j - 1]
                delta = indices[j][m] - indices[j - 1][m]
                assert int(z["peak_diff"]) == delta
                assert (gap < D("8e-6")) == (delta == 0)
            hits += int(gap < D("8e-6"))
    assert not records and hits == 9


def paths(root, mask, out):
    expected = {(int(x["C"]), x["rule"]): x for x in audit.load(out / "tiny_extreme.tsv")}
    by, on, off = audit.read(root, mask)
    for key in ("raw", "first", "last", "interval"):

        def variant(t):
            if key == "raw":
                return t
            h = D(".008")
            if key == "interval":
                return list(
                    accumulate((y - x for x, y in zip(t, t[1:]) if y - x >= h), initial=t[0])
                )
            if key == "first":
                return [t[0]] + [y for x, y in zip(t, t[1:]) if y - x >= h]
            return [x for x, y in zip(t, t[1:]) if y - x >= h] + [t[-1]]

        tracks = {g: [(i, variant(t), a, b) for i, t, a, b in vs] for g, vs in by.items()}
        index = {i: t for vs in tracks.values() for i, t, _, _ in vs}
        seen = 0
        for label, tag, i, b, k, u, ids, _, score in audit.scan(tracks, on, off):
            if label != "wearer" or (i, key) not in expected:
                continue
            r = expected[i, key]
            assert ids == r["controls"]

            def delta(x):
                a = index[x]
                return [v - a[k - 1] - u for v in a[k:]]

            d = excess([delta(i), *(delta(int(x)) for x in ids.split(","))], integral)
            equal(d, r["path"])
            seen += 1
        assert seen == 3


def verify(root, mask, out):
    rows = audit.load(
        root / "S19A/dswp-2014-2016-retagged-maor-2025.csv",
        "17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856",
    )
    old = audit.load(
        root / "S01/sperm-whale-dialogues.csv",
        "1856c8bf915cc5ae6f928aaa2036cbbc6ad8840bb6e4f6a96aaeb96953215da2",
    )
    gaps = {i: list(seq(r, 40)) for i, r in enumerate(rows, 2)}
    count = exact = agree = affected = 0
    records = {int(r["line"]): r for r in audit.load(out / "tiny_trace.tsv") if r["tiny"] == "1"}
    previous = defaultdict(list)
    for j, r in enumerate(old, 2):
        previous[r["REC"][2:6], int(r["Whale"] or 0)].append((j, r))
    for i, row in enumerate(rows, 2):
        skip = {j for j, x in enumerate(gaps[i], 1) if x < D("8e-6")}
        if not skip:
            continue
        rec = records.pop(i)
        affected += 1
        for j in skip:
            count += 1
            assert D(row[f"IPI{j}"]) == D(row[f"IPI{j + 1}"]) > 0
        candidates = sorted(
            (abs(D(row["TsTo"]) - D(r["TsTo"])), k, r)
            for k, r in previous[row["Tag"][-4:], int(row["Whale"])]
        )
        if not candidates or candidates[0][0] > D(".005"):
            assert not rec["old"]
            continue
        assert len(candidates) == 1 or candidates[1][0] > candidates[0][0]
        _, k, r = candidates[0]
        assert int(rec["old"]) == k
        agree += 1
        other = list(seq(r, 28))
        if other == [x for j, x in enumerate(gaps[i], 1) if j not in skip]:
            assert abs(sum(gaps[i]) - D(r["Duration"])) <= D("1e-7")
            exact += 1
            assert rec["drop_new"] == "1"
        else:
            assert rec["drop_new"] == "0"
    assert not records and (count, affected, agree, exact) == (58, 44, 42, 31)
    raw(root, out, rows, gaps)
    paths(root, mask, out)
    print("Checked 58 short gaps, 31 exact links, nine audio pairs and 12 path comparisons.")


if __name__ == "__main__":
    verify(*map(Path, sys.argv[1:]))
