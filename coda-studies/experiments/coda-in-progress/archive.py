"""Independent scenes for May tags, remote microphones and birth annotation layers."""

import argparse
from collections import Counter, defaultdict
import csv
from decimal import Decimal
from pathlib import Path
import re

import soundfile as sf
import xlrd

from context import verify
from news import select, history, forecast, compare as news_compare, detail as news_detail
from pending import ROOT, S, MS, Call, write, panel, difference, area, wait
from score import compare, curves
from flags import contact
from clock import lead
from continuum import evaluate, RANGES


def files(root, which, check=True):
    with open(ROOT / "inputs.tsv") as src:
        items = [x for x in csv.DictReader(src, delimiter="\t") if x["path"].split("/")[0] == which]
    if not items:
        raise ValueError(f"No {which} inputs")
    result = []
    for rec in items:
        path = root / rec["path"]
        if check:
            if path.stat().st_size != int(rec["bytes"]):
                raise ValueError(path.name)
            verify(path, rec["sha256"])
        result.append(path)
    return sorted(result)


def sheets(root, batch, check=True):
    paths = files(root, batch, check)
    may = batch == "S04"
    for j, path in enumerate(sorted(p for p in paths if p.suffix == ".xls"), 1):
        name = path.stem
        wav = path.with_suffix(".flac" if may else ".WAV")
        meta = sf.info(wav)
        assert meta.samplerate == (60000 if may else 96000)
        if may and meta.channels != 1:
            raise ValueError(name)
        stop = meta.frames * S // meta.samplerate
        book = xlrd.open_workbook(str(path)).sheet_by_index(0)
        rows = []
        empty = broken = outside = diff = 0
        for i in range(int(may), book.nrows):
            cells = book.row_values(i)
            vals = [v for v in cells[4 if may else 0 :] if v != ""]
            if not vals:
                empty += 1
                continue
            if may:
                f = bool(cells[1]) if cells[1] in (0, 1) else None
                r = 1 if f else 2 if f is False else 0
                t = tuple(round(Decimal(str(v)) * 10**9) * 10**7 for v in vals)
                if cells[0] != len(t):
                    diff += 1
            else:
                r, f = 0, None
                t = tuple(round(v * 10**12) * 10**4 for v in vals)
            broken += int(any(y <= x for x, y in zip(t, t[1:])))
            outside += sum(v < 0 or v > stop for v in t)
            rows.append(Call(j * 10000 + i + 1, (name, name, None), r, f, t))
        cohort = "core" if may else "remote"
        if may:
            if name in {"sw140b_Coda_19", "sw140b_Coda_21", "sw140b_Coda_26"}:
                cohort = "extra"
            elif name in {"sw140b_Coda_27", "sw143a_Coda_8"}:
                cohort = "disputed"
            elif any(x.focal is None for x in rows):
                cohort = "unknown"
        if broken or (empty and may):
            cohort = "invalid"
        info = dict(
            name=name,
            code=j,
            panel=cohort,
            seconds=stop / S,
            rows=len(rows),
            clicks=sum(len(x.marks) for x in rows),
            wearer=sum(x.focal is True for x in rows),
            unknown=sum(x.focal is None for x in rows),
            outside=outside,
            count_mismatch=diff,
            invalid_order=broken,
            empty=empty,
        )
        yield info, rows, (0, stop)


def birth(root):
    data = defaultdict(list)
    with open(files(root, "S05")[0], newline="", encoding="utf-8-sig") as src:
        for i, r in enumerate(csv.DictReader(src), 2):
            name = r["Recording"]
            z = r["SegmentWhale"]
            role = int(z) if z.isdigit() else 0
            marks = [round(Decimal(r["TfS"]) * S)]
            for j in range(1, 40):
                gap = Decimal(r["ICI" + str(j)] or "0")
                if not gap.is_finite() or gap <= 0:
                    break
                marks.append(marks[-1] + round(gap * S))
            data[name].append(
                Call(i, (name, name, None), role, False if role else None, tuple(marks))
            )
    return {k: (v, (-(10**30), 10**30)) for k, v in data.items()}


def chain(names):
    previous = None
    groups = {}
    for name in sorted(names):
        year, ordinal = re.sub("[a-z]$", "", name).split("-")
        if not previous or year != previous[0] or int(ordinal) - previous[1] > 5:
            group = name
        groups[name] = group
        previous = year, int(ordinal)
    return groups


def scene_set(collection, unlabelled):
    by, masks = {}, {}
    for name, (rows, limits) in collection.items():
        by[name, name, None] = (
            [x._replace(role=1, focal=True) for x in rows] if unlabelled else rows
        )
        masks[name] = limits
    return by, masks


def transfer(root, out):
    inventory = []
    items = defaultdict(dict)
    for source in ("S04", "Remote"):
        for info, seq, span in sheets(root, source):
            inventory.append(info)
            items[info["panel"]][info["name"]] = (seq, span)
    items["birth"] = birth(root)
    write(out, "files", inventory)
    print("sheets", Counter(x["panel"] for x in inventory))
    print("remote groups", len(set(chain(items["remote"]).values())))
    counts, curves_out, answers, opening = [], [], [], []
    logs, traces, stops, dates = [], [], [], []
    for key, coll in items.items():
        if key in ("invalid", "extra"):
            continue
        may = key in ("core", "disputed")
        groups = chain(coll) if key == "remote" else {name: key for name in coll}
        settings = (
            ["wearer", "both", "no_roles"]
            if may
            else ["layer", "no_roles"]
            if key == "birth"
            else ["no_roles"]
        )
        for kind in settings:
            label = f"{key}_{kind}"
            by, masks = scene_set(coll, kind == "no_roles")
            shared = set(contact([x for seq in by.values() for x in seq])[0])
            log = {}
            raw = list(
                panel(by, masks, anonymous=kind != "wearer", unassigned=kind == "no_roles", log=log)
            )
            for status, n in Counter(log.values()).items():
                logs.append(dict(panel=label, test="entry", reason=status, n=n))
            matched = [p for p in raw if p.controls]

            def keep(p):
                return shared.isdisjoint([x.line for x in (p.c, p.b, *p.controls)])

            clear = [p for p in matched if keep(p)]
            for p in raw:
                answers.append(
                    dict(
                        panel=label,
                        name=p.c.tag,
                        C=p.c.line,
                        B=p.b.line,
                        k=p.k,
                        u_ms=p.u / MS,
                        controls=",".join(str(z.line) for z in p.controls),
                        intact=int(keep(p)),
                        listed=int(len(p.c.marks) > p.k),
                        outcome=area(wait(p.c, p.k, p.u)) / MS,
                        delta=difference(p) / (60 * MS) if p.controls else None,
                    )
                )
            sections = [(label, matched), (label + "_clear", clear)]
            if may or key == "unknown":
                for date in ("140", "143"):
                    sections.append(
                        (
                            label + "_" + date,
                            [p for p in matched if p.c.tag.startswith("sw" + date)],
                        )
                    )
            for name, seq in sections:
                counts.append(compare(name, seq, groups=groups))
            curves_out.extend(curves(label, matched, groups))
            if kind == "wearer":
                conf = []
                for p in matched:
                    _, prior = lead(p.b.start, p.c.marks[p.k - 1])
                    if prior < 0 and p.k < len(p.c.marks):
                        lo, h = lead(p.b.start, p.c.marks[p.k])
                        conf.append((key, p.c.line, lo, h))
                for a, b in RANGES:
                    rs, _ = evaluate("direct", label, conf, a, b)
                    stops.extend(rs)
            if may and kind != "no_roles":
                log = {}
                options = list(select(by, masks, log, anonymous=kind == "both"))
                for status, n in Counter(log.values()).items():
                    logs.append(dict(panel=label, test="opening", reason=status, n=n))
                vals = [o for o in options if history(o) == "eligible"]
                traces.extend(news_detail(label, o, shared, {}, groups) for o in options)
                for sub in ("combined", "140", "143", "clear"):
                    sel = [
                        o
                        for o in vals
                        if sub == "combined"
                        or o.c.tag.startswith("sw" + sub)
                        or (sub == "clear" and shared.isdisjoint(o.involved))
                    ]
                    opening.append(
                        news_compare(label + "_" + sub, [forecast(o, groups) for o in sel])
                    )
            for tag in coll:
                sub = [p for p in matched if p.c.tag == tag]
                dates.append(
                    dict(
                        panel=label,
                        name=tag,
                        group=groups[tag],
                        eligible=sum(p.c.tag == tag for p in raw),
                        cases=len(sub),
                        no_more=sum(p.k == len(p.c.marks) for p in sub),
                        clear=sum(keep(p) for p in sub),
                        delta=compare(label, sub, groups=groups)["mean"],
                    )
                )
    for label, rows in [
        ("transfer", counts),
        ("transfer_news", opening),
        ("transfer_clock", stops),
        ("transfer_cases", answers),
        ("transfer_curve", curves_out),
        ("transfer_labels", logs),
        ("transfer_updates", traces),
        ("transfer_files", dates),
    ]:
        write(out, label, rows)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    transfer(args.data, args.out)
