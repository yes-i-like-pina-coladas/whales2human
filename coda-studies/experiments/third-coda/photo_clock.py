"""Independent clock support from fluke times and three raw pressure series."""

import datetime as dt
from collections import defaultdict
from itertools import product

import numpy as np
from openpyxl import load_workbook
from scipy.io import loadmat

from records import DEPLOY, MS, rows
from wearer_geometry import GUARDS

# @vectorvp #2858 after #2511. March 31 uses one camera clock under #2023.
FLUKE = set("F NNF ESCF FF ESF SLOWF NN1F NN2F FFF NNFFCF F/D".split()) | {"NNF FCF"}
NAMES = {"090a": 5560, "090b": 5151, "090c": 6058}
NOMINAL = {
    "090a": 8 * 3600 + 54 * 60 + 11,
    "090b": 9 * 3600 + 18 * 60 + 20,
    "090c": 10 * 3600 + 14 * 60,
}
FIRST, LAST = 4 * 3600, 17 * 3600 + 30 * 60


def photos(path):
    book = load_workbook(path, read_only=True, data_only=True)
    table = book.active.iter_rows(values_only=True)
    header = list(next(table))
    indices = [header.index(k) for k in ("DateTime", "Part", "IDN")]
    times = defaultdict(list)
    for row in table:
        t, part, ident = (row[i] for i in indices)
        if not isinstance(t, dt.datetime) or t.date() != dt.date(2015, 3, 31):
            continue
        if str(part).upper() not in FLUKE or not str(ident).isdigit() or int(ident) <= 0:
            continue
        times[int(ident)].append(round((t - dt.datetime(2015, 3, 31)).total_seconds()))
    book.close()
    return {i: sorted(set(v)) for i, v in times.items()}


def groups(xs, gap):
    return [t for j, t in enumerate(xs) if not j or t - xs[j - 1] > gap]


def depths(paths):
    out = {}
    for path in paths:
        tag = path.name[5:9]
        if tag in NAMES:
            raw = loadmat(path, variable_names=["p", "fs"])
            assert raw["fs"].item() == 10
            p = raw["p"].astype(float).flatten()
            v = p[: len(p) // 10 * 10].reshape(-1, 10)
            valid = np.isfinite(v) & (v >= -5) & (v <= 1300)
            good = valid.sum(axis=1) >= 6
            series = np.full(len(v), np.nan)
            series[good] = np.nanmedian(np.where(valid, v, np.nan)[good], axis=1)
            out[tag] = series
    return out


def starts(series, on, off, threshold, minimum):
    state = np.r_[False, series[:off] > threshold, False]
    boundaries = np.flatnonzero(state[1:] != state[:-1]).reshape(-1, 2)
    return [int(i) for i, j in boundaries if i > on and np.max(series[i:j]) >= minimum]


def residuals(tails, dives, clock, tol):
    """Earliest compatible observation pair. Ordered interval matching."""
    j = 0
    fits = []
    for t in tails:
        start = t - clock
        while j < len(dives) and dives[j] < start - tol:
            j += 1
        if j == len(dives):
            break
        if dives[j] <= start + tol:
            fits.append(start - dives[j])
            j += 1
    return fits


def scan(tails, dives, tol):
    choices = set()
    for t, s in product(tails, dives):
        choices.update(range(max(FIRST, t - s - tol), min(LAST, t - s + tol) + 1))
    # No other whole second can match even one tail event.
    return {u: residuals(tails, dives, u, tol) for u in sorted(choices)}


def runs(options):
    left = prior = None
    for v in sorted(options):
        if prior is not None and prior + 1 != v:
            yield left, prior
        if prior is None or prior + 1 != v:
            left = v
        prior = v
    if prior is not None:
        yield left, prior


def compare(out, settings, by):
    for left, right in [("090a", "090c"), ("090b", "090c"), ("090a", "090b")]:
        ref = NOMINAL[left] - NOMINAL[right]
        if by[left] and by[right]:
            lo = min(by[left]) - max(by[right])
            hi = max(by[left]) - min(by[right])
            error = max(ref - lo, hi - ref)
            guard = next((x for x in GUARDS if x >= error + 3), None)
            acoustic = max(abs(lo + 1449.7), abs(hi + 1449.7)) if right == "090b" else None
        else:
            lo = hi = error = guard = acoustic = None
        out.put(
            "clock_support",
            "threshold minimum gap need tol names left right choices_left choices_right nominal low high max_change guard acoustic_max",
            *settings,
            left,
            right,
            len(by[left]),
            len(by[right]),
            ref,
            lo,
            hi,
            error,
            guard,
            acoustic,
        )


def align(out, path, paths):
    raw = photos(path)
    series = depths(paths)
    times = {r["tag"][-4:]: (int(r["on_whale_s"]), int(r["off_whale_s"])) for r in rows(DEPLOY)}
    for threshold, minimum in [(5, 10), (5, 100), (10, 100)]:
        dives = {k: starts(series[k], *times[k], threshold, minimum) for k in NAMES}
        for gap in (20, 120):
            settings = [(3, 5)]
            if (threshold, minimum, gap) == (5, 10, 20):
                settings.extend([(2, 5), (3, 10), (2, 10)])
            for need, tol in settings:
                prefix = (threshold, minimum, gap, need, tol)
                keep = defaultdict(set)
                other = defaultdict(set)
                for k, who in NAMES.items():
                    for ident in sorted(raw):
                        if ident != who and (need, tol) != (3, 5):
                            continue
                        tails = groups(raw[ident], gap)
                        if len(tails) < need and ident != who:
                            continue
                        tests = scan(tails, dives[k], tol)
                        selected = {t for t, v in tests.items() if len(v) >= need}
                        nominal = tests.get(NOMINAL[k], [])
                        if ident == who:
                            keep[k].update(selected)
                        elif not selected:
                            continue
                        other[k].update(selected)
                        best = max(map(len, tests.values()), default=0)
                        out.put(
                            "clock_departures",
                            "threshold minimum gap need tol tag candidate proposed photographs dives nominal_n residual_min residual_max best support intervals",
                            *prefix,
                            k,
                            ident,
                            ident == who,
                            len(tails),
                            len(dives[k]),
                            len(nominal),
                            min(nominal, default=None),
                            max(nominal, default=None),
                            best,
                            len(selected),
                            len(list(runs(selected))),
                        )
                        for a, b in runs(selected):
                            out.put(
                                "clock_options",
                                "threshold minimum gap need tol tag candidate first_s last_s min_hits max_hits",
                                *prefix,
                                k,
                                ident,
                                a,
                                b,
                                min(len(tests[i]) for i in range(a, b + 1)),
                                max(len(tests[i]) for i in range(a, b + 1)),
                            )
                compare(out, (*prefix, "proposed"), keep)
                if (need, tol) == (3, 5):
                    compare(out, (*prefix, "all"), other)


def contested(out, source, pairs, bank):
    for line, (a, b, _, _) in pairs.items():
        for call in (*a[:2], *b[:2]):
            others = [x for x in bank[call.tag].calls if x.line != call.line]
            same, different = set(), set()
            matches = 0
            for i, t in enumerate(call.clicks, 1):
                for candidate in others:
                    for m in candidate.clicks:
                        if abs(m - t) <= 2 * MS:
                            matches += 1
                            (same if call.n == candidate.n else different).add(i)

            def seq(s):
                return ",".join(map(str, sorted(s))) or None

            out.put(
                "clock_disputes",
                "source line tag call clicks matches disputed onset same_count_indices different_count_indices",
                source,
                line,
                call.tag,
                call.line,
                call.n,
                matches,
                len(same | different),
                1 in (same | different),
                seq(same),
                seq(different),
            )
