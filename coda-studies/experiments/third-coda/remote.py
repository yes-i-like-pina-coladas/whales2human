"""Independent recording dates, without verified individuals. See remote.md."""

from collections import Counter, defaultdict
from functools import partial
from itertools import pairwise

import numpy as np

from records import MS, S, Timeline, Train, instrument, reference, same_shape
from windows import ARMS, arm, copy_or_share


def envelope_lag(e, fs):
    """Lag of maximum Pearson correlation of the overlap using running sums."""
    lag = np.arange(int(0.0018 * fs), int(0.005 * fs))
    size = len(e) - lag
    total = np.r_[0, np.cumsum(e)]
    square = np.r_[0, np.cumsum(e**2)]
    left = total[size]
    right = total[-1] - total[lag]
    lv = square[size] - left * left / size
    rv = square[-1] - square[lag] - right * right / size
    xy = np.correlate(e, e, "full")[len(e) - 1 + lag] - left * right / size
    with np.errstate(divide="ignore", invalid="ignore"):
        corr = np.where((lv > 0) & (rv > 0), xy / np.sqrt(lv * rv), -np.inf)
    if np.isfinite(corr).any():
        return lag[np.argmax(np.where(np.isfinite(corr), corr, -np.inf))] * 1000 / fs


def alternative(samples, fs, seconds):
    env = []
    for t in seconds:
        i = int(t * fs)
        start = i - int(0.002 * fs)
        if start < 0 or i + int(0.0115 * fs) > len(samples):
            continue
        j = start + np.argmax(abs(samples[start : i + int(0.004 * fs)]))
        e = np.convolve(abs(samples[j : j + int(0.0075 * fs)]), np.ones(9) / 9, "same")
        if e.max() > 0:
            env.append(e / e.max())
    if len(env) < 4:
        return
    z = envelope_lag(np.mean(env, 0), fs)
    if z is None:
        return
    estimate = [envelope_lag(e, fs) for e in env]
    if 5 * sum(u is not None and abs(z - u) < 0.06 for u in estimate) >= 3 * len(env):
        return z


def event(name, i, x):
    return Train(name, i, (name,), 0, None, len(x), tuple(x), tuple(b - a for a, b in pairwise(x)))


def measured(paths):
    import soundfile as sf
    import xlrd
    from scipy.signal import fftconvolve, firwin

    method = instrument("remote_shortage")
    files = sorted(p for p in paths if p.suffix == ".xls")
    groups = method.merged({method.encounter(p.stem) for p in files})
    for sheet in files:
        name = sheet.stem
        wav = sheet.with_suffix(".WAV")
        assert wav in paths
        book = xlrd.open_workbook(sheet).sheet_by_index(0)
        calls = []
        train = {}
        for i in range(book.nrows):
            z = [float(c) for c in book.row_values(i) if c != ""]
            if len(z) < 2:
                continue
            ticks = [round(t * 10**12) * (S // 10**12) for t in z]
            x = event(name, i + 1, ticks)
            if min(x.gaps) <= 0:
                raise ValueError(f"{name}, row {i + 1}")
            calls.append(x)
            train[x] = z
        raw, fs = sf.read(wav, always_2d=True)
        end = len(raw) * S // fs
        data = raw.mean(axis=1)
        del raw
        trace = method.bandpass(data, fs)
        first = {}
        for x, times in train.items():
            value, ratio, count = method.coda_ipi(trace, fs, times)
            first[x] = value if count >= 4 and ratio >= 0.6 else None
        masked = {}
        for x, times in train.items():
            alone = [
                t
                for raw_t, t in zip(x.clicks, times)
                if not any(
                    abs(raw_t - other) <= 15 * MS for v in calls if x != v for other in v.clicks
                )
            ]
            val, ok, n = method.coda_ipi(trace, fs, alone)
            masked[x] = val if n >= 4 and ok >= 0.6 else None
        del trace
        y = fftconvolve(data, firwin(801, [1200, 22000], fs=fs, pass_zero=False), "same")
        del data
        second = {x: alternative(y, fs, times) for x, times in train.items()}
        del y
        yield Timeline(calls), groups[method.encounter(name)], end, first, second, masked


def distinct(x, y, same, apart):
    if any(t is None for t in (*x, *y)):
        return "unknown"
    if all(abs(a - b) <= same + 1e-12 for a, b in zip(x, y)):
        return "same"
    if all(abs(a - b) >= apart - 1e-12 for a, b in zip(x, y)):
        return "different"
    return "unknown"


def return_mark(tl, read, loose, w):
    """Decision guard already passed. Unknowns are not verified silence."""
    a, b, c, k, t = w
    for v in tl.segment(t + 1, t + 10 * S):
        role = read(v, c)
        if role == "different" or (role == "unknown" and loose):
            continue
        if tl.tied(v):
            return "tied", None
        if role != "same" or v.n < 3 or any(read(v, r) != "different" for r in (a, b)):
            return "uncertain", None
        return ("five" if v.n == 5 else "other"), v
    return "unlisted", None


def screen(tl, limit, read, loose):
    kept = []
    flow = Counter()
    for a, b in pairwise(tl.calls):
        k = arm(a, b)
        if not k or tl.tied(a) or tl.tied(b) or min(a.n, b.n) < 3:
            continue
        flow[k, "pairs"] += 1
        if copy_or_share(a, b):
            continue
        flow[k, "clean"] += 1
        if read(a, b) != "different":
            continue
        flow[k, "apart"] += 1
        c = next(
            (
                x
                for x in reversed(tl.before(a))
                if read(x, a) == "different" and read(x, b) == "different"
            ),
            None,
        )
        if not c or tl.tied(c) or c.end >= a.t:
            continue
        flow[k, "prior"] += 1
        t = max(a.end, b.end) + S
        if limit is not None and (a.t < 30 * S or t + 14 * S > limit):
            continue
        flow[k, "inside"] += 1
        veto = {"same"} if loose else {"same", "unknown"}
        if any(
            v != a and v != b and v.end >= a.t and read(v, c) in veto
            for v in tl.segment(a.t - tl.longest, t)
        ):
            continue
        flow[k, "kept"] += 1
        kept.append((a, b, c, k, t))
    return sorted(kept, key=lambda w: (w[-1], w[0].t, w[0].line)), flow


def audit(out, bank, label, tl, group, limit, fingerprints, same, apart):
    compare = partial(distinct, same=same, apart=apart)

    def read(x, y):
        return compare(fingerprints[x], fingerprints[y])

    selections = []
    rec = tl.calls[0].tag
    for loose in (False, True):
        ws, flow = screen(tl, limit, read, loose)
        for k in ARMS:
            out.put(
                "stream_screen" if label in ("Hilbert", "agree", "envelope") else "array_screen",
                "rule group recording loose class rows measured pairs clean apart prior inside kept",
                label,
                group,
                rec,
                loose,
                k,
                len(tl.calls),
                sum(None not in v for v in fingerprints.values()),
                *(flow[k, v] for v in ("pairs", "clean", "apart", "prior", "inside", "kept")),
            )
        for control in ("stagger", "offset"):
            result = {k: Counter() for k in ("near", control)}
            stop = None
            for w in ws:
                a, b, c, k, t = w
                if k not in result or (stop is not None and a.t <= stop):
                    continue
                stop = t + 10 * S
                status, answer = return_mark(tl, read, loose, w)
                if not loose and control == "stagger":
                    selections.append((a, b, c, answer, k, status))
                result[k][status] += 1
                result[k]["prefive"] += int(c.n == 5)
                result[k]["windows"] += 1
            for k, counts in result.items():
                bank[label, loose, control, k][group].update(counts)

    return selections


def sound_check(out, tl, selected, first, second, masked):
    for a, b, prior, c, k, status in selected:
        trio = [a, b, prior] + ([c] if c else [])

        def consistent(measure):
            def apart(u, v):
                return distinct([measure[u]], [measure[v]], 0.05, 0.10) == "different"

            return (
                apart(a, b)
                and apart(a, prior)
                and apart(b, prior)
                and (
                    not c
                    or (
                        distinct([measure[c]], [measure[prior]], 0.05, 0.10) == "same"
                        and apart(a, c)
                        and apart(b, c)
                    )
                )
            )

        out.put(
            "acoustic_check",
            "recording row_A class status agreement_A agreement_B agreement_prior agreement_C alt_class masked_class start_gap_ms overlap_ms intervening from_end_s same_count same_rhythm",
            a.tag,
            a.line,
            k,
            status,
            *(second[x] is not None and abs(first[x] - second[x]) <= 0.05 + 1e-12 for x in trio),
            *([None] if not c else []),
            consistent(second),
            consistent(masked),
            (b.t - a.t) / MS,
            max(0, min(a.end, b.end) - b.t) / MS,
            tl.pos[c.line] - tl.pos[b.line] - 1 if c else None,
            (c.t - max(a.end, b.end)) / S if c else None,
            c.n == prior.n if c else None,
            same_shape(c, prior) if c else None,
        )


def finish(out, bank):
    for (label, loose, control, k), by in sorted(bank.items()):
        v = sum(by.values(), Counter())
        joint = bank[label, loose, control, "near" if k == control else control]
        yes = {g for g, z in by.items() if z["five"] + z["other"]}
        pairs = {g for g in yes if joint[g]["five"] + joint[g]["other"]}
        out.put(
            "streams" if label in ("Hilbert", "agree", "envelope") else "array_streams",
            "rule loose control class groups opportunities prev_five known_groups paired_groups five other uncertain tied unlisted",
            label,
            loose,
            control,
            k,
            len(by),
            v["windows"],
            v["prefive"],
            len(yes),
            len(pairs),
            *(v[z] for z in ("five", "other", "uncertain", "tied", "unlisted")),
        )


def analyze(out, paths):
    bank = defaultdict(lambda: defaultdict(Counter))
    for tl, g, limit, first, second, masked in measured(paths):
        both = {
            x: (v, second[x])
            if v is not None and second[x] is not None and abs(v - second[x]) <= 0.05 + 1e-12
            else (None, None)
            for x, v in first.items()
        }
        for name, f in [("Hilbert", first), ("envelope", second), ("agree", both)]:
            measures = f if name == "agree" else {x: (v,) for x, v in f.items()}
            selected = audit(out, bank, name, tl, g, limit, measures, 0.05, 0.10)
            if name == "Hilbert":
                sound_check(out, tl, selected, first, second, masked)
    finish(out, bank)


def hawaii(out):
    bank = defaultdict(lambda: defaultdict(Counter))
    arrays = array_screen(out, bank)
    finish(out, bank)
    return arrays


def array_screen(out, bank):
    arrays = {}
    loader = instrument("near_join")
    for path, key in [("near-join-calls.csv", "array"), ("far-groups-codas.csv", "distant")]:
        reference(path)
        for n in (3, 4):
            for day, rows in loader.load(path, n).items():
                measures = {
                    event(day, i, [round(t * 1e6) * (S // 10**6) for t in ts]): (d,)
                    for i, (_, _, d, ts) in enumerate(rows)
                }
                tl = Timeline(measures)
                selected = audit(out, bank, key + str(n), tl, day, None, measures, 0.3, 1)
                if key == "distant":
                    arrays[n] = (measures, selected)
    return arrays
