"""Adversarial annotation screens. None is a source-identity certificate."""

from collections import defaultdict
from functools import lru_cache
from itertools import combinations

from records import MS, S
from windows import arm, copy_or_share


def long_stretch(tl):
    groups = []
    end = None
    for x in tl.calls:
        if x.focal is None:
            continue
        if not x.focal:
            nearby = tl.segment(
                x.t - max(tl.longest + MS, 2 * S), x.t + max(x.duration + MS, 2 * S)
            )
            if any(
                y.focal
                and (
                    any(abs(a - b) <= MS for a in x.clicks for b in y.clicks)
                    or (
                        abs(x.t - y.t) <= 2 * S
                        and x.n == y.n
                        and len(x.gaps) == len(y.gaps)
                        and all(abs(a - b) <= 10 * MS for a, b in zip(x.gaps, y.gaps))
                    )
                )
                for y in nearby
            ):
                continue
        if end is None or x.t > end + 30 * S:
            groups.append([])
            end = x.end
        end = max(end, x.end)
        groups[-1].append(x)
    return {
        x.line: i
        for i, g in enumerate(groups)
        if max(z.end for z in g) - g[0].t >= 25 * S and 2 <= sum(z.focal for z in g) <= len(g) - 2
        for x in g
    }


def equal_gaps(x, y):
    return (
        x.n == y.n
        and len(x.gaps) == len(y.gaps) == x.n - 1
        and x.n >= 2
        and all(abs(a - b) <= 2 * MS for a, b in zip(x.gaps, y.gaps))
    )


def repeated_pair(w, v):
    return (equal_gaps(w.a, v.a) and equal_gaps(w.b, v.b)) or (
        equal_gaps(w.a, v.b) and equal_gaps(w.b, v.a)
    )


def links(tags, other, x):
    if x.tag not in other:
        return "missing_tag"
    candidates = other[x.tag].segment(x.t - 2 * MS, x.t + 2 * MS)
    if len(candidates) != 1:
        return "no_start" if not candidates else "ambiguous"
    y = candidates[0]
    if len(tags[x.tag].segment(y.t - 2 * MS, y.t + 2 * MS)) != 1:
        return "ambiguous"
    if not x.full or not y.full or not equal_gaps(x, y):
        return "form_disagreement"
    if x.focal != y.focal:
        return "wearer_disagreement"
    if x.who != y.who:
        return "number_disagreement"
    return "agrees"


def audit(tags, other):
    index = defaultdict(list)
    for tag, tl in tags.items():
        for x in tl.calls:
            if x.focal is not False:
                index[tag[:3], x.n].append(x)
    stretches = {tag: long_stretch(tl) for tag, tl in tags.items()}

    @lru_cache(None)
    def mark(x):
        wait = (
            [y for y in index[x.tag[:3], x.n] if y.tag != x.tag and equal_gaps(x, y)]
            if x.focal
            else []
        )
        info = {
            "other_table": links(tags, other, x),
            "short_gap": min(x.gaps) < 15 * MS,
            "double": any(y.focal is True for y in wait),
            "unresolved": any(y.focal is None for y in wait),
        }
        return info

    def flags(w, label):
        tl = tags[w.tag]
        xs = (w.a, w.b) + ((label.c,) if label.c else ())
        data = [mark(x) for x in xs]
        extra = same = overlap = False
        for x in xs:
            for y in tl.segment(
                x.t - max(2 * S, tl.longest + 2 * MS), x.t + max(2 * S, x.duration + 2 * MS)
            ):
                if y == x:
                    continue
                concurrent = y.end >= x.t and y.t <= x.end
                if concurrent and y.who == x.who and x.scene == y.scene:
                    same = True
                if x in (w.a, w.b) and y in (w.a, w.b):
                    continue
                if copy_or_share(x, y):
                    extra = True
                if abs(x.t - y.t) <= 2 * S and concurrent:
                    overlap = True
        f = {k: any(d[k] for d in data) for k in ("short_gap", "double", "unresolved")}
        f["extra"] = extra
        f["same_label"] = same
        f["crowded"] = overlap
        f["table_ok"] = all(d["other_table"] == "agrees" for d in data)
        f["old_file"] = w.a.scene[1] == "sw061b00"
        f["robust"] = f["table_ok"] and not any(
            f[k] for k in ("old_file", "short_gap", "extra", "same_label", "double", "unresolved")
        )
        g = stretches[w.tag]
        f["long"] = w.a.line in g and g[w.a.line] == g.get(w.b.line)
        for key, z in (("ipi_AB", xs[:2]), ("ipi_ABC", xs)):
            have = all(x.ipi is not None for x in z) and (key == "ipi_AB" or len(z) == 3)
            f[key] = (
                all(abs(x.ipi - y.ipi) >= 0.4 - 1e-12 for x, y in combinations(z, 2))
                if have
                else None
            )
        for ms in [5, 25, 50]:
            f[f"timing_{ms}"] = all(arm(w.a, w.b, d * MS) == w.kind for d in (-2 * ms, 0, 2 * ms))
        return f, [d["other_table"] for d in data]

    return flags
