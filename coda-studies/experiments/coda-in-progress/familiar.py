"""Recurrent prior shapes, timing opportunities and influence of individual examples."""

import argparse
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median, mean
from typing import NamedTuple

from archive import sheets, scene_set
from clock import span
from context import pressure
from credit import both
from inside import Window, Library, prefix, flow
from inside_score import losses as inside_losses
from later import legal, measures
from news import U, forecast, losses, clip
from pending import MS, S, GROUP, difference, match_key, read, scenes, wear, write


class Trial(NamedTuple):
    name: str
    w: Window
    decision: int
    score: float
    group: str
    base: float | None = None
    update: float | None = None
    recent: float | None = None
    controls: tuple = ()


def trials(by, masks, groups, library):
    pending, opening = both(by, masks)
    for p in pending:
        yield Trial(
            "entry",
            Window(p.c, p.k, p.b, 0),
            p.b.start,
            difference(p) / (60 * MS),
            groups[p.c.tag],
            controls=p.controls,
        )
    for o in opening:
        v = forecast(o, groups)
        a, b = losses(v)[:2]
        yield Trial(
            "opening",
            Window(o.c, 1, o.b, 1),
            o.c.start + 200 * MS,
            (a - b) / U,
            v.group,
            v.m / U,
            clip(v.m + v.innovation // 2) / U,
            (o.h_c[0].marks[1] - o.h_c[0].start) / MS,
        )
    for z in library.score([w for w in flow(by, masks) if isinstance(w, Window)], groups):
        a, b = inside_losses(z.v)[:2]
        yield Trial(
            "inside",
            z.w,
            z.w.t + 150 * MS,
            (a - b) / U,
            z.v.group,
            z.v.m / U,
            max(150, min(550, (z.v.m + z.v.innovation // 2) / U)),
        )


def previous(target, rows, marked, broken, bounds):
    w = target.w
    c = w.c
    cutoff = min(c.start, w.b.start)
    u = target.decision - w.t
    n = len(c.marks)
    values = defaultdict(list)
    for x in rows:
        if (
            x.role != c.role
            or x.focal != c.focal
            or x.line in broken
            or not bounds[0] <= x.start <= x.marks[-1] < cutoff
            or len(x.marks) < w.k
        ):
            continue
        t = x.marks[w.k - 1] + u
        if t > bounds[1] or (len(x.marks) > w.k and x.marks[w.k] <= t):
            continue
        if match_key(c, x, w.k) is None:
            continue
        start = bisect_left(marked, (x.start,))
        stop = bisect_right(marked, (max(t, x.marks[-1]), float("inf")))
        quiet = all(i == x.line for _, i in marked[start:stop])
        same = n == len(x.marks) and c.line not in broken
        delta = (
            max((abs(a - b) for a, b in zip(prefix(c, n), prefix(x, n))), default=0)
            if same
            else None
        )
        similar = same and match_key(c, x, n) is not None
        for scope in ("local", "scene", "tag"):
            if scope != "tag" and x.scene != c.scene:
                continue
            if scope == "local" and x.start < cutoff - 60 * S:
                continue
            for other in range(1 + int(quiet)):
                values[scope, other].append((delta, -x.start, x.line, similar))
    for scope in ("local", "scene", "tag"):
        for quiet in [0, 1]:
            chosen = values[scope, quiet]
            complete = sorted(z for z in chosen if z[0] is not None)
            yield dict(
                scope=scope,
                clear=quiet,
                earlier=len(chosen),
                same_length=len(complete),
                closest=complete[0][2] if complete else None,
                recent_s=(cutoff + complete[0][1]) / S if complete else None,
                max_error_ms=complete[0][0] / MS if complete else None,
                similar=sum(z[3] for z in complete),
                within10=sum(z[0] <= 10 * MS for z in complete),
                within25=sum(z[0] <= 25 * MS for z in complete),
            )


def explain(z, masks, signals):
    w = z.w
    c, b = w.c, w.b
    later = c.marks[w.k] if len(c.marks) > w.k else None
    mark = b.marks[w.j] if len(b.marks) > w.j else None
    both = later is not None and mark is not None
    direct = span(c.tag, mark, later) if both else (None, None)
    surface = span(c.tag, mark, later, signals) if both and signals is not None else (None, None)
    after = span(c.tag, mark, w.t)[1] if mark is not None else None
    count = None
    if z.decision + S <= masks[c.tag][1]:
        count = sum(z.decision < v <= z.decision + S for v in c.marks)
    return dict(
        n_before=w.k,
        prior_gaps_ms=",".join(f"{v / MS:.2f}" for v in prefix(c, w.k)),
        incoming_by_decision=int(mark is not None and mark <= z.decision),
        incoming_since_Ck=(mark - w.t) / MS if mark is not None else None,
        direct_after=-after if after is not None else None,
        direct_min=direct[0],
        direct_max=direct[1],
        surface_min=surface[0],
        surface_max=surface[1],
        listed=int(later is not None),
        actual_interval_ms=(later - w.t) / MS if later is not None else None,
        through1s=count,
        history_prediction=z.base,
        updated_prediction=z.update,
        most_recent=z.recent,
        contrast=z.score,
        controls=",".join(str(x.line) for x in z.controls),
    )


def influence(name, items):
    size = Counter(z.group for z, _ in items)

    def report(seq):
        groups = defaultdict(list)
        for z, v in seq:
            groups[z.group].append(v)
        return mean(mean(g) for g in groups.values())

    start = report(items)
    for z, s in items:
        no_one = report((x, v) for x, v in items if x is not z)
        no_row = report((x, v) for x, v in items if x.w.c.line != z.w.c.line)
        yield dict(
            panel=name,
            group=z.group,
            C=z.w.c.line,
            k=z.w.k,
            B=z.w.b.line,
            group_n=size[z.group],
            change=s,
            weighted=s / (len(size) * size[z.group]),
            full=start,
            no_decision=no_one,
            no_C=no_row,
        )


def report(records):
    sets = defaultdict(list)
    for d in records:
        sets[d["source"], d["panel"], d["scope"], d["clear"]].append(d)
    for (source, panel, scope, clear), seq in sets.items():
        v = [x["max_error_ms"] for x in seq if x["max_error_ms"] is not None]
        yield dict(
            source=source,
            panel=panel,
            scope=scope,
            clear=clear,
            n=len(seq),
            **{
                k: sum(r[k] > 0 for r in seq)
                for k in ("earlier", "same_length", "similar", "within10", "within25")
            },
            median_best=median(v) if v else None,
            max_best=max(v) if v else None,
        )


def run(root, out):
    calls, broken = read(root)
    primary = scenes(calls)
    wearers = wear()
    refs = Library(primary, wearers, [], GROUP)
    pressure_times = pressure(root)
    other, mask = scene_set(
        {r["name"]: (seq, span) for r, seq, span in sheets(root, "S04") if r["panel"] == "core"},
        False,
    )
    prior, examples, impact = [], [], defaultdict(list)
    for source, by, masks, groups in [
        ("primary", primary, wearers, GROUP),
        ("May", other, mask, {k: "May" for k in mask}),
    ]:
        rows = defaultdict(list)
        marked = defaultdict(list)
        for seq in by.values():
            for x in seq:
                rows[x.tag].append(x)
                marked[x.tag].extend((v, x.line) for v in x.marks)
        times = {k: sorted(v) for k, v in marked.items()}
        for z in trials(by, masks, groups, refs):
            w = z.w
            tag = w.c.tag
            ids = dict(
                source=source,
                panel=z.name,
                group=z.group,
                tag=tag,
                C=w.c.line,
                k=w.k,
                B=w.b.line,
                cue=w.j + 1,
            )
            examples.append(
                dict(**ids, **explain(z, masks, pressure_times if source == "primary" else None))
            )
            prior.extend(
                dict(**ids, **d) for d in previous(z, rows[tag], times[tag], broken, masks[tag])
            )
            if source == "primary":
                impact[z.name].append((z, z.score))
        if source == "primary":
            index = {z.w.c.line: z for z, _ in impact["entry"]}
            for p in both(by, masks)[0]:
                if legal(p, masks[p.c.tag]) and len(p.controls) >= 2:
                    a, b = dict(measures(p, by[p.c.scene]))["excess"]
                    impact["path"].append((index[p.c.line], (a - b) / (60 * MS)))
    write(out, "examples", examples)
    write(out, "familiar", prior)
    write(out, "recurrent", report(prior))
    write(out, "influence", (r for key, seq in impact.items() for r in influence(key, seq)))


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    args = cmd.parse_args()
    run(args.data, args.out)
