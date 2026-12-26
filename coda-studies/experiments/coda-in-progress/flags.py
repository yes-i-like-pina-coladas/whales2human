"""Label quality diagnostics, never the main eligibility rule."""

from collections import defaultdict

from pending import MS, records

MAP = "review/coda-pairs.csv"
MAP_SHA = "35412c58c9c43d9fd2d93aa51c34b2687f21fbbf893a04aaf59c83aa04f78128"


def contact(calls, ms=2, require_wearer=False):
    """Pairs of file lines with at least one close mark. Also return mark ordinals."""
    by = defaultdict(list)
    for x in calls:
        by[x.tag].extend((t, x.line, k, x.focal, x.scene) for k, t in enumerate(x.marks, 1))
    pairs = defaultdict(set)
    ordinals = defaultdict(set)
    for marks in by.values():
        marks.sort()
        a = 0
        for j, (t, line, k, f, s) in enumerate(marks):
            while marks[a][0] < t - ms * MS:
                a += 1
            for _, p, h, g, z in marks[a:j]:
                if p == line:
                    continue
                if require_wearer and (
                    s[1] != z[1] or not s[1] or f is None or g is None or f == g
                ):
                    continue
                pairs[line].add(p)
                pairs[p].add(line)
                ordinals[line].add(k)
                ordinals[p].add(h)
    return dict(pairs), dict(ordinals)


def second(root):
    by = defaultdict(set)
    for row in records(root / MAP, MAP_SHA):
        if row["table"] == "S19A":
            a, b = int(row["line"]), int(row["other_line"])
            by[a].add(b)
            by[b].add(a)
    return dict(by)
