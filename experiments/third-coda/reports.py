"""Stable TSV with explicit missing entries. No recording samples or source rows."""

from collections import defaultdict
from statistics import mean


def fmt(x):
    if x is None:
        return "NA"
    if isinstance(x, bool) or type(x).__name__ in ("bool", "bool_"):
        return str(int(x))
    if isinstance(x, float):
        return f"{x:.6f}"
    return str(x)


class Tables:
    def __init__(self):
        self.by = defaultdict(list)

    def put(self, name, columns, *values):
        head = columns.split()
        if len(values) != len(head):
            raise ValueError(f"{name} expected {len(head)}, got {len(values)}")
        rows = self.by[name]
        if not rows:
            rows.append(head)
        if rows[0] != head:
            raise ValueError(f"{name} header mismatch")
        rows.append([fmt(v) for v in values])

    def files(self):
        return {
            k + ".tsv": "".join("\t".join(row) + "\n" for row in rows)
            for k, rows in self.by.items()
        }


def avg(values):
    xs = [float(x) for x in values if x is not None]
    return float(mean(xs)) if xs else None


def diff(xs, ys):
    x, y = avg(xs), avg(ys)
    return x - y if x is not None and y is not None else None


def span(xs):
    return (min(xs), max(xs)) if xs else (None, None)
