"""Second, rational timing-error proof using an exact polygon for one query.

Given endpoints x,y and query t with errors in [-e,e], set z=2dt-dx-dy
and v=dy-dx. The projection of the box onto (z,v) is the hexagon
|v|<=2e, |z|+|v|<=4e. Optimize the change in each query's contribution
over that polygon, independently across queries. The denominator for
one gap is positive. Within each absolute-value piece the objective is
linear-fractional, so testing vertices and edge kinks suffices.
"""

from functools import lru_cache
from fractions import Fraction
from pathlib import Path
import sys
from audit import rebuild, group, MS, BIN, STEP, T, collision, shape

EPS = Fraction(1, 10_000_000)


def atoms(a, b, move):
    """Weights are rational, keyed by side and original query index."""
    parts = []
    for side, (nodes, queries) in enumerate([(a, b), (b, a)]):
        terms = {}
        for i, q in enumerate(queries):
            t = q + (-move if side else move)
            for x, y in zip(nodes, nodes[1:]):
                if x < t < y:
                    terms[side, i] = (x, y, 2 * t - x - y)
                    break
        if terms:
            parts.append(terms)
    return {k: (*v, len(part) * len(parts)) for part in parts for k, v in part.items()}


@lru_cache(maxsize=50000)
def vertex(d, n0, n1, k0, k1, e):
    base = Fraction(1, k1) - Fraction(1, k0)
    # Use integer common numerators to minimize rational work.
    least = None
    for z in (-4 * e, -2 * e, 2 * e, 4 * e, -n0, -n1):
        if abs(z) > 4 * e:
            continue
        limit = min(2 * e, 4 * e - abs(z))
        q = k1 * abs(n0 + z) - k0 * abs(n1 + z)
        val = Fraction(q, k0 * k1 * (d + limit if q >= 0 else d - limit))
        if least is None or val < least:
            least = val
    return base + least


def bound(original, shifted, e):
    out = Fraction(0)
    for k in set(original) | set(shifted):
        a, b = original.get(k), shifted.get(k)
        if a is not None and b is not None and a[:2] == b[:2]:
            out += vertex(a[1] - a[0], a[2], b[2], a[3], b[3], e)
            continue
        if a is not None:
            x, y, n, m = a
            out -= Fraction(y - x - max(0, abs(n) - 4 * e), m * (y - x))
        if b is not None:
            x, y, n, m = b
            out += Fraction(max(0, y - x - abs(n) - 4 * e), m * (y - x))
    return out


def cert(w, o, nearby, e):
    if min(*w.gaps, *o.gaps) <= 2 * e:
        return 0
    base = o.a - w.a
    neighbors = [
        x for x in nearby if x.role and x.b > o.a - 3 * T and x.a < o.b + 3 * T
    ]
    original = atoms(w.clock, o.clock, 0)
    assert original and not collision(w, o, 0, 2 * MS)
    valid = []
    for j in range(-199, 200):
        d = j * STEP
        if not d or collision(w, o, d, 2 * MS + 2 * e):
            continue
        if min(w.b, o.b + d) - max(w.a, o.a + d) <= 100 * MS + 2 * e:
            continue
        if any(
            collision(x, o, d, MS + 2 * e)
            or (
                abs(x.a - o.a) > 2 * T - 2 * e
                and abs(x.a - o.a - d) <= 2 * T + 2 * e
                and shape(x, o, 4 * e)
            )
            for x in neighbors
        ):
            continue
        trial = atoms(w.clock, o.clock, d)
        if trial and bound(original, trial, e) > EPS:
            valid.append(d)
    return min(
        sum(
            max(base - 2 * e, lo) + d > lo and min(base + 2 * e, hi) + d < hi
            for d in valid
        )
        for lo, hi in zip(range(-3 * BIN, 3 * BIN, BIN), range(-2 * BIN, 4 * BIN, BIN))
        if base - 2 * e <= hi and base + 2 * e >= lo
    )


def main(root):
    from records import check

    check(root)
    data = rebuild(root)
    ps = [
        (w, o)
        for g in group(data)
        for w in g
        if w.role and w.phase == "descent"
        for o in g
        if not o.role and abs(w.a - o.a) < 150 * MS
    ]
    result = {}
    for ms in (0, 1, 2):
        test = {w.line: cert(w, o, data[w.tag], ms * MS) for w, o in ps}
        result[ms] = test
        print(
            "ms",
            ms,
            "certain failures",
            sum(k >= 20 for k in test.values()),
            "of",
            len(test),
        )
    from records import Stages, calls
    from geometry import assemble
    from bounds import better

    by = calls(root)
    down = [p for p in assemble(by, Stages()) if p.down]
    assert len(down) == len(ps) == 42
    for ms, table in result.items():
        first = {
            p.line: better(p, [w for w in by[p.tag] if w.wearer], ms / 1000)
            for p in down
        }
        assert set(table) == set(first)
        print(
            "all failed ranks in first bound confirmed?",
            all(table[k] >= 20 or v < 20 for k, v in first.items()),
        )
        assert all(table[k] >= 20 or v < 20 for k, v in first.items())
        if ms == 2:
            print(
                "additional failures established",
                sorted(k for k in table if first[k] < 20 <= table[k]),
            )
            for tag in sorted(set(w.tag for w, o in ps)):
                marks = [table[w.line] for w, o in ps if w.tag == tag]
                print(
                    tag, "strict improvements, conservative lower bounds", sorted(marks)
                )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
