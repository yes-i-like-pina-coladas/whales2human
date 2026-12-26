"""Independent exact-time verification and constructive joint-error sensitivity."""

from pathlib import Path
import sys
import numpy as np
from audit import scalar, rebuild, T, MS, Entry
from records import Stages, calls, check
from geometry import assemble
from edits import trial, deletions, change
from bounds import better


def integer(c, template):
    # All original ticks stay exact. Proposed times are snapped to 1 ns, except
    # at a coordinate-wise bound, where clipping preserves the original 2 ms limit.
    times = []
    for t in c.t:
        tick = round(t * 10**9) * (T // 10**9)
        original = min(template.clock, key=lambda z: abs(z - tick))
        tick = min(original + 2 * MS, max(original - 2 * MS, tick))
        times.append(tick)
    return Entry(c.line, c.tag, c.wearer, tuple(times), len(times), template.phase)


def direct(w, o, peers):
    if min(w.count, o.count) < 3 or not 0 < abs(w.a - o.a) < 150 * MS:
        return False
    try:
        table = scalar(w, o, [w, *peers])
    except AssertionError:
        # scalar's contract rejects unscorable windows.
        return False
    return sum(v > table[0] + 1e-10 for v in table.values()) * 10 < len(table)


def trimmed(w, new, entry):
    z = tuple(t for t, x in zip(entry.clock, w.t) if x in new.t)
    assert len(z) == new.n
    return Entry(w.line, w.tag, w.wearer, z, len(z), entry.phase)


def perturb(w, o, rng):
    a, b = np.array(w.t), np.array(o.t)
    for k in range(2000):
        if k < 33:
            x = (k - 16) * 0.000125
            u, v = a - x, b + x
        elif k % 2:
            u = a + rng.choice([-0.002, 0.002], len(a))
            v = b + rng.choice([-0.002, 0.002], len(b))
        else:
            u = a + rng.uniform(-0.002, 0.002, len(a))
            v = b + rng.uniform(-0.002, 0.002, len(b))
        if min(np.diff(u)) <= 0 or min(np.diff(v)) <= 0:
            continue
        yield change(w, u), change(o, v)


def main(root):
    check(root)
    st = Stages()
    by = calls(root)
    exact = rebuild(root)
    ids = {c.line: c for group in exact.values() for c in group}
    pairs = [p for p in assemble(by, st) if p.down]
    assert len({c.line for p in pairs for c in [p.w, p.o]}) == 84
    rng = np.random.default_rng(250327)
    hits = {}
    checked = success = 0
    unsure = []
    for p in pairs:
        peers = [
            c
            for c in by[p.tag]
            if c.wearer
            and c.line != p.line
            and c.start <= p.o.end + 3
            and c.end >= p.w.start - 3
        ]
        neighbors = [ids[c.line] for c in peers]
        alternatives = []
        for w, o in [(p.w, p.o), *deletions(p.w, p.o, 1)]:
            x = trimmed(p.w, w, ids[w.line])
            y = trimmed(p.o, o, ids[o.line])
            q = trial(p, w, o, peers)
            accepted = direct(x, y, neighbors)
            assert accepted == (q is not None and q.best)
            checked += 1
            if accepted:
                success += 1
                hits.setdefault(p.line, (x, y))
            if (
                abs(o.start - w.start) > 0.154 + 1e-10
                or min(w.end, o.end) - max(w.start, o.start) < 0.096 - 1e-10
            ):
                continue
            if q is None or better(q, [w, *peers], 0.002) < 20:
                alternatives.append((w, o, x, y))
        if alternatives and p.line not in hits:
            unsure.append((p, alternatives, peers, neighbors))
    initial = len(hits)
    print(
        "tick recount pairs and allowed single deletions, passing, possibly passing pairs",
        checked,
        success,
        initial,
    )
    print("uncertainty pool", len(unsure), "worst upper", len(unsure) + initial)
    for p, alternatives, peers, neighbors in unsure:
        attempts = 0
        for w, o, x, y in alternatives:
            for a, b in perturb(w, o, rng):
                attempts += 1
                q = trial(p, a, b, peers)
                if q is None or not q.best:
                    continue
                u, v = integer(a, x), integer(b, y)
                if any(np.any(np.diff(c.clock) <= 0) for c in [u, v]):
                    continue
                if any(
                    abs(s - t) > 2 * MS
                    for source, target in [(u, x), (v, y)]
                    for s, t in zip(source.clock, target.clock)
                ):
                    continue
                if st.stage(u.tag, u.a / T) != "descent" or not direct(u, v, neighbors):
                    continue
                hits[p.line] = (u, v)
                break
            if p.line in hits:
                break
        print(
            p.tag,
            p.line,
            "eligible edits incl unchanged",
            len(alternatives),
            "witness",
            p.line in hits,
            "ordered draws",
            attempts,
        )
    # Apply all proposed edits in one recording and recheck all interactions.
    edits = {w.line: w for w, o in hits.values()}
    total = 0
    for w, o in hits.values():
        group = [
            edits.get(c.line, c) for c in exact[w.tag] if c.role and c.line != w.line
        ]
        peers = [x for x in group if x.a <= o.b + 3 * T and x.b >= o.a - 3 * T]
        total += int(direct(w, o, peers))
    print(
        "nominal max",
        initial,
        "joint witnesses",
        len(hits),
        "survive other wearer changes",
        total,
    )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
