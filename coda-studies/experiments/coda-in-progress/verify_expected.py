"""Independent prefix and double-projection check using decimal milliseconds."""

from decimal import Decimal as D
from itertools import product
from pathlib import Path
import sys
import audit


def changes(v):
    return [b - a for a, b in zip(v, v[1:])]


def replay(data, on, off):
    for (tag, _, _), seq in data.items():
        for (c, a, _, f), (b, z, _, g) in product(seq, repeat=2):
            if f not in ("1", "1.0") or g not in ("0", "0.0"):
                continue
            if min(a[0], z[0]) < on[tag] or abs(a[0] - z[0]) > 2000:
                continue
            for k, j in product(range(3, min(len(a), 8) + 1), range(3, min(len(z), 8) + 1)):
                start = max(a[k - 1], z[j - 1])
                stop = min((a[k : k + 1] + z[j : j + 1]) or [start + 1000])
                if stop <= start or start + 450 > off[tag]:
                    continue
                dx, dy = changes(a[:k])[-1], changes(z[:j])[-1]
                if not 50 <= min(dx, dy) <= max(dx, dy) <= 400:
                    continue
                x, y = a[k - 1] + dx, z[j - 1] + dy
                if min(x, y) < start + 35 or max(x, y) > start + 400:
                    continue
                nxt = [
                    (t, r) for v, r in ((a, "C"), (z, "B")) for t in v if start < t <= start + 850
                ]
                mx = min((t for t, _ in nxt), default=start + 5000)
                c_next = any(t <= start + 550 and r == "C" for t, r in nxt)
                b_next = any(t <= start + 550 and r == "B" for t, r in nxt)
                clear = all(abs(t - u) > 10 for t in a[:k] for u in z[:j])
                first = [r for t, r in nxt if t == mx]
                quiet = mx > max(x, y) + 25
                values = dict(
                    quiet=quiet,
                    C_next=c_next,
                    B_next=b_next,
                    both=c_next and b_next,
                    neither=not (c_next or b_next),
                    clear=clear,
                )
                for h in (1, 5, 10, 25):
                    for code, v, r in (("C", x + dx, "B"), ("B", y + dy, "C")):
                        ok = quiet and abs(v - mx) <= h
                        values[f"{code}_{h}"] = ok
                        values[f"{code}_{h}_other"] = ok and first == [r]
                    values[f"late_B_{h}"] = (
                        values[f"C_{h}_other"] and not c_next and sum(r == "B" for _, r in nxt) == 1
                    )
                yield (c, b, k, j), (x - start, y - start, values)


def history(data, on, off, key):
    pool = [
        (tag, i, t, role, status) for (tag, _, _), seq in data.items() for i, t, role, status in seq
    ]
    examples = {i: (tag, t, role, status) for tag, i, t, role, status in pool if i in (22, 23)}
    at = max(examples[22][1][3], examples[23][1][4])
    earliest = min(examples[i][1][0] for i in examples)
    for row in key:
        country = row["where"]
        if country not in ("role", "tag", "earlier", "elsewhere", "other groups"):
            continue
        number = int(row["example"])
        primary, obs, role, status = examples[number]
        k = {22: 4, 23: 5}[number]
        past = 0 if row["clock"] == "own" else at - obs[k - 1]
        scores = []
        for tag, i, t, r, f in pool:
            if i in examples or len(t) < k or f != status:
                continue
            if country == "other groups":
                if tag == primary:
                    continue
            elif tag != primary or (country != "tag" and r != role):
                continue
            end = t[k - 1] + 550
            if country == "earlier" and end >= earliest:
                continue
            if country == "elsewhere" and end < earliest:
                continue
            if t[0] < on[tag] or end > off[tag] + 400:
                continue
            if sum(v <= t[k - 1] + past for v in t) != k:
                continue
            if audit.ratio(t, obs, k) * 100 > 100 + int(row["tolerance"]):
                continue
            nxt = next(iter(t[k : k + 1]), end + 1000) - t[k - 1]
            gap = t[k - 1] - t[k - 2]
            scores.append((nxt <= 550, abs(nxt - gap) <= 25, abs(nxt - 2 * gap) <= 25))
        assert len(scores) == int(row["total"])
        for j, name in enumerate(("next_550", "one", "two")):
            assert sum(v[j] for v in scores) == int(row[name])


def run(root, mask, out):
    d, on, off = audit.read(root, mask)
    for method in ("raw", "first"):
        seq = (
            d
            if method == "raw"
            else {
                z: [
                    (i, [t[0]] + [v for v, dt in zip(t[1:], changes(t)) if dt >= D(".008")], r, f)
                    for i, t, r, f in rows
                ]
                for z, rows in d.items()
            }
        )
        cases = [r for r in audit.load(out / "expected_choices.tsv") if r["rule"] == method]
        tests = dict(replay(seq, on, off))
        assert len(cases) == len(tests)
        for row in cases:
            k = tuple(int(row[c]) for c in ("C", "B", "k", "j"))
            x, y, checks = tests.pop(k)
            assert abs(D(row["p_ms"]) - x) <= D("5e-9")
            assert abs(D(row["q_ms"]) - y) <= D("5e-9")
            for name, val in checks.items():
                assert int(row[name]) == val, (k, name)
        history(
            seq, on, off, [r for r in audit.load(out / "expected_prior.tsv") if r["rule"] == method]
        )
        print(method, len(cases), "projection times, return flags and prefix rates agree")


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
