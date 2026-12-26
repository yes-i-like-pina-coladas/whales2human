"""Apply the frozen S07 rules to close and staggered starts without target templates."""

import sys
from pathlib import Path
import numpy as np
from field import Audio
from records import roster
from detection import detect, classify
from local import local
from profiles import profiles, Reference


class HeldOut(Audio):
    omit = ()

    def references(self, rec, t, exclude=(), past=False):
        return super().references(rec, t, tuple(set(self.omit) | set(exclude)), past)


def broad(data, ref, w, o, t):
    if min(np.diff(t)) < 0.016:
        return None
    offers = []
    for c in [w, o]:
        _, y = data.read(c)
        idx = [data.index(c, v) for v in t]
        right = len(y) - 1 - idx[-1]
        if idx[0] >= 288 and right >= 1752:
            offers.append((min(idx[0], right), -c.line, y, idx))
    if not offers:
        return None
    _, _, y, idx = max(offers, key=lambda q: q[:2])
    z = profiles(y, np.array(idx), 240)[0]
    key = ref.compare(z, w.rec, t[0], omit=data.omit, r=240, past=True)[0]
    return None if key is None else bool(np.array_equal(key, [u in w.t for u in t]))


def automatic(data, w, o, t, truth):
    for c in [w, o]:
        x, y = data.read(c)
        at = np.array([data.index(c, v) for v in t])
        i, j = at[0] - 6000, at[-1] + 6001
        if i >= 0 and j <= len(y):
            peaks = detect(y[i:j], 20)
            _, _, yes, exact = classify(x[i:j], y[i:j], peaks, at - i, truth)
            return bool(yes), bool(exact)
    return False, False


def audit(data, ref, w, o, excluded, details):
    data.omit = excluded
    s = data.readpair(w, o)
    t = s["t"]
    truth = s["truth"]
    gap = min(np.diff(t))
    overlap = min(w.end, o.end) - max(w.start, o.start)
    common = (
        w.complete
        and o.complete
        and 6 <= len(t) <= 16
        and overlap >= 0.100
        and gap >= 0.003
        and "p" in s
        and np.count_nonzero(np.diff(truth)) >= 2
    )
    extra = any(
        t[0] <= v <= t[-1]
        for c in data.by[w.tag]
        if c.line not in [w.line, o.line]
        for v in c.t
    )
    r = {}
    for key in ["A", "B", "L", "strict"]:
        r[key] = None if s.get(key) is None else s[key] == truth
    loc = local(s["p"], t, s, truth) if "p" in s else None
    r["local"] = loc["success"] if loc is not None and loc["pair"] else None
    r["long"] = broad(data, ref, w, o, t)
    accept, hit = automatic(data, w, o, t, truth)
    r["auto"] = hit if accept else None
    phase = data.st.stage(w.tag, w.start)
    near = abs(o.start - w.start) < 0.15
    output = dict(
        near=near,
        rec=(w.rec, phase),
        common=common,
        gap=gap,
        extra=extra,
        copy=s.get("copy"),
        r=r,
    )
    if details:
        print(
            w.line,
            o.line,
            w.rec,
            phase,
            "near" if near else "far",
            len(t),
            int(common),
            int(extra),
            s.get("refs", 0),
            s.get("copy"),
            s["reason"],
            "/".join(s.get("flags", [])) or "-",
            " ".join("-" if v is None else str(int(v)) for v in r.values()),
        )
    return output


def report(rows, label):
    print(label)
    print(
        "subset and N, additional mark, copy, methods agree/available ordered A B level strict local past-profile automatic"
    )

    def show(name, sub):
        for close in (True, False):
            q = [v for v in sub if v["near"] == close]
            measurements = []
            for key in rows[0]["r"]:
                vals = [x["r"][key] for x in q if x["r"][key] is not None]
                measurements.append(f"{sum(vals)}/{len(vals)}")
            copy = [x["copy"] for x in q if x["copy"] is not None]
            print(
                "  ",
                name,
                "near" if close else "far",
                len(q),
                sum(x["extra"] for x in q),
                f"{sum(copy)}/{len(copy)}",
                *measurements,
            )

    show("all", rows)
    show("descent", [r for r in rows if r["rec"][1] == "descent"])
    for lim in [0.003, 0.01]:
        common = [r for r in rows if r["common"] and r["gap"] >= lim]
        recs = [{r["rec"] for r in common if r["near"] == n} for n in [False, True]]
        shared = set.intersection(*recs)
        print("  limit ms", lim * 1000, "represented in both", sorted(shared))
        show("supported", common)
        show("same REC-stage", [v for v in common if v["rec"] in shared])


def main(root):
    data = HeldOut(root)
    ref = Reference(data)
    episodes = [
        (w, o)
        for s in roster(data.by)
        for w, o in s.close(0.5)
        if w.line in data.cs and o.line in data.cs
    ]
    omit = {r.line for w, o in episodes for r in (w, o)}
    print(
        "pairs, distinct rows, excluded from bank, refs before",
        len(episodes),
        len(omit),
        len(omit & set(data.refs)),
        len(data.refs),
    )
    print(
        "w o REC stage arm n support extra refs copy A-QC flags A B L strict local long auto"
    )
    full = [audit(data, ref, w, o, omit, True) for w, o in episodes]
    report(full, "exclude all")
    ordinary = [audit(data, ref, w, o, {w.line, o.line}, False) for w, o in episodes]
    report(ordinary, "exclude only this pair")
    for result in (full, ordinary):
        q = [r for r in result if r["near"]]
        assert len(q) == 17
    assert sum(bool(r["r"]["strict"]) for r in ordinary if r["near"]) == 4


if __name__ == "__main__":
    main(Path(sys.argv[1]))
