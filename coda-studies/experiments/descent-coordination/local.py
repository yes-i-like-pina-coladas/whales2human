"""Post-calibration, local-only acoustic classification. See local-plan.md."""

from pathlib import Path
import sys
import numpy as np
from scipy.stats import binomtest
from acoustics import masks, similarity, group_key
from field import Audio, keystr
from plant import simulate


def winning(p):
    z = masks(len(p.amp))
    first = similarity(p, p, 1)
    second = 2 * similarity(p, p, 2) - first

    def select(gain):
        return group_key(z[np.argmax(gain)] > 0)

    return (
        select(np.sum((z @ first) * z, axis=1)),
        select(np.sum((z @ second) * z, axis=1)),
        select(np.sum((z @ p.delay) ** 2, axis=1)),
    )


def local(p, t, out, goal):
    first = second = lag = None
    if out.get("A") is not None:
        first, second, lag = winning(p)
    pair = (
        first is not None
        and first == lag == out["A"]
        and out["reason"] == "pass"
        and not out["copy"]
        and not out.get("flags")
    )
    return dict(
        first=first,
        second=second,
        lag=lag,
        pair=pair,
        success=pair and first == goal,
        both=pair and second == first,
        shape_ok=first is not None and first == goal,
        lag_ok=lag is not None and lag == goal,
    )


def report(rows):
    for mode in ("two", "single", "echo", "partial"):
        for level in ("native", "equal"):
            sub = [r for r in rows if r["scene"] == mode and r["level"] == level]
            test = [r for r in sub if mode != "two" or r["clear"]]
            sets = [("all", sub), ("gate", test)]
            if mode == "two":
                sets.extend(
                    (rec, [r for r in test if r["rec"] == rec])
                    for rec in sorted({r["rec"] for r in sub})
                )
            for label, x in sets:
                if x:
                    print(
                        mode,
                        level,
                        label,
                        "n valid shape lag agree+pass correct both",
                        len(x),
                        *(
                            sum(int(r[key]) for r in x)
                            for key in [
                                "valid",
                                "shape_ok",
                                "lag_ok",
                                "pair",
                                "success",
                                "both",
                            ]
                        ),
                    )
            if not test:
                print("gate unavailable")
                continue
            key = "success" if mode == "two" else "pair"
            k = sum(r[key] for r in test)
            n = len(test)
            interval = binomtest(k, n).proportion_ci()
            print(
                "gate",
                k,
                n,
                round(k / n, 4),
                "conditional MC 95%",
                round(interval.low, 4),
                round(interval.high, 4),
                "pass"
                if (k / n >= 0.8 if mode == "two" else k / n <= 0.05)
                else "miss",
            )
            if mode == "two":
                means = [
                    np.mean([r[key] for r in test if r["rec"] == rec])
                    for rec in sorted(set(r["rec"] for r in test))
                ]
                print(
                    "equal recording",
                    round(float(np.mean(means)), 4),
                    "range",
                    np.round([min(means), max(means)], 4),
                )


def real(data):
    print(
        "line pair, stage, class string for published labels/channel 1/channel 2/delay, pass, match, views agree"
    )
    groups = []
    for a, b in data.candidates():
        s = data.readpair(a, b)
        stage = data.st.stage(a.tag, a.start)
        if "p" not in s:
            print(a.line, b.line, stage, s["reason"])
            continue
        result = local(s["p"], s["t"], s, s["truth"])
        groups.append((stage, result))
        print(
            a.line,
            b.line,
            stage,
            keystr(s["truth"]),
            *(keystr(result[k]) for k in ("first", "second", "lag")),
            result["pair"],
            result["success"],
            result["both"],
        )
    for stage in ["descent", "ascent", "surface", "shallow", "all"]:
        sub = [r for ph, r in groups if stage in [ph, "all"]]
        print(
            stage,
            "tested first-match lag-match pair correct both",
            len(sub),
            *(
                sum(r[k] for r in sub)
                for k in ["shape_ok", "lag_ok", "pair", "success", "both"]
            ),
        )


if __name__ == "__main__":
    d = Audio(Path(sys.argv[1]))
    if sys.argv[2] == "simulate":
        report(list(simulate(d, 112531, 1000, local)))
    elif sys.argv[2] == "field":
        real(d)
    else:
        raise ValueError("use simulate or field")
