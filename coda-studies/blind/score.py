"""Score one completed review export. Use a separate key and do not unmask early."""

from collections import Counter
import json
from pathlib import Path
import math
import sys


def score(key, review):
    if key["packet"] != review["packet"]:
        raise ValueError("Wrong packet")
    items, answers = key["items"], review["answers"]
    if len(answers) != 31 or Counter(r["kind"] for r in items) != Counter(
        insertion=10, unchanged=10, echo=5, filtered=5, field=1
    ):
        raise ValueError("Unexpected packet length or composition")
    stats = Counter()
    for i, (truth, a) in enumerate(zip(items, answers, strict=True), 1):
        cls, t = a["choice"], a["ms"]
        if cls in ("copy", "distinct"):
            if type(t) not in (int, float) or not math.isfinite(t) or not 2 <= t <= 35:
                raise ValueError(f"Trial {i} needs a time between 2 and 35 ms")
        elif cls not in ("none", "unsure") or t is not None:
            raise ValueError(f"Trial {i} is incomplete or invalid")
        k = truth["kind"]
        if k == "field":
            field = (i, truth, cls, t)
            continue
        stats[k, "total"] += 1
        stats[k, cls] += 1
        if (
            k == "insertion"
            and cls == "distinct"
            and abs(t - truth["at_ms"]) <= 0.35 + 1e-10
        ):
            stats[k, "hit"] += 1
    return stats, field


def report(key, review):
    stats, field = score(key, review)
    ok = stats["insertion", "hit"] >= 8
    print("Packet", key["packet"], "· all 31 decisions received")
    print("Controls                         click    echo    none  unsure  total")
    for group in ("insertion", "unchanged", "echo", "filtered"):
        print(
            f"{group:30}",
            *(
                f"{stats[group, k]:6}"
                for k in ("distinct", "copy", "none", "unsure", "total")
            ),
        )
        if group != "insertion":
            ok &= stats[group, "distinct"] == 0
    print("Inserted clicks marked within 0.35 ms", stats["insertion", "hit"], "of 10")
    print("Provisional control targets", "met" if ok else "missed")
    print("Small groups on one day cannot validate field specificity.")
    i, truth, cls, t = field
    print("Unscored field trial", i, cls)
    if t is not None:
        print(f"Marked {t:.2f} ms after loud peak")
        for label in ("listed", "candidate"):
            print(f"Difference from {label} time {t - truth[label + '_ms']:+.3f} ms")
    if not ok or cls != "distinct":
        print("Unresolved.")
    print("No implication for animal identity. Do not edit the source labels.")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("Usage: python3 -I -S score.py key.json review-answers.json")
    try:
        report(*(json.loads(Path(s).read_text(encoding="utf-8")) for s in sys.argv[1:]))
    except (ValueError, TypeError, KeyError, OSError) as exc:
        raise SystemExit(f"Cannot score: {exc}") from exc
