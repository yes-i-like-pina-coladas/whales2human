"""Private, outcome-blind feasibility screen for a coda onset study. Python 3.9+."""
import argparse
import csv
import io
import re
from collections import Counter
from pathlib import Path

CHECKS = (
    "two_sources", "clocks", "direct_arrival", "continuous", "movement",
    "noise", "live_cue", "opening_and_control",
)
HEADER = ("group", "unseen", *CHECKS, "delay_varies")
VALUES = {"yes", "no", "unknown"}


def screen(stream):
    rows = csv.reader(stream, strict=True)
    if tuple(next(rows, ())) != HEADER:
        raise ValueError("Unexpected columns. Use the template without extra fields.")
    groups = set()
    counts = Counter()
    for row in rows:
        if len(row) != len(HEADER) or not re.fullmatch(r"[a-zA-Z0-9_-]{1,48}", row[0]):
            raise ValueError("Invalid group key or field count.")
        if row[0] in groups:
            raise ValueError("Duplicate group. Combine all views of each encounter first.")
        groups.add(row[0])
        if not set(row[1:]) <= VALUES:
            raise ValueError("Use lowercase yes, no or unknown for every flag.")
        entry = dict(zip(HEADER, row))
        missing = [key for key in CHECKS if entry[key] != "yes"]
        counts["groups"] += 1
        if missing:
            counts["incomplete"] += 1
            for key in missing:
                counts[key + " " + entry[key]] += 1
        elif entry["unseen"] != "yes":
            counts["development only"] += 1
        else:
            counts["candidates for independent review"] += 1
            if entry["delay_varies"] == "yes":
                counts["of those, potential travel time contrasts"] += 1
    if not groups:
        raise ValueError("No groups supplied.")
    return counts


def self_test():
    def test(rows, fields=HEADER):
        buffer = io.StringIO()
        csv.writer(buffer).writerows([fields, *rows])
        buffer.seek(0)
        return screen(buffer)

    valid = ["test"] + ["yes"] * (len(HEADER) - 1)
    for check in CHECKS:
        for fail in ("no", "unknown"):
            record = valid.copy()
            record[HEADER.index(check)] = fail
            assert test([record]) == Counter({"groups": 1, "incomplete": 1, check+" "+fail: 1})
    assert test([valid, ["older", "no", *valid[2:]], ["third", *valid[1:-1], "unknown"]]) == {
        "groups": 3, "development only": 1, "candidates for independent review": 2,
        "of those, potential travel time contrasts": 1,
    }
    for records, fields in (([], HEADER), ([valid, valid], HEADER), ([valid], (*HEADER, "reply")),
                            ([valid[:-1]], HEADER), ([["bad", "?", *valid[2:]]], HEADER)):
        try:
            test(records, fields)
        except ValueError:
            continue
        raise AssertionError("Invalid input accepted")
    print("Synthetic checks passed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--template", action="store_true")
    mode.add_argument("--self-test", action="store_true")
    mode.add_argument("--inventory", type=Path)
    args = parser.parse_args()
    if args.template:
        print(",".join(HEADER))
    elif args.self_test:
        self_test()
    else:
        try:
            with args.inventory.open(encoding="utf-8-sig", newline="") as stream:
                report = screen(stream)
        except (OSError, UnicodeError, csv.Error):
            parser.error("Cannot read the inventory as UTF-8 CSV.")
        except ValueError as exc:
            parser.error(str(exc))
        else:
            print("Aggregate inventory. Reasons for exclusion may overlap.")
            summary = ("groups", "incomplete", "development only", "candidates for independent review",
                       "of those, potential travel time contrasts")
            for key in (*summary, *sorted(set(report) - set(summary))):
                print(key, report[key])
            print("Candidates still need overlap, attribution and power review.")


if __name__ == "__main__":
    main()
