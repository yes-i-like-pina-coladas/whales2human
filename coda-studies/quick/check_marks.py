"""Reproduce the two short studies from one external marks file. Python 3.12."""

import argparse
import difflib
import hashlib
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
EXPECTED = "17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856"
TESTS = [
    ("descent", "verify", "bouts.csv", "expected.txt"),
    ("third", "quick", "deployments.csv", "expected.txt"),
    ("third", "opening", "deployments.csv", "opening.txt"),
    ("third", "credit", "deployments.csv", "single.txt"),
    ("third", "first_interval", "deployments.csv", "intervals.txt"),
    ("third", "wherever", "deployments.csv", "wherever.txt"),
]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("marks", type=Path, help="Local copy of the pinned S19A CSV")
    marks = parser.parse_args().marks.resolve()
    if not marks.is_file() or hashlib.sha256(marks.read_bytes()).hexdigest() != EXPECTED:
        parser.error("Supply the unmodified S19A CSV described in README.md.")
    for folder, script, labels, output in TESTS:
        work = HERE / folder
        # The opening and interval calculations import programs from their own folder.
        run = subprocess.run(
            [sys.executable, "-B", "-E", "-s", "-S", script + ".py", str(marks), labels],
            check=True, cwd=work, stdout=subprocess.PIPE, text=True, encoding="utf-8"
        )
        expected = (work / output).read_text(encoding="utf-8")
        if expected != run.stdout:
            changes = difflib.unified_diff(
                expected.splitlines(True), run.stdout.splitlines(True), output, script + ".py"
            )
            sys.stderr.writelines(changes)
            raise SystemExit(f"Results differ in {folder}/{script}.py")
        print(f"Matched {folder}/{output}", flush=True)
    print("Descent. 4 of 42 pairs in the best tenth. At most 12 under fixed labels and ±2 ms.")
    print("Five-click returns. 4/5 vs 3/5 pooled. 1/2 vs 3/5 on the only shared date.")
    print("All 10 returns followed at least one other start. The influence of the pair remains open.")


if __name__ == "__main__":
    main()
