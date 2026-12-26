"""Verify the frozen sources. Download only missing, explicitly selected files on request."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import os
from pathlib import Path
import subprocess
from tempfile import NamedTemporaryFile
from urllib.parse import urlparse

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
LISTS = {
    "inputs.tsv": "c559d4ed351e44113eeec224151ce094d343eeed1f76212f44299ddd1042bce0",
    "references.tsv": "ebfea0f6f566a0cc44c35951059ca4800c18c9bead64761cd24b5e56787853ca",
}
SOURCES = {
    "core": {"S19A", "review"},
    "timing": {"S19A", "review", "S01", "S06"},
    "pacific": {"HICEAS"},
    "full": {
        "S19A",
        "review",
        "S01",
        "S06",
        "HICEAS",
        "HICEAS_prior",
        "S04",
        "S05",
        "Remote",
        "S07",
        "S182C",
        "S58B",
    },
}


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def manifest(name):
    path = HERE / name
    if sha(path) != LISTS[name]:
        raise ValueError(f"Changed manifest {name}")
    with path.open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if len(set(r["path"] for r in rows)) != len(rows):
        raise ValueError(f"Duplicate path in {name}")
    return rows


def verify(path, row):
    if not path.is_file() or path.stat().st_size != int(row["bytes"]) or sha(path) != row["sha256"]:
        raise ValueError(f"File missing or version mismatch for {row['path']}")


def obtain(root, row, download):
    rel = Path(row["path"])
    if rel.is_absolute() or ".." in rel.parts or urlparse(row["url"]).scheme != "https":
        raise ValueError("Invalid source in manifest")
    target = root / rel
    if target.exists() or not download:
        return verify(target, row)
    if (
        not target.resolve().is_relative_to(root)
        or target.is_symlink()
        or target.resolve().is_relative_to(REPO)
    ):
        raise ValueError("Choose a data path outside the repository")
    target.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=target.parent, prefix=".download-", delete=False) as tmp:
        path = Path(tmp.name)
    try:
        # No curlrc, credentials or plaintext redirects. A concurrent file is never replaced.
        subprocess.run(
            [
                "curl",
                "-q",
                "--fail",
                "--silent",
                "--show-error",
                "--location",
                "--proto",
                "=https",
                "--proto-redir",
                "=https",
                "--connect-timeout",
                "30",
                "--max-time",
                "900",
                "--retry",
                "2",
                "--max-filesize",
                row["bytes"],
                "--output",
                str(path),
                row["url"],
            ],
            check=True,
        )
        verify(path, row)
        os.link(path, target)
    finally:
        path.unlink(missing_ok=True)


def check(root, stage, download=False, jobs=1, dry=False):
    base = root.resolve()
    rows = [r for r in manifest("inputs.tsv") if r["path"].split("/")[0] in SOURCES[stage]]
    refs = manifest("references.tsv")
    if stage == "core":
        refs = [r for r in refs if r["path"].endswith("/deployments.csv")]
    elif stage == "timing":
        refs = [r for r in refs if r["path"].endswith(("/deployments.csv", "/s06.py"))]
    elif stage == "pacific":
        refs = [r for r in refs if not r["path"].endswith(("/deployments.csv", "/s06.py"))]
    print(
        f"{stage} uses {len(rows)} external files, {sum(int(r['bytes']) for r in rows):,} bytes and {len(refs)} repository files.",
        flush=True,
    )
    if dry:
        return
    for row in refs:
        verify(REPO / row["path"], row)
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for _ in pool.map(lambda row: obtain(base, row, download), rows):
            pass
    print("All selected sizes and SHA-256 digests match.", flush=True)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("--stage", choices=SOURCES, default="core")
    cmd.add_argument("--jobs", type=int, choices=(1, 2, 3, 4), default=1)
    action = cmd.add_mutually_exclusive_group()
    action.add_argument(
        "--download",
        action="store_true",
        help="Read sources.md first. Retrieve missing files, never replace.",
    )
    action.add_argument(
        "--size", action="store_true", help="Only report file counts and total bytes."
    )
    a = cmd.parse_args()
    check(a.data, a.stage, a.download, a.jobs, a.size)
