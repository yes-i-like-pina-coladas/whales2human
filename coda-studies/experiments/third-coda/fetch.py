"""Opt-in download from the two pinned manifests. Check archive terms in sources.md."""

import argparse
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.parse import urlparse

from records import HERE, input_rows, verify
from replay import JOBS, select


def obtain(row, root):
    root = root.resolve()
    target = root / row["path"]
    if (
        not target.is_relative_to(root)
        or ".." in Path(row["path"]).parts
        or Path(row["path"]).is_absolute()
    ):
        raise ValueError(f"{target}: invalid archive path")
    if target.exists():
        return verify(target, row["sha256"], row["bytes"])
    if not target.resolve().is_relative_to(root) or target.is_symlink():
        raise ValueError(f"{target}: path outside archive or symbolic link")
    if urlparse(row["url"]).scheme != "https":
        raise ValueError("HTTPS required")
    target.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=target.parent, prefix=".download-", delete=False) as tmp:
        path = Path(tmp.name)
    try:
        # Anonymous HTTPS. Disable curlrc, restrict redirects, never replace an existing file.
        subprocess.run(
            [
                "curl",
                "-q",
                *(
                    ["--user-agent", "whales2human-research/1.0"]
                    if urlparse(row["url"]).hostname == "zenodo.org"
                    else []
                ),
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
        verify(path, row["sha256"], row["bytes"])
        os.link(path, target)
    finally:
        path.unlink(missing_ok=True)
    return target


def inventory(root, jobs, project, quick=False):
    keys, refs = select(jobs)
    if quick:
        keys, refs = {"S19A"}, select(["core"])[1]
    if project:
        yield from ((r, HERE.parent) for r in refs)
    yield from ((r, root) for r in input_rows(keys))


def cli():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("data", type=Path, help="local data directory, outside the study")
    p.add_argument(
        "--references",
        action="store_true",
        help="also fetch missing pinned repository files alongside this study (standalone copy)",
    )
    group = p.add_mutually_exclusive_group()
    group.add_argument("--only", nargs="+", choices=list(JOBS), help="default all jobs")
    group.add_argument(
        "--quick",
        action="store_true",
        help="only the two small files needed by verify.py, with --references outside a clone",
    )
    p.add_argument("--jobs", choices=range(1, 5), type=int, default=2)
    p.add_argument("--list", action="store_true", help="show inventory without network or writes")
    args = p.parse_args()
    todo = list(inventory(args.data, args.only or JOBS, args.references, args.quick))
    print(f"{len(todo)} files, {sum(int(r['bytes']) for r, _ in todo):,} bytes.", flush=True)
    if args.list:
        for r, base in todo:
            print(r["bytes"], base / r["path"], sep="\t")
        return
    with ThreadPoolExecutor(args.jobs) as pool:
        for i, path in enumerate(pool.map(lambda task: obtain(*task), todo), 1):
            print(f"{i}/{len(todo)}  {path.name} verified", flush=True)


if __name__ == "__main__":
    cli()
