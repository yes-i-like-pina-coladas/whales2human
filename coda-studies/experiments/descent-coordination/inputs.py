"""Check public research inputs. Download only with an explicit --fetch."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import os
from pathlib import Path
import tempfile
from urllib.request import build_opener, Request, HTTPRedirectHandler

HOME = Path(__file__).resolve().parent
SOURCES = ("S19A", "S06", "S07", "S04", "S08", "S130")
MANIFEST = "5eac913b0a600b1686936ea2f0e78ef8733ffd485e956abb280a6f4274c17ab3"


class SecureRedirect(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        if not newurl.startswith("https://"):
            raise ValueError("Non-HTTPS redirect")
        return super().redirect_request(req, fp, code, msg, headers, newurl)


def entries():
    manifest = HOME / "data.tsv"
    if hashlib.sha256(manifest.read_bytes()).hexdigest() != MANIFEST:
        raise ValueError("Unexpected input manifest. Check out the recorded version.")
    with manifest.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def valid(path, item):
    if path.stat().st_size != int(item["bytes"]):
        return False
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest() == item["sha256"]


def download(target, item):
    """Stream to a temporary file. Publish locally only after verification."""
    target.parent.mkdir(exist_ok=True, parents=True)
    req = Request(
        item["url"],
        headers={"User-Agent": "whales2human descent study, public research replay"},
    )
    opener = build_opener(SecureRedirect)
    with tempfile.NamedTemporaryFile(dir=target.parent) as tmp:
        count = 0
        with opener.open(req, timeout=180) as src:
            while chunk := src.read(1024**2):
                count += len(chunk)
                if count > int(item["bytes"]):
                    raise ValueError("Larger than pinned file")
                tmp.write(chunk)
        tmp.flush()
        if not valid(Path(tmp.name), item):
            raise ValueError("Downloaded bytes differ from pinned file")
        os.link(tmp.name, target)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "folder", type=Path, help="Data directory outside the repository"
    )
    parser.add_argument("--sources", nargs="+", choices=SOURCES, default=SOURCES)
    parser.add_argument(
        "--fetch",
        action="store_true",
        help="Retrieve missing originals after checking source terms. Never replace existing files.",
    )
    parser.add_argument("--jobs", type=int, choices=[1, 2, 3], default=1)
    args = parser.parse_args()
    base = args.folder.expanduser().resolve()
    selected = [r for r in entries() if r["path"].split("/")[0] in args.sources]
    print(f"{len(selected)} files, {sum(int(r['bytes']) for r in selected):,} bytes")

    def work(item):
        dest = base / item["path"]
        try:
            if not dest.exists() and args.fetch:
                if dest.resolve().is_relative_to(HOME.parent.parent):
                    raise ValueError("Keep external recordings outside the checkout")
                download(dest, item)
            if not dest.is_file():
                return "missing"
            if not valid(dest, item):
                return "unexpected size or checksum"
            return None
        except (OSError, ValueError) as exc:
            return str(exc)

    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        missing = 0
        for item, err in zip(selected, pool.map(work, selected)):
            if err:
                missing += 1
                print(item["path"], err)
    print(f"{len(selected) - missing}/{len(selected)} files passed SHA-256")
    return int(missing > 0)


if __name__ == "__main__":
    raise SystemExit(main())
