"""Rebuild the four contributor files from the extracted reports using CPython 3.12."""

import argparse
import hashlib
from pathlib import Path
import shutil
import stat
import zipfile
import zlib

ROOT = Path(__file__).resolve().parent
STUDIES = ROOT / "coda-studies"
COLLECTION = "coda-studies-2026-12-26.zip"
QUICK = "check-two-studies.zip"
BRIEFS = ["third-coda-brief.pdf", "one-more-click.pdf"]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def contents(folder):
    manifest = folder / "SHA256SUMS"
    files = {manifest}
    for line in manifest.read_text(encoding="utf-8").splitlines():
        expected, name = line.split("  ", 1)
        file = (folder / name).resolve()
        if not file.is_relative_to(folder) or file in files or not file.is_file():
            raise ValueError(f"Bad or missing entry {name}")
        if digest(file) != expected:
            raise ValueError(f"Changed file {name}")
        files.add(file)
    return sorted(files)


def build(folder, file, name):
    inputs = contents(folder)
    with zipfile.ZipFile(file, "x", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as archive:
        for path in inputs:
            entry = name + "/" + path.relative_to(folder).as_posix()
            header = zipfile.ZipInfo(entry, (2026, 12, 26, 0, 0, 0))
            header.create_system = 3
            header.external_attr = (stat.S_IFREG | 0o644) << 16
            archive.writestr(header, path.read_bytes(), compress_type=zipfile.ZIP_DEFLATED, compresslevel=9)
    with zipfile.ZipFile(file) as archive:
        if archive.testzip() is not None:
            raise ValueError(f"Failed ZIP check for {file.name}")
        for path in inputs:
            if archive.read(name + "/" + path.relative_to(folder).as_posix()) != path.read_bytes():
                raise ValueError(f"Archive differs at {path.name}")
    print(f"Checked {len(inputs)} files in {file.name}.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="A new, separate output directory")
    folder = parser.parse_args().output.resolve()
    if folder.exists() or folder.is_relative_to(STUDIES):
        parser.error("Use a new directory outside coda-studies.")
    folder.mkdir(parents=True)
    build(STUDIES, folder / COLLECTION, "coda-studies")
    build(STUDIES / "quick", folder / QUICK, "check-two-studies")
    for filename in BRIEFS:
        shutil.copyfile(STUDIES / "output" / "pdf" / filename, folder / filename)
    shutil.copyfile(ROOT / "SHA256SUMS", folder / "SHA256SUMS")
    reference = dict(
        line.split("  ", 1)[::-1]
        for line in (folder / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
    )
    if set(reference) != {COLLECTION, QUICK, *BRIEFS}:
        raise ValueError("Unexpected list of outputs.")
    differences = []
    for name in sorted(reference):
        actual = digest(folder / name)
        print(actual, name, sep="  ")
        if reference[name] != actual:
            differences.append(name)
    if differences:
        raise SystemExit(
            "File digests differ for " + ", ".join(differences)
            + f". ZIP bytes can vary by compressor. Local zlib version {zlib.ZLIB_RUNTIME_VERSION}."
        )
    print("Both reference archives and both PDFs match byte for byte.")


if __name__ == "__main__":
    main()
