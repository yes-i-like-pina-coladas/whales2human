"""Verify inputs, run one or all comparisons and audits, then compare generated tables."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from math import isclose
import os
from pathlib import Path
import subprocess
import sys
import time

from fetch import HERE, REPO, SOURCES, check, sha

# Every string is sequential. Independent strings may run in parallel.
CORE = ("score news audit verify_news",)
TIMING = (
    "context credit clock continuum verify_clock three joint_time budget verify_joint after_two verify_after tail_time verify_tail prefixes separable verify_separable",
    "coincidence local_path check_math feedback verify_feedback check_history",
)
PACIFIC = (
    "pacific verify_pacific pacific_sound pacific_rival verify_pacific_sound reversal check_geometry aperture aperture_time check_aperture verify_reversal",
)
REST = (
    "archive choice rivals verify_may sound fragments fragment_bands verify_fragments unlisted other_tag prefix may_clock",
    "stereo direction prior_bearing verify_direction inside_audio raw_steps collision collision_checks verify_collision",
    "inside_score inside_parts verify_inside suffix verify_suffix early verify_early early_shifts capacity verify_capacity",
    "later verify_later usual spectra verify_spectra spectrum_shifts",
    "power replay extension extension_shifts extension_checks verify_extension verify_isolation",
    "familiar tiny tiny_effects tiny_review verify_tiny expected verify_expected",
)
FINISH = ("sound_order verify_sound_order prior_sound verify_prior",)
GROUPS = {
    "core": [CORE],
    "timing": [CORE, TIMING],
    "pacific": [PACIFIC],
    "full": [CORE, TIMING, REST + PACIFIC, FINISH],
}
MASKS = set(
    "audit verify_news verify_clock verify_joint verify_inside verify_expected verify_extension verify_suffix verify_tiny verify_isolation verify_feedback verify_early verify_capacity verify_after".split()
)
ISOLATED = set(
    "audit verify_joint verify_later verify_spectra verify_inside verify_pacific separable".split()
)
NO_SITE = set(
    "verify_news verify_expected verify_suffix verify_tiny verify_early verify_capacity check_geometry verify_separable".split()
)


def command(name, data, out):
    opts = ["-I", "-S"] if name in ISOLATED else ["-S"] if name in NO_SITE else []
    args = [data, out]
    if name in MASKS:
        args.insert(1, HERE.parent / "behaviour-labels/deployments.csv")
    if name in ("power", "pacific", "verify_pacific", "check_math", "verify_separable"):
        args = [out]
    if name == "separable":
        args = ["--write", out]
    if name == "check_history":
        args = [data]
    if name == "check_geometry":
        args = []
    return [sys.executable, "-B", *opts, str(HERE / (name + ".py")), *map(str, args)]


def expected(stage):
    scripts = {name + ".py" for group in GROUPS[stage] for chain in group for name in chain.split()}
    with (HERE / "outputs.tsv").open(encoding="utf-8", newline="") as stream:
        index = list(csv.DictReader(stream, delimiter="\t"))
    tables = {r["table"] for r in index}
    if len(tables) != len(index) or tables != {p.name for p in (HERE / "results").glob("*.tsv")}:
        raise ValueError("Saved tables do not match the output index")
    return {r["table"]: r["sha256"] for r in index if r["script"] in scripts}


def compare(out, stage):
    saved = HERE / "results"
    generated = {p.name for p in out.glob("*.tsv")}
    manifest = expected(stage)
    required = set(manifest)
    if not generated or generated != required:
        raise ValueError(
            f"Unexpected file set. New {sorted(generated - required)}, missing {sorted(required - generated)}"
        )
    minor = []
    for name in sorted(generated):
        p, q = out / name, saved / name
        if sha(q) != manifest[name]:
            raise ValueError(f"Changed reference table {name}")
        if p.read_bytes() == q.read_bytes():
            continue

        def read(path):
            with path.open(newline="", encoding="utf-8") as f:
                return list(csv.reader(f, delimiter="\t"))

        for i, (r, s) in enumerate(zip(read(p), read(q), strict=True), 1):
            for j, (x, y) in enumerate(zip(r, s, strict=True), 1):
                if x == y:
                    continue
                try:
                    if (
                        "." in x
                        and "." in y
                        and isclose(float(x), float(y), abs_tol=1.1e-7, rel_tol=0.0)
                    ):
                        continue
                except ValueError:
                    pass
                raise ValueError(f"{name} row {i} field {j}: {x!r} vs {y!r}")
        minor.append(name)
    print(
        f"{len(generated)} tables checked. {len(generated) - len(minor)} byte identical.",
        flush=True,
    )
    if minor:
        print(
            "Formatting or numeric differences (at most 1.1e-7 absolute)",
            ", ".join(minor),
            flush=True,
        )
    return minor


def execute(stage, data, out, jobs):
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        raise ValueError("Run without optimizations. Audits use assertions.")
    data, out = data.resolve(), out.resolve()
    if out.is_relative_to(REPO) or out.is_relative_to(data):
        raise ValueError("Use a separate empty output directory outside the data and repository.")
    out.mkdir(parents=True, exist_ok=True)
    if any(out.iterdir()):
        raise ValueError("Use an empty output directory.")
    check(data, stage, jobs=jobs)
    logs = out / "logs"
    logs.mkdir()
    env = dict(
        os.environ,
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        PYTHONDONTWRITEBYTECODE="1",
    )

    def series(chain):
        for name in chain.split():
            path = logs / (name + ".log")
            start = time.monotonic()
            with path.open("w") as stream:
                proc = subprocess.run(
                    command(name, data, out),
                    cwd=HERE,
                    env=env,
                    stdout=stream,
                    stderr=subprocess.STDOUT,
                )
            if proc.returncode:
                raise RuntimeError(f"{name} failed, see {path.name}\n{path.read_text()[-1200:]}")
            print(f"{name} passed in {time.monotonic() - start:.1f} s", flush=True)

    for group in GROUPS[stage]:
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            list(pool.map(series, group))
    compare(out, stage)


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("data", type=Path)
    cmd.add_argument("out", type=Path)
    cmd.add_argument("--stage", choices=SOURCES, default="core")
    cmd.add_argument(
        "--jobs",
        choices=(1, 2, 3),
        type=int,
        default=1,
        help="Concurrent chains. Some randomization scripts also use three workers.",
    )
    args = cmd.parse_args()
    execute(args.stage, args.data, args.out, args.jobs)
