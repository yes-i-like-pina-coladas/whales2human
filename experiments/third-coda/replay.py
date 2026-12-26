"""Rebuild or check the evidence. No network access. Run from this directory."""

import argparse
import hashlib
import os
import time
from functools import lru_cache
from pathlib import Path

from records import HERE, inputs, rows, verify
from reports import Tables

DEP = "behaviour-labels/deployments.csv"
# Data archive keys and pinned project inputs. Only the listed development tapes.
JOBS = {
    "core": (["S19A", "S01", "S06"], [DEP]),
    "delivery": (["S19A", "S01"], [DEP]),
    "triple": (["S19A", "S01"], [DEP]),
    "stretch": (["S19A", "S01"], [DEP]),
    "bracket": (["S19A", "S07"], [DEP]),
    "spectrum": (["S19A", "S58B"], [DEP]),
    "voices": (["S19A", "S06/sw15_090aprh10.mat", "S06_more/sw15_090bprh10.mat"], [DEP]),
    "motion": (["S19A", "S06"], [DEP]),
    "clocks": (["S19A", "S01", "S06/sw15_090aprh10.mat", "S06_more", "S1645B"], [DEP]),
    "pressure": (["S19A", "S429C", "S06/sw15_090aprh10.mat", "S06_more"], [DEP]),
    "identity": ([], []),
    "receiver": (["S19A", "S429C"], [DEP]),
    "stereo": (["S19A", "S07"], [DEP, "stereo_caller_label.py"]),
    "may": (["S04"], []),
    "watkins": (["S28V"], ["watkins-masters/clicks", "w04-master-recount-peaks/"]),
    "controlled": ([], ["watkins-masters/separate.py"]),
    "remote": (["Remote"], ["remote_shortage.py"]),
    "array": (
        ["1706_FLAC"],
        [
            "near-join-calls.csv",
            "near_join.py",
            "far-groups-",
            "hawaii-within-group-ipis.csv",
            "far_groups.py",
            "far-groups.sha256",
        ],
    ),
    "floor": (["S19A", "floor"], ["adeon-codas-"]),
    "phase": (["S19A", "floor"], []),
    "continuity": (["S19A", "floor", "tracks"], []),
    "bottom": (["S19A", "floor", "tracks", "floor_audio"], []),
    "power": ([], []),
}


def select(names):
    data = {name for job in names for name in JOBS[job][0]}
    prefixes = tuple(name for job in names for name in JOBS[job][1])
    refs = [r for r in rows(HERE / "references.tsv", "\t") if r["path"].startswith(prefixes)]
    for prefix in prefixes:
        if not any(r["path"].startswith(prefix) for r in refs):
            raise ValueError(f"No reference for {prefix}")
    return data, refs


def run(root, names, workers):
    for key in ["OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"]:
        os.environ[key] = "1"
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    started = time.monotonic()
    keys, refs = select(names)
    files = inputs(root, keys)
    for r in refs:
        verify(HERE.parent / r["path"], r["sha256"], r["bytes"])
    print(
        f"Verified {sum(map(len, files.values()))} originals and {len(refs)} references.",
        flush=True,
    )
    if "S19A" in files:
        import design
        import records

        table = files["S19A"][0]
        tags = records.timelines(table)
        wear = records.wear_times()
        p = design.Panels(tags, wear)

    out = Tables()
    phase = None
    if "phase" in names:
        import floor_shifts

        if "floor" in names:
            phase = floor_shifts.Survey()
    for name in names:
        print(f"{time.monotonic() - started:6.1f}s  {name}", flush=True)
        if name == "core":
            import adoption
            import choice
            import fixed
            import forecast
            import joint
            import precision
            import rhythm
            import second_view

            other = records.timelines(files["S01"][0], True)
            depth = lru_cache(None)(records.pressure(files["S06"]))
            splits = {k: records.blocks(table, k) for k in [None, "Name", "Unit"]}
            design.analyze(out, p, other, depth, splits)
            forecast.analyze(out, p, depth, splits)
            second_view.analyze(out, p, other)
            precision.analyze(out, p)
            rhythm.analyze(out, p, table, depth, splits[None])
            adoption.analyze(out, p, table, other)
            choice.illustrations(out, p, rhythm.reader(table))
            joint.illustrations(out, p, rhythm.reader(table))
            fixed.analyze(out, p, table)
            fixed.early(out, p, table, other)
        elif name == "delivery":
            import delivery

            delivery.survey(out, p, table, records.timelines(files["S01"][0], True))
        elif name == "triple":
            import three_way

            three_way.analyze(out, p, table, records.timelines(files["S01"][0], True))
        elif name == "stretch":
            import stretch

            stretch.analyze(out, p, table, records.timelines(files["S01"][0], True))
        elif name == "bracket":
            import bracket

            bracket.analyze(out, p, table, files["S07"])
        elif name == "spectrum":
            import spectrum

            spectrum.analyze(out, p, table, files["S58B"])
        elif name == "voices":
            import caller_count
            import listener_gap

            caller_count.analyze(out, tags, files["S06"] + files["S06_more"])
            listener_gap.analyze(out, tags)
        elif name == "motion":
            import motion

            motion.analyze(out, p, files["S06"])
        elif name == "clocks":
            import joint_clock

            joint_clock.analyze(
                out,
                p,
                records.timelines(files["S01"][0], True),
                files["S06"] + files["S06_more"],
                files["S1645B"][0],
            )
        elif name == "pressure":
            import depth_record

            depth_record.analyze(out, p, files["S429C"][0], files["S06"] + files["S06_more"])
        elif name == "identity":
            import choice
            import identification
            import joint

            identification.analyze(out)
            choice.analyze(out)
            joint.analyze(out)
        elif name == "receiver":
            import detections

            detections.analyze(out, files["S429C"][0], tags, wear, p.retained, p.answers)
        elif name == "stereo":
            import pulses
            import stereo

            stereo.analyze(out, files["S07"], table, tags, p.pools, p.answers)
            pulses.analyze(out, files["S07"], table, tags)
        elif name == "may":
            import may

            may.analyze(out, files["S04"])
        elif name == "watkins":
            import corroborate
            import echo
            import exception
            import microphones
            import partner
            import reuse
            import watkins

            panels = watkins.analyze(out)
            book = files["S28V"][0]
            corroborate.cross(out, panels)
            corroborate.manual(out, panels, book)
            microphones.analyze(out, panels, book)
            exception.analyze(out, panels, book)
            echo.tabulate(out, panels)
            partner.analyze(out, panels)
            reuse.audit(out, panels, corroborate.identities(book)["90040"], microphones.peaks())
        elif name == "controlled":
            import synthetic

            synthetic.analyze(out, workers=workers)
        elif name == "remote":
            import remote

            remote.analyze(out, files["Remote"])
        elif name == "array":
            import hydrophones
            import paths
            import remote

            arrays = remote.hawaii(out)
            paths.summarize(out, arrays)
            hydrophones.analyze(out, arrays, files["1706_FLAC"])
        elif name == "floor":
            import floor_study

            floor_study.analyze(out, files["floor"], files["S19A"][0], phase)
        elif name == "phase":
            if phase is None:
                floor_shifts.analyze(out, files["floor"], files["S19A"][0])
            else:
                phase.finish(out)
        elif name == "continuity":
            import floor_context

            floor_context.analyze(out, files["floor"], files["S19A"][0], files["tracks"])
        elif name == "bottom":
            import floor_audio

            floor_audio.analyze(
                out, files["floor"], files["S19A"][0], files["tracks"], files["floor_audio"]
            )
        elif name == "power":
            import power

            power.analyze(out, workers=workers)
        else:
            raise ValueError(name)
    print(f"{time.monotonic() - started:6.1f}s  done", flush=True)
    return out.files()


# This derived locator table exceeds the repository's 1 MiB file limit.
# Replay still computes it in full. Use --output to retain the local copy.
LOCATORS = "floor_returns.tsv"
LOCATOR_SHA256 = "c8330b27b043bfc8a9e9a137a5cc0df3e7716a89ebecfa403200bb51019d6a39"


def check(tables, folder, exhaustive):
    expected = {x.name for x in folder.glob("*.tsv")} | {LOCATORS}
    problems = set(expected - tables.keys()) if exhaustive else set()
    for name, t in tables.items():
        path = folder / name
        payload = t.encode()
        if name == LOCATORS:
            if hashlib.sha256(payload).hexdigest() != LOCATOR_SHA256:
                problems.add(name)
            if not path.exists():
                continue
        if not path.is_file() or path.read_bytes() != payload:
            problems.add(name)
    if problems:
        raise ValueError("Missing or different files: " + ", ".join(sorted(problems)))
    if LOCATORS in tables:
        print(f"Matched {len(tables) - 1} tables byte for byte and {LOCATORS} by SHA-256.")
    else:
        print(f"Matched {len(tables)} tables byte for byte.")


def cli():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("data", type=Path, nargs="?", default=Path("."))
    p.add_argument("--only", nargs="+", choices=list(JOBS))
    p.add_argument("--workers", type=int, default=1, help="parallel simulations")
    p.add_argument(
        "--output", type=Path, help="write tables to a new directory instead of checking them"
    )
    args = p.parse_args()
    if args.workers < 1:
        p.error("workers must be positive")
    if args.output and args.output.exists():
        p.error("output already exists")
    names = [k for k in JOBS if not args.only or k in args.only]
    tables = run(args.data, names, args.workers)
    if args.output:
        args.output.mkdir(parents=True)
        for k, t in tables.items():
            (args.output / k).write_bytes(t.encode())
        print(f"Wrote {len(tables)} tables.")
    else:
        check(tables, HERE / "results", len(names) == len(JOBS))


if __name__ == "__main__":
    cli()
