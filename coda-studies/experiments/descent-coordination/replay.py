"""Recompute the evidence in fresh subprocesses and compare captured stdout."""

from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import argparse
import difflib
import os
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
TASKS = """ascertainment recurrence detection ceiling power local-plants plants continuous
ties joint_edits edits rank_check array_audio array_bands array_check hawaii_audio
hawaii_blind hawaii_positions exact_check onset geometry bounds phase audit records
cadence chain chain_plants chain_rivals change_case channels context cross_sensor
enlarged exact field fragility hawaii hidden listener local-field mauritius
other_audio paths profiles protection pulses relaxed replacement residual self_plants
stress tails transfer alternatives limit gradient subset roster_audit staggered double double_check verify prediction search imputation position sequence tolerance""".split()
PRIMARY = "verify onset geometry bounds audit rank_check exact exact_check phase limit gradient".split()


def command(name, folder):
    if name not in TASKS:
        raise KeyError(name)
    script = {"plants": "plant", "local-plants": "local", "local-field": "local"}.get(
        name, name
    )
    cmd = [sys.executable, str(HERE / (script + ".py"))]
    if name != "power":
        cmd.append(str(folder))
    if script == "local":
        cmd.append("simulate" if name.endswith("plants") else "field")
    return cmd


def run(name, folder, output, env):
    t = time.monotonic()
    p = subprocess.run(command(name, folder), cwd=HERE, env=env, capture_output=True)
    label = f"{name} ({time.monotonic() - t:.1f} s)"
    if output:
        (output / (name + ".txt")).write_bytes(p.stdout)
        if p.stderr:
            (output / (name + ".stderr")).write_bytes(p.stderr)
    warn = p.stderr.decode(errors="replace").strip()
    if p.returncode:
        return False, label + " error\n" + warn[-1500:]
    target = HERE / "results" / (name + ".txt")
    if target.read_bytes() != p.stdout:
        lines = difflib.unified_diff(
            target.read_text(encoding="utf-8").splitlines(True),
            p.stdout.decode(errors="replace").splitlines(True),
            fromfile="expected",
            tofile="observed",
            n=1,
        )
        return False, label + " difference\n" + "".join(lines)[:1000]
    return True, label + ("\n" + warn[:500] if warn else "")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "folder",
        type=Path,
        help="Local directory with S19A, S07, S06, S04, S08 and S130",
    )
    parser.add_argument("--jobs", type=int, default=1, help="Concurrent analyses, 1–4")
    parser.add_argument(
        "--output", type=Path, help="Optional, new directory for the raw replay logs"
    )
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--only", choices=TASKS, nargs="+", help="Run named results in this order"
    )
    group.add_argument(
        "--primary",
        action="store_true",
        help="Reproduce the core timing tests with S19A and the repository labels",
    )
    args = parser.parse_args()
    if not 1 <= args.jobs <= 4 or not __debug__ or os.getenv("PYTHONOPTIMIZE"):
        parser.error("Use 1–4 jobs and enable Python assertions")
    if args.output:
        args.output.mkdir(parents=True, exist_ok=False)
    logs = {f.stem for f in (HERE / "results").glob("*.txt")}
    if logs != set(TASKS) or len(logs) != len(TASKS):
        parser.error(
            f"Result register differs: {sorted(logs.symmetric_difference(TASKS))}"
        )
    names = PRIMARY if args.primary else list(dict.fromkeys(args.only or TASKS))
    env = {
        **os.environ,
        "OPENBLAS_NUM_THREADS": "1",
        "OMP_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1",
        "PYTHONHASHSEED": "0",
        "PYTHONUTF8": "1",
        "PYTHONDONTWRITEBYTECODE": "1",
    }
    errors = 0
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        jobs = [
            pool.submit(run, n, args.folder.resolve(), args.output, env) for n in names
        ]
        for j in as_completed(jobs):
            ok, msg = j.result()
            errors += not ok
            print("ok" if ok else "FAIL", msg, flush=True)
    print(f"{len(names) - errors}/{len(names)} outputs matched exactly")
    return int(errors > 0)


if __name__ == "__main__":
    sys.exit(main())
