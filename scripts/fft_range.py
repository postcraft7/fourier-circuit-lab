"""Compare real_range binaries in fresh processes with alternating build and case order."""
import argparse
import csv
import hashlib
import io
import itertools
import json
import math
import os
import platform
import shutil
import statistics
import subprocess
import sys
import tempfile
import zipfile
from collections import defaultdict
from contextlib import contextmanager
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BENCHMARK = Path("benchmarks/fft-libraries")


def build_example(root, target, fftw):
    # Cargo reports the executable path, including .exe and any target triple.
    out = subprocess.check_output(
        ["cargo", "build", "--release", "--locked", "--example", "real_range",
         "--manifest-path", str(root / BENCHMARK / "Cargo.toml"), "--target-dir", str(target),
         "--message-format=json-render-diagnostics", *(["--features", "fftw"] if fftw else [])], cwd=ROOT, encoding="utf-8")
    for line in out.splitlines():
        record = json.loads(line)
        if (record["reason"] == "compiler-artifact" and record["target"]["name"] == "real_range"
                and record.get("executable")):
            return Path(record["executable"]).resolve(strict=True)
    raise RuntimeError("Cargo did not report a real_range executable")


@contextmanager
def executables(a):
    if a.build_baseline is None:
        binaries = {"candidate": a.candidate.resolve()}
        if a.baseline:
            binaries = {"baseline": a.baseline.resolve(), **binaries}
        yield binaries, {}
        return
    core = ["Cargo.toml", "Cargo.lock", "src"]
    shared = [BENCHMARK / "Cargo.toml", BENCHMARK / "Cargo.lock", BENCHMARK / "src/main.rs",
              BENCHMARK / "examples/real_range.rs", BENCHMARK / "examples/real_range/fftw.rs", Path("examples/audio_stft/accelerate.rs")]

    def git(*args):
        return subprocess.check_output(["git", "--no-optional-locks", *args], cwd=ROOT)

    base_commit = git("rev-parse", "--verify", "--end-of-options", a.build_baseline + "^{commit}").decode().strip()
    with tempfile.TemporaryDirectory(prefix="fft-range-") as temp:
        work = Path(temp)
        baseline = work / "source"
        # Extract library sources only. Both builds get the current harness,
        # platform adapters and comparator lockfile, including uncommitted edits.
        archive = git("archive", "--format=zip", base_commit, *core)
        with zipfile.ZipFile(io.BytesIO(archive)) as z:
            z.extractall(baseline)
        for path in shared:
            destination = baseline / path
            destination.parent.mkdir(exist_ok=True, parents=True)
            shutil.copyfile(ROOT / path, destination)
        source = dict(baseline_commit=base_commit, candidate_head=git("rev-parse", "HEAD").decode().strip(),
                      candidate_paths_dirty=bool(git("status", "--porcelain", "--", *core,
                                                     *(path.as_posix() for path in shared))),
                      shared_sha256={path.as_posix(): hashlib.sha256((baseline / path).read_bytes()).hexdigest()
                                     for path in shared})
        binaries = {"baseline": build_example(baseline, work / "b", a.fftw),
                    "candidate": build_example(ROOT, work / "c", a.fftw)}
        yield binaries, {"source": source}


def summary(path):
    groups = defaultdict(list)
    unavailable = defaultdict(list)
    with path.open() as f:
        for line in f:
            row = json.loads(line)
            if "method" not in row:
                continue
            key = tuple(row[k] for k in ("n", "bits", "direction", "method", "build"))
            if row.get("status", "ok") == "ok":
                groups[key].append(statistics.median(row["batches_ns"]) / row["reps"])
            else:
                unavailable[key].append(row["reason"])
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("n", "bits", "direction", "method", "build", "processes",
                     "min_process_ns", "median_process_ns", "max_process_ns", "status", "reason"))
    for key in sorted(groups.keys() | unavailable.keys()):
        if key in unavailable:
            reasons = unavailable[key]
            if key in groups or len(set(reasons)) != 1:
                raise ValueError(f"inconsistent support across processes for {key}")
            writer.writerow((*key, len(reasons), "", "", "", "unsupported", reasons[0]))
        else:
            values = groups[key]
            writer.writerow((*key, len(values), min(values), statistics.median(values), max(values), "ok", ""))


def checked_rows(binary, a, trial, sizes, methods, bits, directions):
    command = [str(binary), str(a.min_log2), str(a.max_log2), str(a.rounds),
               str(a.points), str(trial), a.bits, a.direction, ",".join(methods)]
    if a.sizes:
        command.append(a.sizes)
    output = subprocess.check_output(command, text=True, timeout=a.timeout)
    grid = set(itertools.product(sizes, bits, directions, methods))
    rows = []
    for row in csv.DictReader(io.StringIO(output)):
        n, precision, direction, method = int(row["n"]), int(row["bits"]), row["direction"], row["method"]
        key = (n, precision, direction, method)
        if key not in grid:
            raise ValueError(f"duplicate or unexpected case {key}")
        grid.remove(key)
        case = dict(n=n, bits=precision, direction=direction, method=method)
        status = row.get("status", "ok")
        if status == "unsupported":
            if (not row["reason"] or row["reps"] != "0" or method == "realfft" or
                    (n >= (8 if method == "vdsp" else 16) and (n & (n - 1)) == 0)):
                raise ValueError(f"invalid unsupported case {row}")
            rows.append(dict(**case, status=status, reason=row["reason"]))
            continue
        if status != "ok":
            raise ValueError(f"unknown case status {status}")
        reps = int(row["reps"])
        batches = [int(row[f"batch{r}_ns"]) for r in range(a.rounds)]
        relative, maximum = float(row["relative_l2"]), float(row["max_abs_error"])
        if (reps != (a.points + n - 1) // n or min(batches) <= 0 or
                not 0 <= relative < (3e-6 if precision == 32 else 3e-13) or
                not math.isfinite(maximum) or maximum < 0):
            raise ValueError(f"invalid timing or accuracy record {row}")
        rows.append(dict(**case, reps=reps, batches_ns=batches,
                         relative_l2=relative, max_abs_error=maximum))
    if grid:
        raise ValueError(f"missing {len(grid)} cases; first {min(grid)}")
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--candidate", type=Path, help="candidate real_range executable")
    p.add_argument("--baseline", type=Path, help="baseline real_range built with the same example")
    p.add_argument("--build-baseline", metavar="REF",
                   help="build a local Git revision and current sources in temporary directories, then measure both")
    p.add_argument("--out", type=Path, help="output JSON Lines file")
    p.add_argument("--trials", type=int, default=4, help="fresh processes per binary")
    p.add_argument("--rounds", type=int, default=4, help="timed batches per process per case")
    p.add_argument("--points", type=int, default=262144, help="minimum transformed points per batch")
    p.add_argument("--min-log2", type=int, default=6)
    p.add_argument("--max-log2", type=int, default=20)
    p.add_argument("--sizes", help="explicit positive lengths, comma-separated, overriding the exponent range")
    p.add_argument("--bits", choices=("32", "64", "both"), default="both")
    p.add_argument("--direction", choices=("forward", "inverse", "both"), default="both")
    p.add_argument("--fftw", choices=("estimate", "measure"), help="include the specified Windows FFTW planner")
    p.add_argument("--methods", default="all",
                   help="comma-separated subset of classical,newton8,realfft and the enabled platform controls "
                        "(vdsp, fftw-estimate or fftw-measure)")
    p.add_argument("--timeout", type=int, default=600, help="maximum seconds per process")
    p.add_argument("--summarize", type=Path, help="print per-process median statistics from existing JSONL")
    a = p.parse_args()
    if a.summarize:
        summary(a.summarize)
        return
    if a.out is None or (a.candidate is None and a.build_baseline is None):
        p.error("supply --out and either --candidate or --build-baseline REF")
    if a.build_baseline is not None:
        if a.baseline is not None or a.candidate is not None:
            p.error("--build-baseline builds both binaries; use it without --baseline and --candidate")
        if a.out.exists():
            p.error("--build-baseline requires a new --out file")
    if not (0 <= a.min_log2 <= a.max_log2 <= 20 and min(a.trials, a.rounds, a.points, a.timeout) > 0):
        p.error("length exponents must be in [0,20]; counts and timeout must be positive")
    if a.sizes is None:
        sizes = [1 << e for e in range(a.min_log2, a.max_log2 + 1)]
    else:
        try:
            sizes = [int(s) for s in a.sizes.split(",")]
        except ValueError:
            p.error("--sizes requires comma-separated integers")
        if len(set(sizes)) != len(sizes) or not all(1 <= n <= 1 << 20 for n in sizes):
            p.error("--sizes requires distinct lengths in [1,1048576]")
        a.sizes = ",".join(map(str, sizes))
    available = ["classical", "newton8", "realfft"]
    if sys.platform == "darwin":
        available.append("vdsp")
    if a.fftw:
        if sys.platform != "win32":
            p.error("--fftw requires Windows and the FFTW import libraries")
        available.append("fftw-" + a.fftw)
    methods = available if a.methods == "all" else a.methods.split(",")
    if set(methods) - set(available) or len(set(methods)) != len(methods):
        p.error(f"select distinct methods from {','.join(available)}")
    bits = [32, 64] if a.bits == "both" else [int(a.bits)]
    directions = ["forward", "inverse"] if a.direction == "both" else [a.direction]
    with executables(a) as (binaries, metadata):
        record(a, binaries, metadata, sizes, available, methods, bits, directions)


def record(a, binaries, metadata, sizes, available, methods, bits, directions):
    manifest = dict(schema=2, suite="real_range", platform=platform.platform(),
                    machine=platform.machine(), available_methods=available,
                    rustflags=os.environ.get("RUSTFLAGS", ""),
                    cpu=platform.processor(), rustc=subprocess.check_output(["rustc", "-Vv"], text=True).strip(),
                    sha256={name: hashlib.sha256(path.read_bytes()).hexdigest() for name, path in binaries.items()},
                    trials=a.trials, rounds=a.rounds, points=a.points,
                    sizes=sizes, bits=bits, directions=directions, methods=methods, **metadata)
    a.out.parent.mkdir(exist_ok=True, parents=True)
    with a.out.open("x" if a.build_baseline is not None else "w", encoding="utf-8") as f:
        print(json.dumps(manifest, separators=(",", ":")), file=f, flush=True)
        for trial in range(a.trials):
            builds = list(binaries.items())
            if trial % 2:
                builds.reverse()
            for position, (build, binary) in enumerate(builds):
                for row in checked_rows(binary, a, trial, sizes, methods, bits, directions):
                    print(json.dumps(dict(trial=trial, position=position, build=build, **row),
                                     separators=(",", ":")), file=f)
                f.flush()


if __name__ == "__main__":
    main()
