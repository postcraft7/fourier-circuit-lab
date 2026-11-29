"""Record or verify the batched, multidimensional and prepared-filter CPU study."""
import argparse
import csv
import hashlib
import json
import math
import platform
import statistics
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SHAPES = [((16,), 32), ((32,), 32), ((64,), 32), ((128,), 32), ((257,), 7),
          ((2048,), 32), ((64, 96), 3), ((64, 128), 3), ((256, 256), 1),
          ((1024, 1024), 1), ((16, 24, 32), 2)]


def grid(apple):
    cases = set()
    for bits in (32, 64):
        for shape, batch in SHAPES:
            for order in (("natural",) if len(shape) == 1 else ("natural", "transposed")):
                for kind in ("real", "complex"):
                    if kind == "complex" and len(shape) == 1 and shape[0] < 257:
                        continue
                    methods = ["library", "realfft-rustfft" if kind == "real" else "rustfft"]
                    if len(shape) == 1 and kind == "real":
                        methods += ["individual-rows"]
                        if apple and shape[0] & (shape[0] - 1) == 0:
                            methods += ["vdsp-rows"]
                    if apple and len(shape) == 1 and kind == "complex" and shape[0].bit_count() == 1:
                        methods += ["vdsp-rows"]
                    if apple and len(shape) == 2 and all(n & (n - 1) == 0 for n in shape):
                        methods += ["vdsp-2d"]
                    for method in methods:
                        for direction in ("forward", "inverse"):
                            cases.add((kind, shape, batch, bits, order, direction, method))
        for n in (8, 17, 64, 128, 256, 480, 1009, 2048, 65536, 1048576):
            methods = ["library", "rustfft"]
            if apple and n.bit_count() == 1:
                methods += ["vdsp-rows"]
            for method in methods:
                for direction in ("forward", "inverse"):
                    cases.add(("complex", (n,), 1, bits, "natural", direction, method))
        for n in (480, 2048, 65536):
            for method in ("library", "separate-product"):
                cases.add(("convolution", (n,), 1, bits, "natural", "apply", method))
    return cases


def check(rows, trial, apple):
    expected = grid(apple)
    for r in rows:
        key = (r["kind"], tuple(r["shape"]), r["batch"], r["bits"], r["order"], r["direction"], r["method"])
        if key not in expected:
            raise ValueError(f"duplicate or unknown cell {key}")
        expected.remove(key)
        count = math.prod(key[1]) * key[2]
        if (r["trial"] != trial or r["reps"] != (131072 + count - 1) // count
                or r["allocations"] != 0 or len(r["batches_ns"]) != 7
                or any(type(t) is not int or t <= 0 for t in r["batches_ns"])
                or not 0 <= r["relative_l2_vs_control"] < (4e-6 if key[3] == 32 else 4e-13)):
            raise ValueError(f"invalid timings, arithmetic, or allocations {key}")
    if expected:
        raise ValueError(f"{len(expected)} missing cells; first {min(expected)}")


def command(*args):
    return subprocess.check_output(args, cwd=ROOT, text=True).strip()


def record(path, trials):
    if trials < 1 or path.exists():
        raise ValueError("record requires a new output file and at least one process")
    output = command("cargo", "build", "--release", "--locked", "--example", "general_fft",
                     "--manifest-path", "benchmarks/fft-libraries/Cargo.toml", "--target-dir", "target/general-bench",
                     "--message-format=json-render-diagnostics")
    exe = next(Path(r["executable"]) for line in output.splitlines()
               if (r := json.loads(line)).get("executable") and r["target"]["name"] == "general_fft")
    apple = sys.platform == "darwin"
    meta = dict(suite="general_fft", schema=1, trials=trials, apple=apple, rounds=7,
                platform=platform.platform(), machine=platform.machine(), cpu=platform.processor(),
                rustc=command("rustc", "-Vv"), revision=command("git", "rev-parse", "HEAD"),
                dirty=bool(command("git", "status", "--porcelain", "--", "src", "benchmarks/fft-libraries",
                                   "examples/audio_stft/accelerate.rs", "examples/support/allocations.rs")),
                binary_sha256=hashlib.sha256(exe.read_bytes()).hexdigest())
    if apple:
        brand = subprocess.run(["sysctl", "-n", "machdep.cpu.brand_string"], capture_output=True, text=True)
        if brand.returncode == 0:
            meta["cpu"] = brand.stdout.strip()
    path.parent.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=path.parent) as temp:
        staging = Path(temp) / "records.jsonl"
        with staging.open("w", encoding="utf-8") as f:
            print(json.dumps(meta, separators=(",", ":")), file=f)
            for trial in range(trials):
                rows = [json.loads(line) for line in command(str(exe), str(trial)).splitlines()]
                check(rows, trial, apple)
                for r in rows:
                    print(json.dumps(r, separators=(",", ":")), file=f)
        # Publish only complete, verified runs, preserving existing evidence.
        with path.open("xb") as dest:
            dest.write(staging.read_bytes())


def verify(path, show):
    with path.open(encoding="utf-8") as f:
        meta = json.loads(next(f))
        if (meta["schema"] != 1 or meta["suite"] != "general_fft" or meta["rounds"] != 7
                or meta["trials"] < 1 or len(meta["binary_sha256"]) != 64):
            raise ValueError("unexpected manifest")
        by_trial = defaultdict(list)
        for line in f:
            r = json.loads(line)
            by_trial[r["trial"]].append(r)
    if set(by_trial) != set(range(meta["trials"])):
        raise ValueError("incomplete process set")
    groups = defaultdict(list)
    for trial, rows in by_trial.items():
        check(rows, trial, meta["apple"])
        for r in rows:
            key = (r["kind"], "x".join(map(str, r["shape"])), r["batch"], r["bits"], r["order"], r["direction"], r["method"])
            groups[key].append(statistics.median(r["batches_ns"]) / r["reps"])
    if show:
        writer = csv.writer(sys.stdout, lineterminator="\n")
        writer.writerow(("kind","shape","batch","bits","order","direction","method","processes","median_ns"))
        for key, values in sorted(groups.items()):
            writer.writerow((*key,len(values),statistics.median(values)))
    else:
        print(f"{len(groups)} conditions x {meta['trials']} processes verified")


def real_table(paths):
    """Publish matched standalone medians; an empty cell denotes an unsupported adapter."""
    data = {}
    for path in paths:
        with path.open(encoding="utf-8") as f:
            meta = json.loads(next(f))
            if meta["suite"] != "real_range" or set(meta["sha256"]) != {"baseline", "candidate"}:
                raise ValueError("expected paired real_range results")
            for line in f:
                r = json.loads(line)
                key = (r["n"], r["bits"], r["direction"], r["build"], r["method"])
                trials = data.setdefault(key, {})
                if r["trial"] in trials:
                    raise ValueError(f"duplicate process for {key}")
                trials[r["trial"]] = (None if r.get("status") == "unsupported" else
                                      statistics.median(r["batches_ns"]) / r["reps"] / 1000)
        for n in meta["sizes"]:
            for bits in meta["bits"]:
                for direction in meta["directions"]:
                    for build in meta["sha256"]:
                        for method in meta["methods"]:
                            values = data[n, bits, direction, build, method]
                            if set(values) != set(range(meta["trials"])):
                                raise ValueError("incomplete process set")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    fftw = sorted({key[-1] for key in data if key[-1].startswith("fftw-")})
    writer.writerow(("points", "bits", "direction", "baseline_newton8_us", "newton8_us",
                     "classical_us", "realfft_us", "vdsp_us", *(m.replace("-", "_") + "_us" for m in fftw),
                     "baseline_over_newton8"))
    for k in sorted({k[:3] for k in data}):
        cells = []
        for build, method in (("baseline", "newton8"), ("candidate", "newton8"), ("candidate", "classical"),
                              ("candidate", "realfft"), ("candidate", "vdsp"), *(("candidate", m) for m in fftw)):
            values = list(data.get((*k, build, method), {}).values())
            if None in values and any(v is not None for v in values):
                raise ValueError("inconsistent support across processes")
            cells.append(None if not values or values[0] is None else statistics.median(values))
        ratio = cells[0] / cells[1] if cells[0] and cells[1] else None
        writer.writerow((*k, *("" if v is None else f"{v:.6f}" for v in (*cells, ratio))))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    p = sub.add_parser("record")
    p.add_argument("path", type=Path)
    p.add_argument("--trials", type=int, default=4)
    p = sub.add_parser("verify")
    p.add_argument("path", type=Path)
    p.add_argument("--summary", action="store_true")
    p = sub.add_parser("real-table")
    p.add_argument("paths", nargs="+", type=Path)
    args = parser.parse_args()
    if args.action == "real-table":
        real_table(args.paths)
        return
    if args.action == "record":
        record(args.path, args.trials)
    verify(args.path, getattr(args, "summary", False))


if __name__ == "__main__":
    main()
