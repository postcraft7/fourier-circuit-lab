"""Record the Apple Metal FFT/WHT study or verify archived samples on any OS."""
import argparse
from collections import defaultdict
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import platform
from statistics import median
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "benchmarks" / "metal"
ARCHIVE = ROOT / "results" / "raw" / "metal-m4-pro"
BATCHES = (1, 8, 32, 128, 512, 2048)
FIELDS = {
    "rfft2048f32": ("pr14_cpu_us", "vdsp_cpu_us", "metal_wall_us", "metal_gpu_us"),
    "wht256mod": ("pr14_cpu_us", "metal_wall_us", "metal_gpu_us"),
    "rfft2048f32-fusion": ("fused_wall_us", "split_wall_us", "fused_gpu_us", "split_gpu_us"),
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def command(*args):
    return subprocess.check_output(args, cwd=ROOT, text=True).strip()


def check(ok, message):
    if not ok:
        raise ValueError(message)


def summarize(directory):
    """Recompute process medians and confirm the expected workload and sample grid."""
    samples = defaultdict(list)
    raw = []
    devices = set()
    for mode in ("run", "fusion"):
        for trial in range(4):
            path = directory / f"{mode}-{trial}.jsonl"
            rows = [json.loads(line) for line in path.read_text().splitlines()]
            raw.append({"file": path.name, "sha256": sha(path)})
            if mode == "run":
                header = rows.pop(0)
                devices.add(header["device"])
                check(header["run"] == trial and header["warm_rounds"] == 9
                      and header["timed_rounds"] == 31 and header["thread_width"] == 32
                      and header["gpu_submissions_per_sample"] == 1 and header["shared"] is True,
                      f"{path.name}: unexpected timing contract")
                expected = {(work, n) for work in ("rfft2048f32", "wht256mod") for n in BATCHES}
            else:
                expected = {("rfft2048f32-fusion", n) for n in BATCHES if n != 8}
            keys = [(row["work"], row["rows"]) for row in rows]
            check(len(keys) == len(expected) and set(keys) == expected, f"{path.name}: incomplete grid")
            for key, row in zip(keys, rows):
                work, batch = key
                check(row["run"] == trial, f"{path.name}: inconsistent trial")
                if mode == "fusion":
                    check(row["bitwise_equal"] is True, f"{path.name}: FFT controls differ")
                    errors = [row["max_row_relative_l2_gpu"]]
                else:
                    check(row["cpu_reps"] == min(64, max(1, 128 // batch)), f"{path.name}: CPU repetitions")
                    errors = [row["max_row_relative_l2_gpu"], row["max_row_relative_l2_pr"]]
                check(all(0 <= v < 2e-5 for v in errors), f"{path.name}: FFT accuracy failed")
                if work == "wht256mod":
                    check(all(v == 0 for v in errors), f"{path.name}: WHT equality failed")
                for field in FIELDS[work]:
                    values = row[field]
                    check(len(values) == 31 and all(math.isfinite(x) and x > 0 for x in values),
                          f"{path.name}: invalid samples for {field}")
                samples[key].append(row)
    check(len(devices) == 1, "expected the same GPU in all four processes")
    groups = []
    for (work, batch), rows in sorted(samples.items()):
        group = {"work": work, "rows": batch,
                 "max_gpu_relative_l2": max(r["max_row_relative_l2_gpu"] for r in rows)}
        for field in FIELDS[work]:
            per_process = [median(r[field]) for r in rows]
            group[field] = {"median": median(per_process), "per_process": per_process}
        groups.append(group)
    return devices.pop(), groups, raw


def verify(directory):
    manifest = json.loads((directory / "measurements.json").read_text())
    device, groups, raw = summarize(directory)
    check(manifest["raw"] == raw, "raw file name or SHA-256 mismatch")
    check(manifest["groups"] == groups, "stored medians or numerical errors differ from raw samples")
    check(manifest["device"] == device, "device metadata mismatch")
    print(f"{directory.name} ({device}), microseconds per batch")
    for group in groups:
        work = group["work"]
        metrics = "  ".join(f"{key}={group[key]['median']:.3f}" for key in FIELDS[work])
        print(f"{work:19s} {group['rows']:4d}  {metrics}")


def build(work):
    cargo = work / "cargo"
    # Metal and Accelerate must link to the same native architecture as the worker.
    host = next(line.split()[1] for line in command("rustc", "-vV").splitlines() if line.startswith("host:"))
    command("cargo", "build", "--locked", "--offline", "--release", "--lib", "--target", host, "--target-dir", cargo)
    release = cargo / host / "release"
    lib = work / "libprcpu.a"
    command("rustc", "--edition=2021", "--crate-type=staticlib", "--target", host, "-C", "opt-level=3",
            "--extern", f"fft_research={release / 'libfft_research.rlib'}",
            "-L", f"dependency={release / 'deps'}", SRC / "cpu.rs", "-o", lib)
    worker = work / "metal-worker"
    command("xcrun", "clang++", "-std=c++17", "-O3", "-fobjc-arc", SRC / "bench.mm", lib,
            "-framework", "Foundation", "-framework", "Metal", "-framework", "Accelerate", "-o", worker)
    return worker


def record(destination):
    destination = destination.resolve()
    if platform.system() != "Darwin":
        raise ValueError("record requires macOS with an accessible Metal device")
    if destination.exists():
        raise FileExistsError(f"choose a new directory for this run: {destination}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="metal-", dir=destination.parent) as tmp:
        work = Path(tmp)
        worker = build(work)
        result = work / "samples"
        result.mkdir()
        started = datetime.now(timezone.utc).isoformat()
        for mode, prefix in (("mixed", "run"), ("fusion", "fusion")):
            for trial in range(4):
                with (result / f"{prefix}-{trial}.jsonl").open("xb") as out:
                    subprocess.run([worker, mode, str(trial)], cwd=SRC, stdout=out, check=True, timeout=180)
        device, groups, raw = summarize(result)
        source = [*(SRC / name for name in ("bench.mm", "cpu.rs", "kernels.metal", "split.metal")),
                  Path(__file__).resolve(), ROOT / "examples/audio_stft/accelerate.rs",
                  ROOT / "Cargo.toml", ROOT / "Cargo.lock", *sorted((ROOT / "src").rglob("*.rs"))]
        manifest = {
            "device": device, "os": platform.platform(), "macos_build": command("sw_vers", "-buildVersion"),
            "start_utc": started, "cpu_git_commit": command("git", "rev-parse", "HEAD"),
            "source_sha256": {p.relative_to(ROOT).as_posix(): sha(p) for p in source if p.is_file()},
            "rustc": command("rustc", "-Vv"), "clang": command("xcrun", "clang++", "--version").splitlines()[0],
            "macos_sdk": command("xcrun", "--show-sdk-version"), "worker_sha256": sha(worker),
            "units": "microseconds per batch", "groups": groups, "raw": raw,
        }
        (result / "measurements.json").write_text(json.dumps(manifest, indent=2) + "\n")
        result.rename(destination)
    print(f"Saved {destination}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    sub.add_parser("record", help="build and run both studies in four processes each").add_argument(
        "directory", type=Path, help="new destination directory")
    sub.add_parser("verify", help="verify hashes, accuracy and medians without a GPU").add_argument(
        "directory", type=Path, nargs="?", help="one recording (default: all published recordings)")
    args = parser.parse_args()
    if args.action == "record":
        record(args.directory)
    else:
        paths = [args.directory] if args.directory else sorted(p.parent for p in ARCHIVE.glob("*/measurements.json"))
        check(bool(paths), "no published Metal measurements found")
        for path in paths:
            verify(path)


if __name__ == "__main__":
    main()
