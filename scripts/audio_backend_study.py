"""Measure a bounded Mac audio service or audit its saved samples (stdlib only)."""
import argparse
from collections import defaultdict
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import random
import re
from statistics import median
import subprocess
import sys
import tempfile

from audio_reference import RATE, write_fixture
from source_evidence import verify_sources

ROOT = Path(__file__).resolve().parents[1]
METHODS = ("radix2", "newton8", "vdsp")
SIZES = (256, 1024, 2048)
PRECISIONS = (32, 64)
TRIALS = 5
TOL = {32: 2e-5, 64: 2e-11}
CASES = {"zero", "impulse", "dc", "nyquist", "off_bin", "mixed_levels",
         "noise_11", "noise_37", "noise_101", "finite_clip"}
SOURCES = (["Cargo.toml", "Cargo.lock", "examples/audio_stft.rs", "scripts/bounded.py",
            "scripts/audio_reference.py", "scripts/audio_backend_study.py"]
           + sorted(p.relative_to(ROOT).as_posix() for p in (ROOT/"examples/audio_stft").glob("*.rs"))
           + sorted(p.relative_to(ROOT).as_posix() for p in (ROOT/"src").rglob("*.rs"))
           + ["examples/support/allocations.rs", "examples/support/rss.rs"])
RAW = ROOT / "results/raw/audio-backends.jsonl"
SUMMARY = ROOT / "results/derived/audio-backends.json"
FLAGS = ["cargo", "build", "--locked", "--offline", "--release", "--example", "audio_stft"]


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def command(*args):
    return subprocess.check_output(args, cwd=ROOT, text=True).strip()


def worker(*args):
    exe = ROOT/"target/release/examples/audio_stft"
    job = subprocess.run([sys.executable, ROOT/"scripts/bounded.py", "--seconds", "60", "--",
                          exe, "--backend-study", *map(str, args)], cwd=ROOT,
                         capture_output=True, text=True, timeout=68)
    if job.returncode:
        raise RuntimeError(job.stderr)
    rss = re.search(r"sampled_peak_kib=(\d+) exit=0", job.stderr)
    require(rss, "missing bounded-runner exit status")
    return [json.loads(line) for line in job.stdout.splitlines()], int(rss[1])


def check_accuracy(rows, bits):
    require(len(rows) == len(CASES) and {r["case"] for r in rows} == CASES, "missing input case")
    overall = True
    for r in rows:
        target = ("waveform", "magnitudes") if r["case"] == "finite_clip" else ("forward", "inverse_reference", "roundtrip")
        for key in target:
            m = r[key]
            rel = m["relative_l2"]
            passed = (m["nonfinite"] == 0 and
                      m["max_abs"] <= TOL[bits]*max(1, m["reference_max_abs"]) and
                      (m["max_abs"] == 0 if rel is None else rel <= TOL[bits]))
            require(m["pass"] == passed, "inconsistent accuracy decision")
            overall &= passed
    return overall


def channel_counts(n):
    return (1, 8, 32) if n == 2048 else (1,)


def record():
    require(sys.platform == "darwin", "measurement requires macOS with Accelerate")
    env = {**os.environ, "RUSTFLAGS": "", "CARGO_ENCODED_RUSTFLAGS": "", "CARGO_PROFILE_RELEASE_OPT_LEVEL": "3",
           "CARGO_PROFILE_RELEASE_LTO": "false", "CARGO_BUILD_JOBS": "1",
           "CARGO_TARGET_DIR": str(ROOT/"target")}
    subprocess.run(FLAGS, cwd=ROOT, env=env, check=True, timeout=60)
    manifest = {
        "kind": "manifest", "schema": 1, "start_utc": datetime.now(timezone.utc).isoformat(),
        "checkout_commit": command("git", "rev-parse", "HEAD"),
        "source_sha256": {p: digest(ROOT/p) for p in SOURCES},
        "cpu": command("sysctl", "-n", "machdep.cpu.brand_string"), "arch": platform.machine(),
        "macos": command("sw_vers", "-productVersion"), "macos_build": command("sw_vers", "-buildVersion"),
        "sdk": command("xcrun", "--show-sdk-version"), "rustc": command("rustc", "-Vv"),
        "cargo": command("cargo", "-V"), "python": platform.python_version(),
        "build": FLAGS, "rustflags": "", "release_opt_level": 3, "lto": False,
        "threads": 1, "veclib_maximum_threads": 1, "wall_limit_per_worker_s": 60,
        "sampled_rss_stop_mib": 900, "audio_device": False, "paced": False,
        "rate_hz": RATE, "hop": "N/4", "amplitudes": "N/2+1 bins per block per channel",
        "input": "independent non-overlapping slices of xorshift32(0x5bd1e995), excluded from timing",
        "method_order_seed": 14031, "fresh_process_trials": TRIALS, "warmup_blocks": 64,
        "measured_blocks_per_trial": 512, "warmup_transform_pairs": 64,
        "transform_batch": 16, "measured_batches_per_direction": 41,
        "reference": "Decimal 70 digits; rounded real inputs; all positive bins including DC and Nyquist",
        "tolerance": {str(k): v for k,v in TOL.items()}, "fixture_sha256": {},
        "timing": "Plan and stream allocation separate. Forward/inverse include canonical format copies and scaling. Block includes history, Hann, transform, amplitudes, gain, inverse, overlap-add and both outputs.",
        "quantiles": "nearest rank pooled by same method/precision/N/channels; process medians also retained",
        "adoption": "required accuracy, zero observed block budget overruns, median at least 10% lower than strongest comparable baseline and no p99 regression"
    }
    return collect(manifest, worker, METHODS)


def collect(manifest, run_worker, methods):
    records = [manifest]
    supported = set()
    with tempfile.TemporaryDirectory(dir=ROOT/"target") as tmp:
        for n in SIZES:
            for bits in PRECISIONS:
                path = Path(tmp)/f"{n}-{bits}.bin"
                write_fixture(path,n,bits)
                manifest["fixture_sha256"][path.name] = digest(path)
                for method in methods:
                    rows, _ = run_worker("check",method,bits,n,path)
                    passed = check_accuracy(rows,bits)
                    records.append(dict(kind="accuracy", n=n, bits=bits, method=method, cases=rows, passed=passed))
                    if passed:
                        supported.add((n,bits,method))
    for trial in range(TRIALS):
        jobs = [(n,b,m,c) for n in SIZES for b in PRECISIONS for m in methods
                for c in channel_counts(n) if (n,b,m) in supported]
        random.Random(manifest["method_order_seed"]+trial).shuffle(jobs)
        for n,bits,method,channels in jobs:
            rows,rss = run_worker("bench",method,bits,n,channels)
            sample, = rows
            records.append(dict(kind="timing", n=n, bits=bits, method=method, channels=channels,
                                trial=trial, sampled_peak_kib=rss, **sample))
        print(f"Finished independent process repetition {trial+1}/{TRIALS}",file=sys.stderr,flush=True)
    return records


def nearest(sorted_values, fraction):
    return sorted_values[math.ceil(len(sorted_values)*fraction)-1]


def summarize(rows, methods=METHODS):
    manifest, *data = rows
    require(manifest["kind"] == "manifest" and manifest["schema"] == 1, "missing manifest")
    groups = defaultdict(list)
    qualified = {}
    for row in data:
        key = row["n"],row["bits"],row["method"]
        if row["kind"] == "accuracy":
            require(key not in qualified, "duplicate accuracy group")
            qualified[key] = check_accuracy(row["cases"], row["bits"])
            require(qualified[key] == row["passed"], "incorrect qualification")
        elif row["kind"] == "timing":
            groups[(*key, row["channels"])].append(row)
        else:
            raise ValueError("unknown record type")
    require(set(qualified)=={(n,b,m) for n in SIZES for b in PRECISIONS for m in methods}, "incomplete accuracy matrix")
    expected = {(*key,c) for key,ok in qualified.items() if ok for c in channel_counts(key[0])}
    require(set(groups) == expected, "performance groups do not match accuracy gate")
    results = []
    for (n,bits,method,channels), runs in sorted(groups.items()):
        require(sorted(r["trial"] for r in runs)==list(range(TRIALS)), "missing independent repetition")
        blocks = sorted(t for run in runs for t in run["blocks_ns"])
        for run in runs:
            require(len(run["blocks_ns"]) == 512 and run["transform_batch"]==16, "incomplete block samples")
            for phase in ("forward_batches_ns", "inverse_batches_ns"):
                require(len(run[phase]) == 41 and min(run[phase])>0, "invalid transform timings")
        require(min(blocks)>0, "invalid block timing")
        fixed_keys = ("known_fft_plan_bytes", "fft_workspace_bytes", "stream_and_io_bytes")
        require(all(len({r[k] for r in runs})==1 for k in fixed_keys), "buffer mismatch")
        results.append({
            "n": n, "bits": bits, "method": method, "channels": channels,
            "blocks": len(blocks), "budget_ns": n//4*1e9/RATE,
            "p50_ns": nearest(blocks,.50), "p95_ns": nearest(blocks,.95),
            "p99_ns": nearest(blocks,.99), "max_ns": blocks[-1],
            "over_budget": sum(t*RATE > (n//4)*1_000_000_000 for t in blocks),
            "process_p50_ns": [nearest(sorted(r["blocks_ns"]),.5) for r in runs],
            "process_p99_ns": [nearest(sorted(r["blocks_ns"]),.99) for r in runs],
            "plan_median_ns": median(r["fft_plan_ns"] for r in runs),
            "additional_stream_setup_median_ns": median(r["stream_prepare_ns"] for r in runs),
            "forward_median_ns": median(t/r["transform_batch"] for r in runs for t in r["forward_batches_ns"]),
            "inverse_median_ns": median(t/r["transform_batch"] for r in runs for t in r["inverse_batches_ns"]),
            **{k:runs[0][k] for k in fixed_keys}, "sampled_peak_kib": max(r["sampled_peak_kib"] for r in runs)
        })
    return {"qualified_configurations": sum(qualified.values()), "checked_configurations": len(qualified),
            "statistics": results}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--run", action="store_true", help="run a new study in --out (defaults to target)")
    action.add_argument("--check", action="store_true", help="validate checked-in raw data and derived summary")
    parser.add_argument("--out", type=Path, help="directory for a fresh measurement")
    args = parser.parse_args()
    if args.check:
        require(args.out is None, "--out is used only with --run")
        rows = [json.loads(line) for line in RAW.read_text().splitlines()]
        expected = {"raw_sha256": digest(RAW), **summarize(rows)}
        require(expected == json.loads(SUMMARY.read_text()), "derived summary differs from raw data")
        manifest = rows[0]
        verify_sources(ROOT, manifest["checkout_commit"], manifest["source_sha256"])
        print(f"Verified {len(expected['statistics'])} timing groups and the accuracy matrix.")
    else:
        dest = args.out or ROOT/"target/audio-backends"
        dest.mkdir(parents=True,exist_ok=True)
        rows = record()
        summary = summarize(rows)
        raw = dest/"audio-backends.jsonl"
        raw.write_text("".join(json.dumps(r,allow_nan=False,separators=(",",":"))+"\n" for r in rows))
        (dest/"audio-backends.json").write_text(json.dumps({"raw_sha256":digest(raw), **summary},indent=2)+"\n")
        print(f"Saved raw samples and summary in {dest}")


if __name__ == "__main__":
    main()
