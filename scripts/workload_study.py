"""Measure flag ingestion and 2D convolution, and screen exact cyclic DFT circuits."""
import argparse
from collections import defaultdict
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import random
import re
from statistics import median
import subprocess
import sys

from source_evidence import verify_sources

ROOT = Path(__file__).resolve().parents[1]
IMAGE_SIZES = [(n, k) for n in (128, 512, 1024) for k in (7, 63)]
IMAGE_METHODS = ("spatial", "vimage", "vdsp2d")
XOR_METHODS = ("pairs", "support", "wht", "path_cancellation")
FEATURE_METHODS = (("byte", "requested_only"), ("byte", "wht_select"),
                   ("fields", "requested_only"), ("fields", "wht_select"),
                   ("fields", "pack_then_wht_select"))
TRIALS = 3
CLANG = ["clang++", "-std=c++20", "-O3", "-DNDEBUG", "-Wall", "-Wextra", "-Werror",
         "cpp/image_convolution.cpp", "-framework", "Accelerate", "-o", "target/image_convolution"]
CARGO = ["cargo", "build", "--locked", "--offline", "--release", "--example", "flag_xor",
         "--example", "cyclic_exact"]
SOURCES = sorted({"Cargo.toml", "Cargo.lock", "cpp/image_convolution.cpp", "examples/flag_xor.rs",
                  "examples/flag_xor/study.rs", "examples/cyclic_exact.rs", "scripts/bounded.py",
                  "scripts/workload_study.py"} |
                 {str(p.relative_to(ROOT)) for folder in ("src", "examples/cyclic_exact", "examples/flag_xor", "examples/support")
                  for p in (ROOT/folder).rglob("*.rs")})


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def command(*args):
    return subprocess.check_output(args, cwd=ROOT, text=True).strip()


def worker(*args):
    result = subprocess.run([sys.executable, "scripts/bounded.py", "--seconds", "60", "--", *map(str, args)],
                            cwd=ROOT, text=True, capture_output=True, timeout=68)
    if result.returncode:
        raise RuntimeError(f"{args}: {result.stderr}")
    rss = re.search(r"sampled_peak_kib=(\d+) exit=0", result.stderr)
    require(rss, "missing worker exit status")
    return {"samples": [json.loads(line) for line in result.stdout.splitlines()],
            "sampled_peak_kib": int(rss[1])}


def record():
    require(sys.platform == "darwin", "measurement requires macOS and Accelerate")
    env = {**os.environ, "RUSTFLAGS": "", "CARGO_ENCODED_RUSTFLAGS": "", "CARGO_BUILD_JOBS": "1",
           "CARGO_PROFILE_RELEASE_OPT_LEVEL": "3", "CARGO_PROFILE_RELEASE_LTO": "false",
           "CARGO_TARGET_DIR": str(ROOT/"target")}
    for cmd in (CARGO, CLANG):
        subprocess.run(cmd, cwd=ROOT, env=env, check=True, timeout=60)
    manifest = {
        "kind": "manifest", "schema": 1, "start_utc": datetime.now(timezone.utc).isoformat(),
        "checkout_commit": command("git", "rev-parse", "HEAD"),
        "source_sha256": {s: sha(ROOT/s) for s in SOURCES},
        "cpu": command("sysctl", "-n", "machdep.cpu.brand_string"), "arch": platform.machine(),
        "macos": command("sw_vers", "-productVersion"), "build": command("sw_vers", "-buildVersion"),
        "sdk": command("xcrun", "--show-sdk-version"), "clang": command("clang++", "--version").splitlines()[0],
        "rustc": command("rustc", "-Vv"), "cargo": command("cargo", "-V"), "python": platform.python_version(),
        "commands": [CARGO, CLANG], "rustflags": "", "release_opt_level": 3, "lto": False,
        "threads": 1, "veclib_maximum_threads": 1, "vimage_tiling": False,
        "wall_timeout_per_worker_s": 60, "sampled_rss_stop_mib": 900, "fresh_process_repetitions": TRIALS,
        "images": {"method_order_seed": 18031, "fixture": "xorshift32(79), dyadic pixels and nonseparable kernel",
                   "contract": "single float32 plane, zero exterior, true centered linear convolution, same crop",
                   "first": "prepare plan and compute first image; fixture and caller output allocation excluded",
                   "reuse": "same resident input and prepared kernel, 1 warmup then 5 ordered whole-image times"},
        "flags": {"seeds": [7, 31], "input": "native event bytes or materialized [u8;8] binary fields",
                  "method_order": "rotate left by process index within each workload",
                  "scope": "fixture creation excluded; all ingestion, guards, transform/count and requested output included",
                  "warmup": 4, "batches": 21, "iterations": "recorded for each batch; setup outside each call"},
        "screen": {"n": 256, "axes_e_A": [[2, 3], [1, 7], [1, 119]], "levels_max": 2,
                   "filter": "8n <= erA <= 9n; occupied child shorter and safely packed; outer 6er < n",
                   "model": "one per base-field add/sub/mul; setup once, evaluation repeated; inversions already included"}
    }
    rows = [manifest]
    for n, k in [(16, 5), *IMAGE_SIZES]:
        rows.append(dict(kind="image_check", side=n, kernel=k,
                         **worker("target/image_convolution", "check", n, k)))
    rows.append(dict(kind="recursion", **worker("target/release/examples/cyclic_exact", "--screen-recursion")))
    for trial in range(TRIALS):
        rows.append(dict(kind="flags", trial=trial,
                         **worker("target/release/examples/flag_xor", "--bench", trial)))
        jobs = [(n, k, method) for n, k in IMAGE_SIZES for method in IMAGE_METHODS]
        random.Random(18031+trial).shuffle(jobs)
        for n, k, method in jobs:
            rows.append(dict(kind="image", trial=trial, side=n, kernel=k, method=method,
                             **worker("target/image_convolution", method, n, k)))
        print(f"Finished workloads repetition {trial+1}/{TRIALS}", file=sys.stderr, flush=True)
    return rows


def image_checks(rows):
    expected = {(16, 5), *IMAGE_SIZES}
    require(len(rows) == len(expected) and {(r["side"], r["kernel"]) for r in rows} == expected,
            "incomplete image validation grid")
    for row in rows:
        checks = row["samples"]
        count = 3 if row["side"] == 16 else 1
        require([v["method"] for v in checks] == ["vimage", "vdsp2d"]*count, "image validation methods")
        require(all(v["pixels"] == row["side"]**2 and 0 <= v["relative_l2"] <= 3e-5
                    and 0 <= v["max_abs"] <= 3e-5 for v in checks), "image oracle mismatch")
        if count == 3:
            require(all(v["max_abs"] == 0 for v in checks[2:4]), "nonzero output for zero input")


def image_summary(rows, methods=IMAGE_METHODS, memory_key="process_max_rss_bytes"):
    groups = defaultdict(list)
    for r in rows:
        sample, = r["samples"]
        groups[r["side"], r["kernel"], r["method"]].append((r["trial"], sample))
    require(set(groups) == {(n,k,m) for n,k in IMAGE_SIZES for m in methods}, "image timing grid")
    out = []
    for (n,k,method), group in sorted(groups.items()):
        require(sorted(i for i,_ in group) == list(range(TRIALS)), "missing image trial")
        vals = [v for _,v in group]
        require(all(len(v["reuse_ns"]) == 5 and min(v["reuse_ns"]) > 0 and
                    0 < v["plan_ns"] < v["first_total_ns"] and 0 < v[memory_key] < 2**30
                    for v in vals), "invalid image timings or memory")
        require(len({v["explicit_bytes"] for v in vals}) == 1, "inconsistent explicit image storage")
        reused = median(t for v in vals for t in v["reuse_ns"])
        out.append(dict(side=n, kernel=k, method=method, plan_ns=median(v["plan_ns"] for v in vals),
                        first_total_ns=median(v["first_total_ns"] for v in vals), reuse_ns=reused,
                        reuse_images_per_second=1e9/reused, explicit_bytes=vals[0]["explicit_bytes"],
                        **{memory_key: max(v[memory_key] for v in vals)}))
    return out


def flag_summary(rows):
    expected = ({("xor256", name, method) for name in ("tiny", "short_uniform", "dense", "eight_masks")
                 for method in XOR_METHODS} |
                {("selected37", n, fmt, method) for n in (32, 256, 2048) for fmt,method in FEATURE_METHODS})
    require(sorted(r["trial"] for r in rows) == list(range(TRIALS)), "missing flag trial")
    times = defaultdict(list)
    setups = []
    for r in rows:
        setup, *samples = r["samples"]
        require(setup["kind"] == "setup", "flag setup missing")
        setups.append(setup)
        found = []
        for s in samples:
            key = ((s["kind"], s["fixture"], s["method"]) if s["kind"] == "xor256" else
                   (s["kind"], s["events"], s["input"], s["method"]))
            found.append(key)
            require(len(s["ns"]) == 21 and min(s["ns"]) > 0 and s["iterations"] in (1,16), "flag timing")
            times[key].extend(t/s["iterations"] for t in s["ns"])
        require(len(found) == len(expected) and set(found) == expected, "incomplete flag workload")
    return {"setup_median_ns": {"path_plan": median(s["plan_ns"] for s in setups),
                                "sign_table": median(s["signs_ns"] for s in setups)},
            "groups": [{"case": key, "median_ns": median(ns)} for key,ns in sorted(times.items())]}


def screen_summary(rows):
    row, = rows
    expected = {"classical", "outer-1-18-119", "outer-1-19-119"}
    for width, children in ((18, ("2-12-3", "2-13-3", "1-11-7")), (19, ("2-14-3", "2-15-3", "1-12-7"))):
        expected.update(f"outer-1-{width}-119-inner-{child}" for child in children)
    require(len(row["samples"]) == len(expected) and {r["path"] for r in row["samples"]} == expected,
            "incomplete circuit screen")
    out = []
    for r in row["samples"]:
        require(r["basis_checked"] == r["n"] == 256 and r["other_inputs"] == 6, "untested circuit")
        online = sum(r["online_"+k] for k in ("add","sub","mul"))
        setup = sum(r["setup_"+k] for k in ("add","sub","mul"))
        out.append(dict(path=r["path"], gates=r["gates"], setup_ops=setup, online_ops=online,
                        cold_ops=online+setup, ops_for_1000=1000*online+setup,
                        explicit_bytes=r["plan_bytes"]+r["arena_bytes"]+r["input_output_bytes"],
                        padding_slots=sum(2*b["calls"]*b["padding_slots_per_operand"] for b in r["boxes"]),
                        auxiliary_calls=sum(b["aux_forward_live"]+b["aux_forward_fixed"]+b["aux_inverse"]
                                            for b in r["boxes"])))
    return out


def derive(rows):
    manifest, *data = rows
    require(manifest["kind"] == "manifest" and manifest["schema"] == 1, "manifest")
    groups = defaultdict(list)
    for r in data:
        require(0 <= r["sampled_peak_kib"] < 900*1024, "worker exceeded sampled budget")
        groups[r["kind"]].append(r)
    require(set(groups) == {"image_check","image","flags","recursion"}, "unexpected records")
    image_checks(groups["image_check"])
    return {"images": image_summary(groups["image"]), "flags": flag_summary(groups["flags"]),
            "recursion": screen_summary(groups["recursion"])}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--run", action="store_true")
    mode.add_argument("--check", action="store_true")
    parser.add_argument("--out", type=Path, help="destination for a fresh run (defaults to target)")
    args = parser.parse_args()
    if args.check:
        require(args.out is None, "--out needs --run")
        raw = ROOT/"results/raw/workload-study.jsonl"
        rows = [json.loads(line) for line in raw.read_text().splitlines()]
        summary = json.loads((ROOT/"results/derived/workload-study.json").read_text())
        require(summary == {"raw_sha256": sha(raw), **json.loads(json.dumps(derive(rows)))},
                "derived data differ from raw samples")
        manifest = rows[0]
        verify_sources(ROOT, manifest["checkout_commit"], manifest["source_sha256"])
        print("Verified 18 image groups, 31 flag groups and all nine circuit cost records.")
    else:
        out = args.out or ROOT/"target/workload-study"
        out.mkdir(parents=True, exist_ok=True)
        rows = record()
        summary = derive(rows)
        raw = out/"workload-study.jsonl"
        raw.write_text("".join(json.dumps(r, allow_nan=False, separators=(",", ":"))+"\n" for r in rows))
        (out/"workload-study.json").write_text(json.dumps({"raw_sha256": sha(raw), **summary}, indent=2)+"\n")
        print(f"Saved raw records and derived costs in {out}")


if __name__ == "__main__":
    main()
