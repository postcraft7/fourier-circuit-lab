"""Check standalone Newton widths and compare two waveform-only radio FIR engines."""
import argparse
from decimal import Decimal, localcontext
import json
import math
import os
from pathlib import Path
import platform
import random
from statistics import median
import struct
import subprocess
import sys
import tempfile

from audio_reference import root_table, rounded
from source_evidence import verify_sources
from workload_study import ROOT, command, require, sha, worker

WIDTHS = (8, 16, 32, 64, 128)
BITS = (32, 64)
TOL = {32: 2e-5, 64: 2e-11}
METHODS = ("direct", "overlap_save")
CASES = ("zero", "impulse", "dc", "nyquist", "off_bin", "mixed", "noise_11", "noise_37", "noise_101")
RAW = ROOT/"results/raw/audio-limits.json"
SOURCES = ("scripts/audio_limits.py", "scripts/audio_reference.py", "scripts/workload_study.py",
           "scripts/bounded.py", "examples/newton_width.rs", "examples/audio_stft/fft.rs",
           "examples/audio_stft/newton.rs", "cpp/radio_filter.cpp", "Cargo.toml", "Cargo.lock")
RUST = ["cargo", "build", "--locked", "--offline", "--release", "--example", "newton_width"]
CPP = ["clang++", "-std=c++20", "-O3", "-DNDEBUG", "-Wall", "-Wextra", "-Werror",
       "cpp/radio_filter.cpp", "-framework", "Accelerate", "-o", "target/radio_filter"]


def fixtures(n, bits):
    rows = [[0]*n, [int(j == n//3) for j in range(n)], [0.25]*n, [(-1)**j*.25 for j in range(n)],
            [math.sin(math.tau*2.25*j/n+.4) for j in range(n)],
            [.9*(-1)**j + 1e-6j*math.cos(math.tau*3*j/n) for j in range(n)]]
    for seed in (11, 37, 101):
        rng = random.Random(seed)
        rows.append([complex(rng.uniform(-1,1),rng.uniform(-1,1)) for _ in range(n)])
    return [[complex(rounded(z.real,bits),rounded(z.imag,bits)) for z in row] for row in rows]


def direct(row):
    with localcontext() as ctx:
        ctx.prec = 70
        n = len(row)
        roots = root_table(n)
        samples = [(Decimal.from_float(z.real),Decimal.from_float(z.imag)) for z in row]
        out = []
        for k in range(n):
            re = im = Decimal(0)
            for j,(a,b) in enumerate(samples):
                c,d = roots[(k*j)%n]
                re += a*c-b*d
                im += a*d+b*c
            out.append(complex(float(re),float(im)))
        return out


def errors(ref, bins):
    require(len(ref) == len(bins), "incomplete spectrum")
    bad = sum(z is None for z in bins)
    delta = [abs(complex(*z)-r) for z,r in zip(bins,ref) if z is not None]
    norm = sum(abs(z)**2 for z in ref)
    return {"nonfinite": bad, "max_abs": max(delta, default=None), "reference_peak": max(map(abs,ref)),
            "relative_l2": math.sqrt(sum(d*d for d in delta)/norm) if norm and not bad else None}


def passed(err, tol):
    return (err["nonfinite"] == 0 and err["max_abs"] <= tol*max(1,err["reference_peak"])
            and (err["max_abs"] == 0 if err["relative_l2"] is None else err["relative_l2"] <= tol))


def record():
    require(sys.platform == "darwin", "waveform timing requires macOS Accelerate")
    env = {**os.environ, "RUSTFLAGS": "", "CARGO_ENCODED_RUSTFLAGS": "", "CARGO_BUILD_JOBS": "1",
           "CARGO_PROFILE_RELEASE_OPT_LEVEL": "3", "CARGO_PROFILE_RELEASE_LTO": "false",
           "CARGO_TARGET_DIR": str(ROOT/"target")}
    for args in (RUST, CPP):
        subprocess.run(args, cwd=ROOT, env=env, check=True, timeout=60)
    data = {"manifest": {"commit": command("git","rev-parse","HEAD"), "cpu": command("sysctl","-n","machdep.cpu.brand_string"),
                         "arch": platform.machine(), "macos": command("sw_vers","-productVersion"),
                         "os_build": command("sw_vers","-buildVersion"), "sdk": command("xcrun","--show-sdk-version"),
                         "rustc": command("rustc","-Vv"), "clang": command("clang++","--version").splitlines()[0],
                         "python": platform.python_version(), "commands": [RUST, CPP], "threads": 1,
                         "rustflags": "", "release_opt_level": 3, "lto": False, "veclib_maximum_threads": 1,
                         "wall_limit_s": 60, "sampled_rss_stop_mib": 900,
                         "source_sha256": {s: sha(ROOT/s) for s in SOURCES},
                         "newton_oracle": "direct complex DFT at 70 decimal digits on precision-rounded inputs",
                         "fir": "48 kHz, 513 symmetric taps, 512-frame hops; includes history movement and waveform output",
                         "fir_timing": "64 warmups then 512 blocks per process on deterministic xorshift32(113); input generation excluded"},
            "widths": [], "fir_check": worker("target/radio_filter","check"), "fir_trials": []}
    with tempfile.TemporaryDirectory(dir=ROOT/"target") as tmp:
        for n in WIDTHS:
            for bits in BITS:
                rows = fixtures(n,bits)
                path = Path(tmp)/"rows.bin"
                path.write_bytes(b"".join(struct.pack("<dd",z.real,z.imag) for row in rows for z in row))
                result = worker("target/release/examples/newton_width",bits,n,path)
                require(len(result["samples"]) == 2*len(rows), "wrong fixture row count")
                cases = []
                for idx,row in enumerate(rows):
                    ref = direct(row)
                    for offset,method in enumerate(("radix2","newton")):
                        sample = result["samples"][2*idx+offset]
                        require(sample["method"] == method, "wrong method order")
                        err = errors(ref,sample["bins"])
                        cases.append(dict(input=CASES[idx],method=method,**err,passed=passed(err,TOL[bits])))
                data["widths"].append(dict(n=n,bits=bits,cases=cases,fixture_sha256=sha(path),
                                           sampled_peak_kib=result["sampled_peak_kib"]))
    for i in range(5):
        for method in (METHODS[::-1] if i%2 else METHODS):
            result = worker("target/radio_filter",method)
            sample, = result["samples"]
            data["fir_trials"].append(dict(trial=i,method=method,sampled_peak_kib=result["sampled_peak_kib"],**sample))
    return data


def summarize(data):
    require(len(data["widths"]) == 10 and {(r["n"],r["bits"]) for r in data["widths"]} ==
            {(n,b) for n in WIDTHS for b in BITS}, "width grid")
    widths = []
    for row in data["widths"]:
        require(len(row["cases"]) == len(CASES)*2, "width records")
        for method in ("radix2","newton"):
            cases = [r for r in row["cases"] if r["method"] == method]
            require({r["input"] for r in cases} == set(CASES), "width inputs")
            require(all(r["passed"] == passed(r,TOL[row["bits"]]) for r in cases), "accuracy gate")
            all_pass = all(r["passed"] for r in cases)
            if method == "radix2" or row["n"] == 8:
                require(all_pass, "control or shipped leaf failed")
            widths.append(dict(n=row["n"],bits=row["bits"],method=method,
                               passed_inputs=sum(r["passed"] for r in cases),
                               nonfinite_bins=sum(r["nonfinite"] for r in cases),
                               worst_finite_relative_l2=max((r["relative_l2"] or 0) for r in cases)))
    return {"widths": widths, "fir": fir_summary(data)}


def fir_summary(data):
    checks = data["fir_check"]["samples"]
    require([r["method"] for r in checks] == list(METHODS) and
            all(r["max_pass_gain_error"] <= .02 and r["max_stop_gain"] <= .01 and
                r["max_abs"] <= 2e-5 and r["relative_l2"] <= 2e-5 for r in checks), "FIR contract")
    timings = {}
    for method in METHODS:
        group = [r for r in data["fir_trials"] if r["method"] == method]
        require(sorted(r["trial"] for r in group) == list(range(5)), "missing filter trial")
        ts = sorted(t for r in group for t in r["block_ns"])
        require(all(len(r["block_ns"]) == 512 for r in group) and min(ts) > 0, "filter samples")
        timings[method] = {"setup_ns": median(r["setup_ns"] for r in group), "p50_ns": ts[1279],
                           "p99_ns": ts[math.ceil(.99*len(ts))-1], "max_ns":ts[-1],
                           "over_budget": sum(t*48000>512*10**9 for t in ts),
                           "explicit_bytes": group[0]["explicit_bytes"]}
    return timings


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--check",action="store_true")
    group.add_argument("--run",action="store_true")
    args = parser.parse_args()
    if args.check:
        data = json.loads(RAW.read_text())
        manifest = data["manifest"]
        verify_sources(ROOT, manifest["commit"], manifest["source_sha256"])
        require(data["summary"] == summarize(data), "summary differs from observations")
        print("Verified 180 standalone accuracy cases and 5,120 waveform-only block timings.")
    else:
        data=record()
        data["summary"]=summarize(data)
        out=ROOT/"target/audio-limits.json"
        out.write_text(json.dumps(data,separators=(",",":"),allow_nan=False)+"\n")
        print(f"Saved precision and filter results in {out}")


if __name__ == "__main__":
    main()
