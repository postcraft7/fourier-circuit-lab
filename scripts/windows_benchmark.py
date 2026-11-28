"""Record or audit native Windows results for the Mac study's workloads."""
import argparse
import csv
import ctypes
from datetime import datetime, timezone
from importlib.metadata import version
import io
import json
import os
from pathlib import Path
import platform
import random
import re
import subprocess
import sys

from application_evidence import matched_timings
from audio_backend_study import collect, summarize as audio_summary
from audio_limits import METHODS as FIR_METHODS, fir_summary
from bounded_windows import LIMIT_KIB
from source_evidence import verify_sources
from workload_study import IMAGE_SIZES, ROOT, TRIALS, command, flag_summary, image_summary, require, sha

AUDIO = ("radix2", "newton8", "fftw")
IMAGE = ("spatial", "filter2d", "opencv_dft")
NAME = "windows-benchmark"
TARGET = ROOT / "target"
EXAMPLES = TARGET / "release/examples"


def run(args, timeout, env=None):
    result = subprocess.run(args, cwd=ROOT, env=env, timeout=timeout, text=True, capture_output=True)
    if result.returncode:
        raise RuntimeError(f"{args}: exit {result.returncode}\n{result.stderr}")
    return result


def worker(*args):
    result = run([sys.executable, "-B", "scripts/bounded_windows.py", "--seconds", "60", "--",
                  *map(str, args)], 70)
    peak = re.search(r"sampled_peak_kib=(\d+) exit=0", result.stderr)
    require(peak, "missing watchdog status")
    return dict(sampled_peak_kib=int(peak[1]), samples=[json.loads(line) for line in result.stdout.splitlines()])


def system_info():
    import winreg

    with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE, r"HARDWARE\DESCRIPTION\System\CentralProcessor\0") as key:
        cpu = winreg.QueryValueEx(key, "ProcessorNameString")[0].strip()
    with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE, r"SOFTWARE\Microsoft\Windows NT\CurrentVersion") as key:
        os_version = {name: winreg.QueryValueEx(key, name)[0]
                      for name in ("EditionID", "DisplayVersion", "CurrentBuildNumber", "UBR")}
    kernel = ctypes.WinDLL("kernel32", use_last_error=True)
    power = ctypes.create_string_buffer(12)  # SYSTEM_POWER_STATUS
    memory = (ctypes.c_ulonglong * 8)()  # MEMORYSTATUSEX: two DWORDs followed by seven DWORDLONGs
    memory[0] = ctypes.sizeof(memory)
    require(kernel.GetSystemPowerStatus(ctypes.byref(power)), "could not read power state")
    require(kernel.GlobalMemoryStatusEx(ctypes.byref(memory)), "could not read physical memory")
    scheme = subprocess.check_output(["powercfg", "/GETACTIVESCHEME"], timeout=5)
    guid = re.search(rb"[0-9a-fA-F-]{36}", scheme)[0].decode("ascii")
    return dict(cpu=cpu, arch=platform.machine(), logical_processors=os.cpu_count(), os=os_version,
                os_visible_memory_bytes=memory[1], ac_online={0: False, 1: True}.get(power.raw[0]),
                power_scheme=guid)


def versions(cxx, fftw):
    dll = ctypes.CDLL(str(fftw / "bin/libfftw3-3.dll"))
    symbol = ctypes.c_char.in_dll(dll, "fftw_version")
    return dict(rustc=command("rustc", "-Vv"), cargo=command("cargo", "-V"), python=platform.python_version(),
                clang=command(cxx, "--version").splitlines()[:3],
                fftw=ctypes.string_at(ctypes.addressof(symbol)).decode("ascii"),
                opencv=version("opencv-python-headless"), numpy=version("numpy"))


def record(fftw):
    require(sys.platform == "win32", "recording requires native Windows")
    env = {**os.environ, "RUSTFLAGS": "", "CARGO_ENCODED_RUSTFLAGS": "", "CARGO_BUILD_JOBS": "1",
           "CARGO_PROFILE_RELEASE_OPT_LEVEL": "3", "CARGO_PROFILE_RELEASE_LTO": "false",
           "CARGO_TARGET_DIR": str(TARGET)}
    os.environ["PATH"] = str(fftw / "bin") + os.pathsep + os.environ["PATH"]
    os.environ["OPENBLAS_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"
    cxx = os.environ.get("CXX", "clang++")
    cpp = [cxx, "-std=c++20", "-O3", "-DNDEBUG", "-Wall", "-Wextra", "-Werror", "-static"]
    cargo = ["--locked", "--offline", "--release", "--example"]
    for build in (["cargo", "build", *cargo, "flag_xor"],
                  ["cargo", "rustc", *cargo, "audio_stft", "--features", "fftw", "--", f"-Lnative={fftw / 'lib'}"],
                  [*cpp, "-shared", "cpp/image_convolution.cpp", "-o", "target/image-spatial.dll"],
                  [*cpp, f"-I{fftw / 'include'}", "cpp/radio_filter.cpp", str(fftw / "lib/libfftw3f.dll.a"),
                   "-o", "target/radio_filter.exe"]):
        subprocess.run(build, cwd=ROOT, env={**env, "PATH": os.environ["PATH"]}, check=True, timeout=90)

    sources = ("Cargo.toml", "Cargo.lock", "cpp/image_convolution.cpp", "cpp/matched.cpp", "cpp/radio_filter.cpp",
               "results/raw/python-input.u32le", "results/raw/python-output.u32le",
               "scripts/application_evidence.py", "scripts/audio_backend_study.py", "scripts/audio_limits.py",
               "scripts/audio_reference.py", "scripts/bounded_windows.py", "scripts/image_windows.py",
               "scripts/matched_cpp_rust.py", "scripts/windows_benchmark.py", "scripts/workload_study.py")
    rust_sources = [p.relative_to(ROOT).as_posix() for folder in ("src", "examples")
                    for p in ROOT.joinpath(folder).rglob("*.rs")]
    yield dict(suite="manifest", schema=1, start_utc=datetime.now(timezone.utc).isoformat(),
               commit=command("git", "rev-parse", "HEAD"), **system_info(),
               versions=versions(cxx, fftw), threads=1, fftw_planner="FFTW_ESTIMATE",
               cpp_flags=cpp[1:], rust_opt_level=3, rust_lto=False,
               wall_limit_s=60, sampled_working_set_stop_kib=LIMIT_KIB,
               source_sha256={s: sha(ROOT/s) for s in sorted((*sources, *rust_sources))})

    matched = run([sys.executable, "-B", "scripts/matched_cpp_rust.py"], 520,
                  {**env, "PATH": os.environ["PATH"]})
    checks = [line for line in matched.stderr.splitlines() if "exact checks passed" in line]
    peaks = [int(n) for n in re.findall(r"sampled_peak_kib=(\d+) exit=0", matched.stderr)]
    yield dict(suite="matched_checks", exact_checks=checks, sampled_peak_kib_per_worker=peaks)
    for row in csv.DictReader(io.StringIO(matched.stdout)):
        yield dict(suite="matched", **row)
    print("Finished matched WHT", file=sys.stderr, flush=True)

    for trial in range(TRIALS):
        yield dict(suite="flags", trial=trial, **worker(EXAMPLES / "flag_xor.exe", "--bench", trial))
    print("Finished flag workloads", file=sys.stderr, flush=True)

    def audio_worker(*args):
        result = worker(EXAMPLES / "audio_stft.exe", "--backend-study", *args)
        return result["samples"], result["sampled_peak_kib"]

    audio_manifest = dict(kind="manifest", schema=1, fixture_sha256={}, method_order_seed=14031)
    for row in collect(audio_manifest, audio_worker, AUDIO):
        yield dict(suite="audio", **row)

    fir = TARGET / "radio_filter.exe"
    yield dict(suite="fir_check", **worker(fir, "check"))
    for trial in range(5):
        for method in (FIR_METHODS[::-1] if trial % 2 else FIR_METHODS):
            result = worker(fir, method)
            sample, = result["samples"]
            yield dict(suite="fir", trial=trial, method=method, sampled_peak_kib=result["sampled_peak_kib"], **sample)
    print("Finished waveform-only FIR", file=sys.stderr, flush=True)

    image = [sys.executable, "-B", "scripts/image_windows.py"]
    for n, k in [(16, 5), *IMAGE_SIZES]:
        yield dict(suite="image_check", side=n, kernel=k, **worker(*image, "check", n, k))
    for trial in range(TRIALS):
        jobs = [(n, k, method) for n, k in IMAGE_SIZES for method in IMAGE]
        random.Random(18031 + trial).shuffle(jobs)
        for n, k, method in jobs:
            result = worker(*image, method, n, k)
            sample, = result["samples"]
            sample["sampled_peak_bytes"] = result["sampled_peak_kib"] * 1024
            yield dict(suite="image", trial=trial, side=n, kernel=k, method=method, samples=[sample])
        print(f"Finished image repetition {trial+1}/{TRIALS}", file=sys.stderr, flush=True)


def derive(raw):
    manifest, *rows = [json.loads(line) for line in raw.read_text(encoding="utf-8").splitlines()]
    require(manifest["suite"] == "manifest" and manifest["schema"] == 1, "Windows manifest")
    verify_sources(ROOT, manifest["commit"], manifest["source_sha256"])
    for row in rows:
        require(0 <= row.get("sampled_peak_kib", 0) < LIMIT_KIB, "worker exceeded sampled budget")

    def suite(name):
        return [r for r in rows if r["suite"] == name]

    checks, = suite("matched_checks")
    require(sorted(line.split()[0] for line in checks["exact_checks"]) == ["C++"] * 3 + ["Rust"] * 3 and
            len(checks["sampled_peak_kib_per_worker"]) == 6 and
            all(0 <= n < LIMIT_KIB for n in checks["sampled_peak_kib_per_worker"]),
            "incomplete matched exact checks")
    fir_check, = suite("fir_check")
    images = suite("image_check")
    sizes = [(16, 5), *IMAGE_SIZES]
    require([(r["side"], r["kernel"]) for r in images] == sizes, "image verification grid")
    for row in images:
        cases = ("seeded", "zero", "corner_impulse") if row["side"] == 16 else ("seeded",)
        require([(s["case"], s["method"]) for s in row["samples"]]
                == [(case, m) for case in cases for m in IMAGE[1:]], "image verification cases")
        for s in row["samples"]:
            require(s["pixels"] == row["side"]**2 and 0 <= s["relative_l2"] <= 3e-5 and
                    0 <= s["max_abs"] <= 3e-5 * max(1, s["reference_max_abs"]) and
                    (s["case"] != "zero" or s["max_abs"] == 0), "image oracle mismatch")
    return dict(raw_sha256=sha(raw), wht=matched_timings(suite("matched")), flags=flag_summary(suite("flags")),
                audio=audio_summary(suite("audio"), AUDIO),
                fir=fir_summary(dict(fir_check=fir_check, fir_trials=suite("fir"))),
                images=image_summary(suite("image"), IMAGE, "sampled_peak_bytes"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--run", action="store_true")
    action.add_argument("--check", action="store_true")
    parser.add_argument("--fftw", type=Path, help="FFTW UCRT64 prefix with bin, include and lib")
    args = parser.parse_args()
    if args.check:
        if args.fftw:
            parser.error("--fftw is used only with --run")
        expected = json.dumps(derive(ROOT / f"results/raw/{NAME}.jsonl"), indent=2) + "\n"
        require(expected == (ROOT / f"results/derived/{NAME}.json").read_text(encoding="utf-8"),
                "Windows summary differs from raw samples")
        print("Verified Windows WHT, flags, audio, FIR and image results.")
    else:
        if not args.fftw:
            parser.error("--run requires --fftw")
        dest = TARGET / NAME
        dest.mkdir(parents=True, exist_ok=True)
        raw = dest / f"{NAME}.jsonl"
        with raw.open("w", encoding="utf-8", newline="\n") as stream:
            for row in record(args.fftw.resolve()):
                stream.write(json.dumps(row, allow_nan=False, separators=(",", ":")) + "\n")
        (dest / f"{NAME}.json").write_text(json.dumps(derive(raw), indent=2) + "\n", encoding="utf-8", newline="\n")
        print(f"Saved raw samples and summary in {dest}")


if __name__ == "__main__":
    main()
