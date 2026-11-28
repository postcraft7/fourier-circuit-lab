"""Collect or audit whole-image and tiled hybrid FFT crossover measurements."""
import argparse
from collections import defaultdict
from datetime import datetime, timezone
import json
import math
import os
from pathlib import Path
import platform
import random
from statistics import median, quantiles
import struct
import subprocess
import sys

from source_evidence import verify_sources
from workload_study import ROOT, CLANG, command, require, sha, worker
from windows_benchmark import IMAGE as WINDOWS_CONTROLS
from windows_benchmark import system_info, versions, worker as windows_worker

METHODS = ("radix2", "newton8", "vdsp_real")
CONTROLS = ("spatial", "vimage", "vdsp2d")
WINDOWS_METHODS = ("radix2", "newton8", "fftw_real")
WIDTHS = (3, 5, 7, 9, 11, 13, 15, 19, 21, 23, 31, 47, 63)
SHAPES = ([(n, k) for n in (128, 512) for k in (7, 63)]
          + [(962, 63), (963, 63)] + [(1024, k) for k in WIDTHS])
TRIALS = 5
PAYLOAD_CAP = 16*1024**2
RUST = ["cargo","build","--locked","--offline","--release","--example","image_hybrid"]
EXE = "target/release/examples/image_hybrid"
NATIVE = "target/image_convolution"
SOURCES = ("Cargo.toml","Cargo.lock","cpp/image_convolution.cpp","examples/image_hybrid.rs",
           "examples/image_hybrid/rust_fft.rs","examples/image_hybrid/apple.rs",
           "examples/audio_stft/fft.rs","examples/audio_stft/newton.rs","scripts/image_hybrid_study.py",
           "scripts/bounded.py","scripts/workload_study.py")
WINDOWS_SOURCES = (*SOURCES, "examples/image_hybrid/fftw.rs", "examples/image_hybrid/windows.rs",
                   "scripts/bounded_windows.py", "scripts/image_windows.py", "scripts/windows_benchmark.py")
PHASES = ("pack","forward","product","inverse","crop")


SHARED_SOURCES = tuple(sorted(p.relative_to(ROOT).as_posix() for p in (ROOT/"src").rglob("*.rs"))) + (
    "examples/support/allocations.rs", "examples/support/rss.rs")


def protocol(manifest):
    name = manifest.get("platform", "macos")
    require(name in ("macos", "windows"), "unknown image benchmark platform")
    extra = SHARED_SOURCES if manifest.get("shared_kernels") else ()
    if name == "windows":
        return WINDOWS_METHODS, WINDOWS_CONTROLS, WINDOWS_SOURCES + extra
    return METHODS, CONTROLS, SOURCES + extra


def full(n,k):
    return 1 << (n+k-2).bit_length()


def sides(n,k):
    choices = {full(n,k), min(n,256)}
    if n == 1024:
        choices.update((128,512))
    return sorted(choices)


def control_side(method,n,k):
    return full(n,k) if method in ("vdsp2d", "opencv_dft") else 0


def jobs(n,k,methods,controls):
    return [(m,l) for l in sides(n,k) for m in methods] + [(m,control_side(m,n,k)) for m in controls]


def build_env():
    return {**os.environ, "CARGO_BUILD_JOBS":"1","CARGO_TARGET_DIR":str(ROOT/"target"),
            "RUSTFLAGS":"","CARGO_ENCODED_RUSTFLAGS":"","CARGO_PROFILE_RELEASE_OPT_LEVEL":"3",
            "CARGO_PROFILE_RELEASE_LTO":"false"}


def record():
    require(sys.platform == "darwin", "measurement requires macOS and Accelerate")
    for args in (RUST,CLANG):
        subprocess.run(args,cwd=ROOT,env=build_env(),check=True,timeout=60)
    manifest = {"kind":"manifest","schema":1,"shared_kernels":True,"commit":command("git","rev-parse","HEAD"),
             "started_utc":datetime.now(timezone.utc).isoformat(),"cpu":command("sysctl","-n","machdep.cpu.brand_string"),
             "arch":platform.machine(),"macos":command("sw_vers","-productVersion"),"os_build":command("sw_vers","-buildVersion"),
             "sdk":command("xcrun","--show-sdk-version"),"rustc":command("rustc","-Vv"),
             "cargo":command("cargo","-V"),"clang":command("clang++","--version").splitlines()[0],
             "python":platform.python_version(),"commands":[RUST,CLANG],"source_sha256":{s:sha(ROOT/s) for s in SOURCES + SHARED_SOURCES},
             "rustflags":"","release_opt_level":3,"lto":False,"threads":1,"veclib_maximum_threads":1,
             "trial_order_seed":24863,"process_repetitions":TRIALS,"measured_warm_applications":5,
             "wall_limit_per_worker_s":60,"sampled_rss_stop_mib":900,"example_payload_cap_bytes":PAYLOAD_CAP,
             "contract":"binary32 in-memory square plane, zero exterior, centered true linear convolution and same-size output",
             "fixture":"xorshift32(79); dyadic denominator 256, determinant-fixed asymmetric kernel",
             "reference":"integer spatial convolution, output in units of 1/65536; all pixels; separate C++ spatial checks",
             "gate":"finite, relative L2 <= 3e-5, max_abs <= 3e-5 * max(1,reference peak), exact zero for zero reference",
             "timing":"First from plan allocation through first output. Second application warms the plan; five following whole images timed. Input generation and caller I/O allocation excluded. Same resident input repeated. Rust also records elapsed cold batches after images 1,2,4,7 and one additional untimed-for-ranking phase profile.",
             "scope":"full and real overlap-save for all three new FFT backends; historical C++ controls rebuilt and remeasured in this session"}
    return collect(manifest, lambda *args: worker(EXE,*args), lambda *args: worker(NATIVE,*args))


def record_windows(fftw):
    os.environ["PATH"] = str(fftw/"bin") + os.pathsep + os.environ["PATH"]
    os.environ["OPENBLAS_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"
    cxx = os.environ.get("CXX", "clang++")
    flags = ["-std=c++20", "-O3", "-DNDEBUG", "-Wall", "-Wextra", "-Werror", "-static", "-shared"]
    cpp = [*flags, "cpp/image_convolution.cpp", "-o", "target/image-spatial.dll"]
    rust = ["cargo", "rustc", *RUST[2:], "--features", "fftw", "--"]
    for args in ([*rust, f"-Lnative={fftw/'lib'}"], [cxx, *cpp]):
        subprocess.run(args, cwd=ROOT, env=build_env(), check=True, timeout=90)
    manifest = dict(kind="manifest", schema=1, platform="windows", shared_kernels=True, commit=command("git","rev-parse","HEAD"),
                    started_utc=datetime.now(timezone.utc).isoformat(), **system_info(), versions=versions(cxx,fftw),
                    commands=[[*rust,"-Lnative=<FFTW>/lib"],["clang++",*cpp]],
                    source_sha256={s:sha(ROOT/s) for s in WINDOWS_SOURCES + SHARED_SOURCES},
                    rustflags="", release_opt_level=3, lto=False, threads=1, opencl=False, fftw_planner="FFTW_ESTIMATE",
                    trial_order_seed=24863, process_repetitions=TRIALS, measured_warm_applications=5,
                    wall_limit_per_worker_s=60, sampled_rss_stop_mib=900, example_payload_cap_bytes=PAYLOAD_CAP,
                    contract="binary32 in-memory square plane, zero exterior, centered true linear convolution and same-size output",
                    fixture="xorshift32(79); dyadic denominator 256, determinant-fixed asymmetric kernel",
                    reference="integer spatial convolution, output in units of 1/65536; all pixels; separate OpenCV vs C++ spatial checks",
                    timing="First from plan allocation through output, one warmup, five warm images; excludes input generation and caller I/O allocation. Rust records cold batches and a phase profile.",
                    scope="full and real overlap-save for three FFT backends; OpenCV and C++ controls via Python bindings")
    return collect(manifest, lambda *args: windows_worker(EXE+".exe",*args),
                   lambda *args: windows_worker(sys.executable,"-B","scripts/image_windows.py",*args))


def collect(manifest, image, control):
    methods,controls,_ = protocol(manifest)
    yield manifest
    for n,k in [(33,5), *SHAPES]:
        for l in ([16] if n == 33 else sides(n,k)):
            yield dict(kind="accuracy",side=n,kernel=k,fft_side=l,**image("check",n,k,l))
        if n!=33:
            yield dict(kind="cpp_accuracy",side=n,kernel=k,**control("check",n,k))
    yield dict(kind="crop",**image("preview"))
    print("All image pixels and boundary fixtures passed; starting timed jobs.",file=sys.stderr,flush=True)
    for trial in range(TRIALS):
        order=[(n,k,m,l) for n,k in SHAPES for m,l in jobs(n,k,methods,controls)]
        random.Random(24863+trial).shuffle(order)
        for n,k,m,l in order:
            job=control(m,n,k) if m in controls else image(m,n,k,l)
            sample,=job["samples"]
            yield dict(kind="timing",trial=trial,side=n,kernel=k,method=m,fft_side=l,
                       sampled_peak_kib=job["sampled_peak_kib"],**sample)
        print(f"Finished independent repetition {trial+1}/{TRIALS} ({len(order)} jobs).",file=sys.stderr,flush=True)


def validate(rows,methods,controls):
    data=defaultdict(list)
    for r in rows[1:]:
        require(0 <= r["sampled_peak_kib"] < 900*1024, "worker RSS budget")
        data[r["kind"]].append(r)
    require(set(data)=={"accuracy","cpp_accuracy","crop","timing"}, "record types")
    expected={(n,k,l) for n,k in SHAPES for l in sides(n,k)} | {(33,5,16)}
    sums,errors={},{}
    found=[]
    for r in data["accuracy"]:
        n,k,l=r["side"],r["kernel"],r["fft_side"]
        found.append((n,k,l))
        fixtures={"dense"} if n!=33 else {"dense","zero","corner_seam_impulses","checkerboard"}
        cases=r["samples"]
        require(len(cases)==len(fixtures)*len(methods) and {(c["fixture"],c["method"]) for c in cases}==
                {(f,m) for f in fixtures for m in methods}, "accuracy grid")
        for c in cases:
            require(c["nonfinite"]==0 and c["pixels"]==n*n and 0<=c["relative_l2"]<=3e-5 and
                    0<=c["max_abs"]<=3e-5*max(1,c["reference_peak"]), "pixel error limit")
            if c["fixture"]=="zero":
                require(c["max_abs"]==0 and c["reference_peak"]==0,"nonzero blank")
            if c["fixture"]=="dense":
                key=n,k
                require(c["reference_sum_units"]==sums.setdefault(key,c["reference_sum_units"]), "inconsistent oracle")
                errors[n,k,c["method"],l]=c["max_abs"]
    require(len(found)==len(expected) and set(found)==expected,"missing FFT check")
    require(sorted((r["side"],r["kernel"]) for r in data["cpp_accuracy"])==sorted(SHAPES), "C++ accuracy grid")
    for r in data["cpp_accuracy"]:
        n,k=r["side"],r["kernel"]
        require([s["method"] for s in r["samples"]]==list(controls[1:]), "control oracle methods")
        for c in r["samples"]:
            require(c["pixels"]==n*n and 0<=c["relative_l2"]<=3e-5 and 0<=c["max_abs"]<=3e-5, "C++ pixel error")
            errors[n,k,c["method"],control_side(c["method"],n,k)]=c["max_abs"]
        errors[n,k,"spatial",0]=0
    crop_run,=data["crop"]
    crop,=crop_run["samples"]
    require((crop["side"],crop["kernel"],crop["fft_side"],crop["crop_xy"],crop["crop_width"])==
            (128,63,128,[48,48],32),"preview geometry")
    areas=[crop[key] for key in ("input_u8","reference_units","hybrid_f32_bits")]
    require(all(len(a)==32**2 for a in areas) and all(0<=v<=255 for v in areas[0]),"preview length")
    for exact,bits in zip(areas[1],areas[2]):
        value,=struct.unpack("<f",struct.pack("<I",bits))
        require(abs(value-exact/65536)<=errors[128,63,"newton8",128],"preview pixel outside measured error")
    return data, sums, errors


def summary(rows):
    require(rows[0]["kind"]=="manifest" and rows[0]["schema"]==1,"manifest")
    methods,controls,_=protocol(rows[0])
    data,sums,errors=validate(rows,methods,controls)
    groups=defaultdict(list)
    for r in data["timing"]:
        groups[r["side"],r["kernel"],r["method"],r["fft_side"]].append(r)
    expected={(n,k,m,l) for n,k in SHAPES for m,l in jobs(n,k,methods,controls)}
    require(set(groups)==expected,"timing matrix")
    measured=[]
    for (n,k,m,l),group in sorted(groups.items()):
        group.sort(key=lambda r:r["trial"])
        require([r["trial"] for r in group]==list(range(TRIALS)),"missing repetition")
        io=4*(2*n*n+k*k)
        explicit=group[0]["explicit_bytes"]
        if m in methods:
            row_storage={"radix2":28*l,"newton8":28*l+320,"vdsp_real":0,"fftw_real":16*l}
            modeled=io+8*l*l+row_storage[m]
            require(explicit==modeled,"numerical storage model differs")
        for r in group:
            require(0<r["plan_ns"]<r["first_total_ns"] and len(r["reuse_ns"])==5 and min(r["reuse_ns"])>0,
                    "invalid timings")
            require(r["explicit_bytes"]==explicit and 0<r["process_max_rss_bytes"]<2**30,"storage or RSS")
            exact=sums[n,k]/65536
            rounding=abs(exact)*5.1e-6+1e-9 if m in CONTROLS else 1e-9
            require(abs(r["checksum"]-exact)<=errors[n,k,m,l]*n*n+rounding,"timed output checksum")
            if m in methods:
                prefix=r["first_batch_ns"]
                require(len(prefix)==4 and prefix[0]==r["first_total_ns"] and all(b>a for a,b in zip(prefix,prefix[1:])),
                        "cold batch timing")
                require(set(r["profile_ns"])==set(PHASES) and min(r["profile_ns"].values())>0,"phase profile")
        samples=[t for r in group for t in r["reuse_ns"]]
        proc=[median(r["reuse_ns"]) for r in group]
        q1,_,q3=quantiles(samples,n=4,method="inclusive")
        count=math.ceil(n/(l-k+1))**2 if l else None
        result=dict(side=n,kernel=k,method=m,fft_side=l,tiles=count,io_bytes=io,explicit_bytes=explicit,
                    rss_peak_bytes=max(r["process_max_rss_bytes"] for r in group),
                    setup_ns=median(r["plan_ns"] for r in group),first_ns=median(r["first_total_ns"] for r in group),
                    reuse_ns=median(samples),reuse_q1_ns=q1,reuse_q3_ns=q3,process_median_ns=proc,
                    max_abs=errors[n,k,m,l])
        if m in methods:
            result["first_batch_ns"]=[median(r["first_batch_ns"][i] for r in group) for i in range(4)]
            result["phase_median_ns"]={p:median(r["profile_ns"][p] for r in group) for p in PHASES}
            result["forward_fraction"]=median(r["profile_ns"]["forward"]/sum(r["profile_ns"].values()) for r in group)
        measured.append(result)
    choices=[]
    for n,k in SHAPES:
        case=[r for r in measured if (r["side"],r["kernel"])==(n,k)]
        def best(pool,field):
            r=min(pool,key=lambda s:s[field])
            return dict(method=r["method"],fft_side=r["fft_side"],ns=r[field],explicit_bytes=r["explicit_bytes"])
        conventional=[r for r in case if r["method"]!="newton8"]
        hybrid=[r for r in case if r["method"]=="newton8"]
        choices.append(dict(side=n,kernel=k,best_first=best(case,"first_ns"),best_reuse=best(case,"reuse_ns"),
                            best_under_cap=best([r for r in case if r["explicit_bytes"]<=PAYLOAD_CAP],"reuse_ns"),
                            best_hybrid=best(hybrid,"reuse_ns"),best_conventional=best(conventional,"reuse_ns")))
    return {"timing_groups":len(measured),"accuracy_shape_tiles":len(data["accuracy"]),
            "measured_processes":len(data["timing"]),"warm_frames":5*len(data["timing"]),
            "payload_cap_bytes":PAYLOAD_CAP,"choices":choices,"measurements":measured}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    mode=parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--run",action="store_true")
    mode.add_argument("--check",action="store_true")
    parser.add_argument("--fftw", type=Path, help="FFTW UCRT64 prefix with bin and lib (Windows run)")
    args=parser.parse_args()
    if args.check:
        if args.fftw:
            parser.error("--fftw is used only with --run on Windows")
        for platform_name, name in (("macos", "image-hybrid"), ("windows", "image-hybrid-windows")):
            raw=ROOT/f"results/raw/{name}.jsonl"
            rows=[json.loads(line) for line in raw.read_text(encoding="utf-8").splitlines()]
            manifest = rows[0]
            require(manifest.get("platform", "macos") == platform_name, "incorrect image benchmark platform")
            _,_,source_files = protocol(manifest)
            require(set(manifest["source_sha256"]) == set(source_files), "recorded source list differs")
            verify_sources(ROOT, manifest["commit"], manifest["source_sha256"])
            derived=summary(rows)
            require(json.loads((ROOT/f"results/derived/{name}.json").read_text(encoding="utf-8"))==
                    {"raw_sha256":sha(raw), **derived},"derived image evidence differs")
            print(f"Verified {derived['timing_groups']} {platform_name} image groups and {derived['warm_frames']} timed warm images.")
    else:
        windows = sys.platform == "win32"
        if windows != bool(args.fftw):
            parser.error("--run requires --fftw on Windows and uses Accelerate on macOS")
        name = "image-hybrid-windows" if windows else "image-hybrid"
        dest=ROOT/("target/image-study-windows" if windows else "target/image-study")
        dest.mkdir(parents=True,exist_ok=True)
        records = record_windows(args.fftw.resolve()) if windows else record()
        raw=dest/f"{name}.jsonl"
        with raw.open("w", encoding="utf-8", newline="\n", buffering=1) as output:
            for row in records:
                output.write(json.dumps(row,separators=(",",":"),allow_nan=False)+"\n")
        rows=[json.loads(line) for line in raw.read_text(encoding="utf-8").splitlines()]
        derived=summary(rows)
        rendered = json.dumps({"raw_sha256":sha(raw),**derived},indent=2)+"\n"
        (dest/f"{name}.json").write_text(rendered, encoding="utf-8", newline="\n")
        print(f"Saved raw image records and derived comparisons in {dest}")


if __name__=="__main__":
    main()
