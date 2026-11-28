"""Measure the Phase 5 single-core grid or audit its saved samples (Python stdlib)."""
import argparse
from collections import defaultdict
from datetime import datetime, timezone
from hashlib import sha256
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

from audio_backend_study import TOL, check_accuracy
from audio_reference import write_fixture
from source_evidence import verify_sources

ROOT = Path(__file__).resolve().parents[1]
PROFILES = {"release": "", "native": "-C target-cpu=native"}
ALGS = ("radix2", "newton8")
VARIANTS = ("v0", "v1", "v2", "v3", "v4")
TRIALS = 3
SEED = 51024
GIB = 1024**3


def require(ok, message):
    if not ok:
        raise ValueError(message)


def grid(system):
    native = "vdsp" if system == "macos" else "fftw"
    jobs, checks = [], []
    for bits in ("32", "64"):
        jobs.append(("toeplitz", bits))
        for n in ("8", "256", "1024", "2048"):
            for v in VARIANTS:
                for alg in ALGS:
                    jobs.append(("fft", bits, n, v, alg, "aos"))
                    if n == "8" and v in ("v3", "v4"):
                        jobs.append(("fft", bits, n, v, alg, "packed"))
        methods = (*ALGS, *(prefix + alg for prefix in ("p5-", "p5-batch-") for alg in ALGS), native)
        for method in methods:
            for n in ("256", "1024", "2048"):
                checks.append(("audio", method, bits, n))
            for ch in ("1", "8", "32"):
                jobs.append(("audio", method, bits, "2048", ch))
    for v in ("v0", "v1", "v4"):
        for alg in ("classical", "contracted"):
            jobs.append(("wht", v, alg))
    controls = ["rustfft", "realfft", "fftw"]
    if system == "macos":
        controls.append("vdsp")
    image_methods = [v + "-" + a for v in (*VARIANTS, "v4plain", "v4cols") for a in ALGS] + controls
    for m in image_methods:
        checks.append(("image", m, "33", "5", "16"))
        for tile in ("256", "2048"):
            if tile == "2048" and m not in [*(v + "-" + a for v in ("v0", "v4") for a in ALGS), *controls]:
                continue
            args = ("image", m, "1024", "63", tile)
            jobs.append(args)
            checks.append(args)
    return jobs, checks


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def sources():
    roots = ["Cargo.toml", "Cargo.lock", "src", "examples/audio_stft", "examples/audio_stft.rs",
             "examples/image_hybrid", "examples/image_hybrid.rs", "examples/support", "examples/phase5.rs",
             "benchmarks/fft-libraries", "scripts/phase5_study.py", "scripts/audio_reference.py",
             "scripts/audio_backend_study.py", "scripts/bounded.py", "scripts/bounded_windows.py",
             "scripts/phase5_assembly.py", "tests/phase5.rs", "results/raw/python-input.u32le", "results/raw/python-output.u32le"]
    names = subprocess.check_output(["git", "ls-files", "--", *roots], cwd=ROOT, text=True).splitlines()
    return {name: sha(ROOT/name) for name in names}


def cmd(*args):
    return subprocess.check_output(args, cwd=ROOT, text=True).strip()


def native_lib(fftw):
    root = fftw.resolve()
    return root/"lib" if (root/"lib").is_dir() else root


def build(out, profile, system, fftw):
    dst = out/("build-" + profile)
    env = os.environ.copy()
    env.pop("CARGO_ENCODED_RUSTFLAGS", None)
    env.update(RUSTFLAGS=PROFILES[profile], CARGO_TARGET_DIR=str(dst), CARGO_BUILD_JOBS="1",
               CARGO_PROFILE_RELEASE_OPT_LEVEL="3", CARGO_PROFILE_RELEASE_LTO="false")
    common = ["--release", "--locked", "--offline"]
    lib = native_lib(fftw)
    link = ["-Lnative=" + str(lib)]
    if system == "macos":
        link += ["-C", "link-arg=-Wl,-rpath," + str(lib)]
        root_cmd = ["cargo", "build", *common, "--example", "phase5", "--example", "image_hybrid", "--example", "audio_stft"]
        subprocess.run(root_cmd, cwd=ROOT, env=env, timeout=60, check=True)
    else:
        for ex in ("phase5", "audio_stft", "image_hybrid"):
            subprocess.run(["cargo", "rustc", *common, "--features", "fftw", "--example", ex, "--", *link],
                           cwd=ROOT, env=env, timeout=60, check=True)
    external = ["cargo", "rustc", *common, "--manifest-path", "benchmarks/fft-libraries/Cargo.toml"]
    if system == "macos":
        external += ["--features", "fftw", "--", *link]
    subprocess.run(external, cwd=ROOT, env=env, check=True, timeout=60)
    return dst/"release"


def bounded(binary, args, env, system):
    wrapper = "bounded.py" if system == "macos" else "bounded_windows.py"
    p = subprocess.run([sys.executable, "-B", ROOT/"scripts"/wrapper, "--seconds", "60", "--", binary, *args],
                       cwd=ROOT, env=env, capture_output=True, text=True, timeout=69)
    require(p.returncode == 0, f"{binary.name} {args}: {p.stderr[-2000:]}")
    peak = re.search(r"sampled_peak_kib=(\d+) exit=0", p.stderr)
    require(peak, "missing watchdog status")
    return [json.loads(x) for x in p.stdout.splitlines()], int(peak[1])


def run_job(exes, system, env, fixture_dir, job, check):
    kind, *a = job
    suffix = ".exe" if system == "windows" else ""
    def example(name):
        return exes/"examples"/(name + suffix)
    action = "check" if check else "bench"
    if kind == "image":
        method, *shape = a
        if method in ("rustfft", "realfft") or (method == "fftw" and system == "macos"):
            return bounded(exes/("phase5-fft-libraries" + suffix), [action, *a], env, system)
        return bounded(example("image_hybrid"), [f"p5-{action}-{method}", *shape], env, system)
    if kind == "audio":
        method, bits, n, *channel = a
        arg = fixture_dir/f"audio-{bits}-{n}.bin" if check else channel[0]
        return bounded(example("audio_stft"), ["--backend-study", action, method, bits, n, str(arg)], env, system)
    return bounded(example("phase5"), job, env, system)


def valid_check(job, data):
    if job[0] == "audio":
        require(check_accuracy(data, int(job[2])), f"audio precision failure {job}")
        return
    _, method, n, _, _ = job
    expect = {"dense", "zero", "impulses", "checkerboard"} if n == "33" else {"dense"}
    require(len(data) == len(expect) and {r["case"] for r in data} == expect, f"image fixture {job}")
    for r in data:
        require(r["method"] == method and r["pixels"] == int(n)**2 and
                r["relative_l2"] <= 3e-5 and r["max_abs"] <= 3e-5*max(1, r["reference_peak"]),
                f"image precision failure {job}")


def collect(out, fftw):
    system = {"darwin":"macos", "win32":"windows"}.get(sys.platform)
    require(system is not None, "record on macOS or Windows; --check is portable")
    out = out.resolve()
    out.mkdir(exist_ok=True, parents=True)
    raw = out/"phase5-study.jsonl"
    require(not raw.exists(), f"use a fresh --out directory to preserve {raw.name}")
    source = sources()
    commit = cmd("git", "rev-parse", "HEAD")
    # Use only committed measurement inputs, so the hash identifies an executable study.
    for name, digest in source.items():
        saved = subprocess.check_output(["git","show",commit + ":" + name],cwd=ROOT)
        require(sha256(saved).hexdigest() == digest, f"commit measurement source first: {name}")
    bins = {p:build(out,p,system,fftw) for p in PROFILES}
    fixtures = out/"fixtures"
    fixtures.mkdir(exist_ok=True)
    for bits in (32,64):
        for n in (256,1024,2048):
            write_fixture(fixtures/f"audio-{bits}-{n}.bin", n, bits)
    env = {**os.environ, "VECLIB_MAXIMUM_THREADS":"1", "OMP_NUM_THREADS":"1", "OPENBLAS_NUM_THREADS":"1"}
    if system == "windows":
        env["PATH"] = str(native_lib(fftw).parent/"bin") + os.pathsep + env["PATH"]
    lib_files = (sorted(native_lib(fftw).glob("*.dylib")) if system == "macos" else
                 sorted((native_lib(fftw).parent/"bin").glob("*fftw*.dll")))
    manifest = dict(kind="manifest", schema=1, commit=commit, platform=system, machine=platform.machine(),
                    os=platform.mac_ver()[0] if system == "macos" else platform.version(),
                    cpu=cmd("sysctl","-n","machdep.cpu.brand_string") if system == "macos" else platform.processor(),
                    sdk=cmd("xcrun","--show-sdk-version") if system == "macos" else None,
                    rustc=cmd("rustc","-Vv"), python=platform.python_version(),
                    threads=1, profiles=PROFILES, trials=TRIALS, seed=SEED, wall_limit_s=60,
                    watchdog_kib=900*1024, sources=source, fftw_libraries={p.name:sha(p) for p in lib_files if "fftw" in p.name},
                    start_utc=datetime.now(timezone.utc).isoformat())
    def emit(f, record):
        f.write(json.dumps(record,separators=(",",":"),allow_nan=False) + "\n")
        f.flush()
    jobs, checks = grid(system)
    with raw.open("x", encoding="utf8") as f:
        emit(f,manifest)
        for profile in PROFILES:
            for job in checks:
                data, peak = run_job(bins[profile],system,env,fixtures,job,True)
                valid_check(job,data)
                emit(f,dict(kind="accuracy",profile=profile,job=job,data=data,peak_kib=peak))
            print(f"validated {len(checks)} workload/oracle pairs for {profile}",flush=True)
        for trial in range(TRIALS):
            order=[(p,j) for p in PROFILES for j in jobs]
            random.Random(SEED+trial).shuffle(order)
            for profile, job in order:
                data, peak = run_job(bins[profile],system,env,fixtures,job,False)
                require(len(data)==1,"timer must emit one record")
                emit(f,dict(kind="measurement",profile=profile,job=job,trial=trial,data=data[0],peak_kib=peak))
            print(f"completed independent process round {trial+1}/{TRIALS}",flush=True)
    (out/"phase5-study.json").write_text(formatted(summarize(raw)), encoding="utf8")


def percentile(values, q):
    return sorted(values)[math.ceil(len(values)*q)-1]


def formatted(data):
    return json.dumps(data,indent=1,sort_keys=True,allow_nan=False)+"\n"


def summarize(raw):
    rows = [json.loads(s) for s in raw.read_text(encoding="utf8").splitlines()]
    manifest = rows.pop(0)
    require(manifest["kind"]=="manifest" and manifest["schema"]==1 and manifest["trials"]==TRIALS
            and manifest["profiles"]==PROFILES and manifest["threads"]==1 and manifest["seed"]==SEED, "invalid manifest")
    require("src/kernels/engine.rs" in manifest["sources"] and "benchmarks/fft-libraries/Cargo.lock" in manifest["sources"],
            "missing kernel or comparator source")
    verify_sources(ROOT,manifest["commit"],manifest["sources"])
    jobs, checks = grid(manifest["platform"])
    accuracy, timed = {}, defaultdict(dict)
    for row in rows:
        key = (row["profile"],tuple(row["job"]))
        require(0<=row["peak_kib"]<900*1024, "invalid RSS watchdog")
        if row["kind"]=="accuracy":
            require(key not in accuracy,"duplicate precision record")
            valid_check(key[1],row["data"])
            accuracy[key]=row["data"]
        else:
            k=row["trial"]
            require(row["kind"]=="measurement" and k not in timed[key],"duplicate or unknown timing")
            timed[key][k]=row["data"]
    require(set(accuracy)=={(p,j) for p in PROFILES for j in checks},"incomplete accuracy grid")
    require(set(timed)=={(p,j) for p in PROFILES for j in jobs},"incomplete timing grid")
    summary = {}
    for (profile,job),by_trial in sorted(timed.items()):
        require(set(by_trial)==set(range(TRIALS)),"missing independent repetitions")
        ds=[by_trial[k] for k in range(TRIALS)]
        kind=job[0]
        dest=summary.setdefault(profile,{})
        key=" ".join(job)
        if kind=="toeplitz":
            require(all(len(d["stages_ns"])==101 for d in ds),"Toeplitz stage count")
            dest[key]={"stage_ns_per_leaf":[median(x[i]/d["rows"] for d in ds for x in d["stages_ns"]) for i in range(3)]}
            continue
        times=[d["blocks_ns" if kind=="audio" else "samples_ns"] for d in ds]
        expected=512 if kind=="audio" else 101
        require(all(len(a)==expected and all(isinstance(t,int) and t>0 for t in a) for a in times),"sample count or sign")
        require(all(d["alloc_calls"]==0 and 0<d["rss_bytes"]<GIB for d in ds),"allocation or RSS limit")
        unit=ds[0]["rows"] if kind=="fft" else 1
        samples=[w/unit for a in times for w in a]
        result=dict(median_ns=median(samples),p99_ns=percentile(samples,.99),maximum_ns=max(samples),
                    process_medians_ns=[median(a)/unit for a in times],samples=len(samples),
                    max_rss_bytes=max(d["rss_bytes"] for d in ds),alloc_calls=0)
        if kind=="audio":
            result.update(deadline_misses=sum(t>1e9*int(job[3])/4/48000 for t in samples),
                          setup_ns=median(d["stream_prepare_ns"] for d in ds),
                          forward_ns=median(t/d["transform_batch"] for d in ds for t in d["forward_batches_ns"]),
                          inverse_ns=median(t/d["transform_batch"] for d in ds for t in d["inverse_batches_ns"]),
                          plan_bytes=ds[0]["stream_plan_bytes"],work_bytes=ds[0]["stream_fft_work_bytes"],
                          stream_io_bytes=ds[0]["stream_and_io_bytes"])
        else:
            result["setup_ns"]=median(d["setup_ns"] for d in ds)
        if kind=="fft":
            result.update(max_rel_l2=max(d["rel_l2"] for d in ds),backend=ds[0]["backend"],lanes=ds[0]["lanes"],
                          plan_bytes=ds[0]["plan_bytes"],layout_bytes=ds[0]["layout_bytes"])
            require(result["max_rel_l2"]<=TOL[int(job[1])],"FFT error")
            if job[-1]=="packed":
                for field in ("pack_ns","kernel_ns","unpack_ns"):
                    result[field]=median(x/unit for d in ds for x in d[field])
        if kind=="image":
            ref=next(r for r in accuracy[(profile,job)] if r["case"]=="dense")
            require(all(abs(d["sum"]-ref["reference_sum_units"]/65536)<=ref["pixels"]*ref["max_abs"]+1e-8 for d in ds),
                    "timed image disagrees with exact reference")
            result.update(first_ns=median(d["first_ns"] for d in ds),heap_bytes=ds[0]["heap_payload_bytes"],
                          phase_ns=[median(d["phase_ns"][i] for d in ds) for i in range(5)],rel_l2=ref["relative_l2"])
        if kind=="wht":
            require(all(d["words"]==512*256 for d in ds),"WHT fixture length")
            result["work_plan_bytes"]=ds[0]["work_plan_bytes"]
        dest[key]=result
    return dict(commit=manifest["commit"],platform=manifest["platform"],raw_sha256=sha(raw),results=summary)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    mode=ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--run",action="store_true")
    mode.add_argument("--check",action="store_true")
    ap.add_argument("--fftw",type=Path,help="FFTW prefix or library directory (required for --run)")
    ap.add_argument("--out",type=Path,default=ROOT/"target/phase5/study")
    args=ap.parse_args()
    if args.run:
        if not args.fftw:
            ap.error("--run needs --fftw")
        collect(args.out,args.fftw)
    else:
        summary=summarize(ROOT/"results/raw/phase5-study.jsonl")
        expected=ROOT/"results/derived/phase5-study.json"
        require(expected.read_text(encoding="utf8")==formatted(summary),"summary differs")
        print(f"Verified Phase 5 precision, memory and {sum(map(len,summary['results'].values()))} timing configurations.")

if __name__=="__main__":
    main()
