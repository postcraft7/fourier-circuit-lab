"""Alternate two release builds on identical FFT, audio, image and WHT workloads."""
import argparse
import csv
from hashlib import sha256
from io import StringIO
import json
from pathlib import Path
import platform
import subprocess

from audio_reference import write_fixture
from phase5_coverage import jobs as image_checks
from phase5_study import valid_check

ROOT = Path(__file__).resolve().parents[1]


def run(binary, *args):
    return subprocess.check_output([binary, *args], cwd=ROOT, text=True, timeout=120)


def check(examples, fixtures, out):
    fixtures.mkdir(parents=True, exist_ok=True)
    with out.open("w") as f:
        def check_job(job, binary, args, **info):
            data = [json.loads(line) for line in run(binary, *args).splitlines()]
            valid_check(job, data)
            print(json.dumps(dict(job=job, data=data, **info), separators=(",", ":")), file=f)
        for bits in (32, 64):
            for n in (256, 1024, 2048):
                fixture = fixtures / f"audio-{bits}-{n}.bin"
                if not fixture.exists():
                    write_fixture(fixture, n, bits)
                for method in ("p5-radix2", "p5-newton8"):
                    job = ["audio", method, str(bits), str(n)]
                    check_job(job, examples / "audio_stft", ["--backend-study", "check", *job[1:], fixture],
                              fixture_sha256=sha256(fixture.read_bytes()).hexdigest())
        for job in image_checks():
            _, method, *shape = job
            check_job(job, examples / "image_hybrid", ["p5-check-" + method, *shape])


def latency(examples, out):
    # Individual short calls are especially sensitive to scheduling. Repeat the
    # same binaries in fresh processes, rotating methods and baseline order.
    jobs = [("audio_stft", ["--backend-study", "bench", method, "64", "2048", "1"], "blocks_ns")
            for method in ("p5-radix2", "p5-newton8", "vdsp")]
    jobs.extend(("phase5", ["wht", "v4", method], "samples_ns") for method in ("classical", "contracted"))
    with out.open("w") as f:
        binaries = {f"{b}/{name}": sha256((folder/name).read_bytes()).hexdigest()
                    for b, folder in examples.items() for name in ("audio_stft", "phase5")}
        print(json.dumps(dict(trials=16, runner_commit=run("git", "rev-parse", "HEAD").strip(),
                              sha256=binaries)), file=f)
        for trial in range(16):
            for position in range(len(jobs)):
                i = (trial + position) % len(jobs)
                name, args, field = jobs[i]
                order = ("main", "optimized") if (trial+i) % 2 == 0 else ("optimized", "main")
                for build in order:
                    d = json.loads(run(examples[build]/name, *args))
                    assert d["alloc_calls"] == 0
                    print(json.dumps(dict(trial=trial, position=position, build=build, args=args,
                                          samples_ns=d[field]), separators=(",", ":")), file=f)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("baseline", "candidate", "baseline-forward", "candidate-forward", "libraries", "out"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--fixtures", type=Path, default=ROOT / "target/fft-dataflow-fixtures")
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    examples = {"main": a.baseline.resolve(), "optimized": a.candidate.resolve()}
    forward = {"main": a.baseline_forward.resolve(), "optimized": a.candidate_forward.resolve()}
    libraries = a.libraries.resolve()
    paths = {f"{b}/{name}": folder / name for b, folder in examples.items()
             for name in ("audio_stft", "image_hybrid", "phase5")}
    paths.update({f"{b}/real_forward": path for b, path in forward.items()})
    paths["realfft/image"] = libraries
    jobs = [("forward", [])]
    for channels in ("1", "32"):
        methods = ["p5-radix2", "p5-newton8", "vdsp"]
        if channels != "1":
            methods += ["p5-batch-radix2", "p5-batch-newton8"]
        jobs.extend(("audio", [m, "64", "2048", channels]) for m in methods)
    jobs.extend(("image", [m, "1024", "63", "256"])
                for m in ("v4-radix2", "v4-newton8", "vdsp", "realfft"))
    jobs.extend(("wht", ["v4", m]) for m in ("classical", "contracted"))
    jobs.extend(("leaf", ["64", "8", "v4", m, "aos"]) for m in ("radix2", "newton8"))
    with (a.out / "fft-dataflow-forward.csv").open("w", newline="") as f, \
         (a.out / "fft-dataflow-apps.jsonl").open("w") as g:
        writer = csv.writer(f, lineterminator="\n")
        columns = ["n", "method", "round", "reps", "elapsed_ns", "relative_l2", "max_abs_error"]
        writer.writerow(["trial", "build", *columns])
        def record(row):
            print(json.dumps(row, separators=(",", ":")), file=g, flush=True)
        record(dict(platform=platform.platform(), rustc=run("rustc", "-Vv").strip(),
                    trials=4, baseline="65363b761d5baca5f10ccf53cce8d61e95fed92d",
                    runner_commit=run("git", "rev-parse", "HEAD").strip(),
                    sha256={name: sha256(path.read_bytes()).hexdigest() for name, path in paths.items()}))
        for trial in range(4):
            for position in range(len(jobs)):
                index = (trial + position) % len(jobs)
                kind, args = jobs[index]
                builds = ("main", "optimized") if (trial + index) % 2 == 0 else ("optimized", "main")
                if kind == "image" and args[0] in ("realfft", "vdsp"):
                    builds = ("optimized",)
                for build in builds:
                    folder = examples[build]
                    if kind == "forward":
                        rows = list(csv.DictReader(StringIO(run(forward[build]))))
                        assert len(rows) == 3 * 6 * 24
                        for row in rows:
                            writer.writerow([trial, build, *(row[k] for k in columns)])
                        f.flush()
                        continue
                    if kind == "audio":
                        output = run(folder/"audio_stft", "--backend-study", "bench", *args)
                    elif kind == "image" and args[0] == "realfft":
                        output = run(libraries, "bench", *args)
                    elif kind == "image":
                        output = run(folder/"image_hybrid", "p5-bench-"+args[0], *args[1:])
                    elif kind == "leaf":
                        output = run(folder/"phase5", "fft", *args)
                    else:
                        output = run(folder/"phase5", "wht", *args)
                    data = json.loads(output)
                    assert data["alloc_calls"] == 0
                    record(dict(trial=trial, position=position, build=build, workload=kind, args=args, data=data))
    check(examples["optimized"], a.fixtures.resolve(), a.out / "fft-dataflow-accuracy.jsonl")
    latency(examples, a.out / "fft-dataflow-latency.jsonl")


if __name__ == "__main__":
    main()
