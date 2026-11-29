"""Record M4 instruction/cycle counters and instrument the original PR's forward FFT stages."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import platform
import shutil
from statistics import median
import subprocess
import tarfile
import tempfile

ROOT = Path(__file__).resolve().parents[1]
PR = "a34109c07c72fe3566ff526fc73619aa6abdd112"
NS = (120, 480, 1008)
CPUS = ("auto", "scalar")


def command(args, cwd=ROOT):
    return subprocess.check_output(args, cwd=cwd, text=True).strip()


def build(name, cwd):
    lines = command(["cargo", "build", "--release", "--offline", "--locked", "--features",
                     "upstream-experiments", "--example", name, "--message-format=json-render-diagnostics"], cwd)
    binary, = [Path(d["executable"]) for d in map(json.loads, lines.splitlines()) if d.get("executable")]
    return binary


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def insert(path, before, after):
    s = path.read_text()
    if s.count(before) != 1:
        raise ValueError(f"changed profiling anchor in {path.name}: {before}")
    path.write_text(s.replace(before, after))


def probe(dst):
    tree = subprocess.check_output(["git", "archive", PR, "Cargo.toml", "Cargo.lock", "src", "examples"], cwd=ROOT)
    with tarfile.open(fileobj=io.BytesIO(tree)) as archive:
        archive.extractall(dst, filter="data")
    kern = dst/"src/kernels"
    shutil.copyfile(ROOT/"benchmarks/upstream-profile/timer.rs", kern/"stage_probe.rs")
    shutil.copyfile(ROOT/"benchmarks/upstream-profile/main.rs", dst/"examples/upstream_stage_probe.rs")
    with (kern/"mod.rs").open("a") as f:
        print("\npub mod stage_probe;", file=f)
    # Instrument the original production operations. Nested mixed stages are part of the
    # outer gather/children interval; do not time or double-count them independently.
    length = kern/"length.rs"
    mark = "super::stage_probe::stamp"
    insert(length, "                match p.radix {",
           "                let start = super::stage_probe::outer(out.len());\n                match p.radix {")
    insert(length, "                p.merge::<INVERSE>(out);",
           f"                let next = start.map(|t| {mark}(0,t));\n                p.merge::<INVERSE>(out);\n"
           f"                if let Some(t) = next {{ {mark}(1,t); }}")
    crt = kern/"coprime_experiment.rs"
    anchors = [
        ("        for (z, &j) in self.work.iter_mut().zip(&self.input_index) {", "        let t = std::time::Instant::now();"),
        ("        self.rows.transform(&mut self.work, INVERSE);", f"        let t = {mark}(0,t);"),
        ("        if self.layout == CoprimeLayout::Batched {", f"        let t = {mark}(1,t);"),
        ("            // This call preserves the existing batch-SIMD path for short factors.\n"
         "            self.columns.transform(&mut self.column, INVERSE);", f"            let t = {mark}(2,t);"),
        ("            for (&z, &k) in self.column.iter().zip(&self.output_index) {", f"            let t = {mark}(3,t);"),
        ("            return;", f"            {mark}(4,t);"),
    ]
    for before, addition in anchors:
        insert(crt, before, addition + "\n" + before)
    return build("upstream_stage_probe", dst)


def counter_cases():
    return [(n, f"upstream-{kind}-{cpu}") for n in NS for cpu in CPUS
            for kind in (("current", "gt") if n == 1008 else
                         ("current", "gt", "generated16", "cosine12", "winograd10"))]


def validate(data):
    cases = counter_cases()
    expected = {(trial,n,m) for trial in range(4) for n,m in cases}
    for r in data["counters"]:
        expected.remove((r["trial"], r["n"], r["method"]))
        if (r["reps"] != 32768 or min(r[k] for k in ("cycles","instructions","elapsed_ns")) <= 0
            or any(r["probe_" + k] >= r[k] for k in ("instructions","cycles"))):
            raise ValueError("invalid counter record")
    if expected:
        raise ValueError("missing counter records")
    expected = {(trial,n,cpu,kind) for trial in range(4) for n in NS for cpu in CPUS for kind in ("gt","current")}
    for r in data["stages"]:
        expected.remove((r["trial"],r["n"],r["cpu"],r["method"]))
        used = 5 if r["method"] == "gt" else 2
        if (r["reps"] != 4096 or r["checked_bins"] != r["n"] or
            any(len(r[k]) != 5 or min(r[k][:used]) <= 0 or any(r[k][used:])
                for k in ("stage_ns","empty_stage_ns"))):
            raise ValueError("invalid stage record")
    if expected:
        raise ValueError("missing stage records")


def summary(data):
    groups = {}
    for n, m in counter_cases():
        records = [r for r in data["counters"] if (r["n"],r["method"]) == (n,m)]
        groups[f"{n}/{m}"] = {k: median(r[k]/r["reps"] for r in records) for k in ("instructions","cycles","elapsed_ns")}
    stages = {}
    for n in NS:
        for cpu in CPUS:
            for m in ("gt","current"):
                records = [r for r in data["stages"] if (r["n"],r["cpu"],r["method"]) == (n,cpu,m)]
                stages[f"{n}/{m}/{cpu}"] = {k:[median(r[k][i]/r["reps"] for r in records)
                    for i in range(5 if m == "gt" else 2)] for k in ("stage_ns","empty_stage_ns")}
    return {"counters_per_call":groups, "stages_per_call":stages}


def sources():
    paths = set((ROOT/"src").rglob("*.rs"))
    paths.update(ROOT / name for name in ("Cargo.toml","Cargo.lock","examples/fft_counters.rs",
                 "examples/audio_stft/accelerate.rs","benchmarks/upstream-profile/timer.rs",
                 "benchmarks/upstream-profile/main.rs","scripts/upstream_diagnosis.py"))
    return {p.relative_to(ROOT).as_posix():sha(p) for p in sorted(paths)}


def record(path):
    if path.exists():
        raise FileExistsError(path)
    source_hashes = sources()
    binary = build("fft_counters", ROOT)
    (ROOT/"target").mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=ROOT/"target") as temp:
        instrumented = probe(Path(temp))
        data = dict(schema="upstream-diagnosis-v1", pr_probe_revision=PR, current_revision=command(["git","rev-parse","HEAD"]),
                    machine=platform.machine(), platform=platform.platform(), rustc=command(["rustc","-Vv"]),
                    source_sha256=source_hashes, counter_binary_sha256=sha(binary), stage_binary_sha256=sha(instrumented),
                    stage_order={"gt":["input_gather","Q_point_rows","transpose","P_point_columns","output_scatter"],
                                 "current":["outer_gather_and_child_ffts","outer_radix3_merge"]},
                    counters=[], stages=[])
        cases = counter_cases()
        for trial in range(4):
            print(f"Recording counter and stage diagnostics {trial+1}/4", flush=True)
            offset = len(cases)*trial//4
            for n,m in cases[offset:]+cases[:offset]:
                obs = json.loads(command([binary,m,str(n),"32768"]))
                data["counters"].append(dict(trial=trial, **obs))
            data["stages"].extend(map(json.loads, command([instrumented,str(trial)]).splitlines()))
    validate(data)
    if sources() != source_hashes:
        raise ValueError("source changed during diagnostics")
    data["summary"] = summary(data)
    with path.open("x") as f:
        json.dump(data, f, indent=2, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--record", type=Path)
    action.add_argument("--verify", type=Path)
    parser.add_argument("--check-source", action="store_true")
    args = parser.parse_args()
    if args.record:
        record(args.record)
    else:
        data = json.loads(args.verify.read_text())
        validate(data)
        if data["summary"] != summary(data) or args.check_source and sources() != data["source_sha256"]:
            raise SystemExit("diagnostic summary or source mismatch")
        print(f"Verified {len(data['counters'])} hardware and {len(data['stages'])} stage records.")
