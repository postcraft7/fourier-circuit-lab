"""Fresh-process study of full FFTs and prepared complex circular filters."""
import argparse
from collections import defaultdict
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import platform
from statistics import median
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
CPUS = ("scalar", "auto")
CONTROLS = ("current", "current_classical")
GENERATED = ("generated16", "cosine12", "winograd10")
FACTORS = {96: (3,), 120: (3, 5, 15), 1008: (7, 9, 16)}
FIELDS = ("suite", "n", "bits", "direction")
TRIALS = 8
COLUMN_FACTORS = {3, 5, 6, 7, 10, 12, 20, 24, 40, 48, 80}


def run(*args):
    return subprocess.check_output(args, cwd=ROOT, text=True).strip()


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inputs():
    paths = list((ROOT / "src").rglob("*.rs"))
    paths.extend(ROOT / name for name in ("Cargo.toml", "Cargo.lock", "examples/upstream_pipeline.rs",
                 "examples/support/allocations.rs", "scripts/radix5_certificate.py",
                 "scripts/generate_radix5.py", "scripts/upstream_pipeline.py"))
    return {p.relative_to(ROOT).as_posix(): sha(p) for p in sorted(paths)}


def encode(data):
    return json.dumps(data, indent=2, allow_nan=False) + "\n"


def expected(include_columns):
    groups = {}
    for bits in (32, 64):
        for n in (96, 120, 240, 480, 960, 1008):
            names = list(CONTROLS)
            if n % 5 == 0:
                names.extend(GENERATED)
            for p in FACTORS.get(n, ()):
                for a, b in ((p, n // p), (n // p, p)):
                    names.extend(f"gt_{a}x{b}_{layout}" for layout in ("compact", "batched"))
                    if include_columns and a in COLUMN_FACTORS:
                        names.append(f"gt_{a}x{b}_columns")
            for direction in ("forward", "inverse"):
                groups[("complex", n, bits, direction)] = names
        for direction in ("forward", "inverse"):
            groups[("real", 960, bits, direction)] = [*CONTROLS, *GENERATED]
        for n in (120, 1008):
            groups[("filter", n, bits, "circular")] = [*CONTROLS, "gt_natural", "gt_internal"]
            if include_columns:
                groups[("filter", n, bits, "circular")].append("gt_columns")
    return groups


def validate(rows, trial, include_columns):
    groups = expected(include_columns)
    missing = {(group, name, cpu) for group, names in groups.items() for name in names for cpu in CPUS}
    for r in rows:
        group = tuple(r[k] for k in FIELDS)
        key = (group, r["method"], r["cpu"])
        if key not in missing:
            raise ValueError(f"duplicate or unexpected condition: {key}")
        missing.remove(key)
        bins = r["n"] // 2 + 1 if r["suite"] == "real" and r["direction"] == "forward" else r["n"]
        if (r["trial"] != trial or r["checked_outputs"] != bins or r["allocations"] != 0
            or r["reps"] != math.ceil(65536 / r["n"])
            or len(r["batches_ns"]) != 2 * len(CPUS) * len(groups[group])
            or not all(type(t) is int and t > 0 for t in r["batches_ns"])
            or not 0 <= r["relative_l2"] < (1e-6 if r["bits"] == 32 else 1e-13)
            or not math.isfinite(r["max_abs"]) or r["max_abs"] < 0
            or type(r["planning_ns"]) is not int or r["planning_ns"] < 0
            or type(r["heap_bytes"]) is not int or r["heap_bytes"] < 0):
            raise ValueError(f"invalid observation: {key}")
    if missing:
        raise ValueError(f"{len(missing)} missing observations")


def summarize(rows):
    groups = defaultdict(lambda: defaultdict(dict))
    for r in rows:
        groups[tuple(r[k] for k in FIELDS)][r["method"], r["cpu"]][r["trial"]] = r
    selected = []
    for group, entries in sorted(groups.items()):
        times = {key: [median(series[t]["batches_ns"]) / series[t]["reps"] for t in range(TRIALS)]
                 for key, series in entries.items()}
        split = TRIALS // 2

        def choose(keys):
            return min(keys, key=lambda k: (median(times[k][:split]), k))

        def ratios(control, candidate):
            return [x/y for x, y in zip(times[control][split:], times[candidate][split:])]

        control = choose(k for k in entries if k[0] in CONTROLS)
        families = {"all": list(entries)}
        if group[0] == "filter":
            families["internal"] = [k for k in entries if k[0] == "gt_internal"]
        else:
            for family, predicate in (("good_thomas", lambda x: x.startswith("gt_")),
                                      ("radix5", lambda x: x in GENERATED[1:])):
                keys = [k for k in entries if predicate(k[0])]
                if keys:
                    families[family] = keys
        column_keys = [k for k in entries if k[0].endswith("_columns")]
        if column_keys:
            families["columns"] = column_keys
        for family, keys in families.items():
            candidate = choose(keys)
            comparison = ratios(control, candidate)
            row = dict(zip(FIELDS, group), family=family, candidate=candidate, control=control,
                       validation_candidate_ns=median(times[candidate][split:]),
                       validation_control_ns=median(times[control][split:]),
                       process_speedups=comparison, speedup=median(comparison),
                       wins=sum(s > 1 for s in comparison),
                       candidate_heap_bytes=entries[candidate][0]["heap_bytes"],
                       control_heap_bytes=entries[control][0]["heap_bytes"])
            if family in ("radix5", "internal"):
                matched = ("generated16" if family == "radix5" else "gt_natural", candidate[1])
                row.update(matched=matched, matched_heap_bytes=entries[matched][0]["heap_bytes"],
                           matched_process_speedups=ratios(matched, candidate),
                           matched_speedup=median(ratios(matched, candidate)))
            if family == "columns":
                name, cpu = candidate
                matched = ("gt_internal" if group[0] == "filter" else name.removesuffix("_columns") + "_batched", cpu)
                previous = choose(k for k in entries if k not in column_keys)
                for label, baseline in (("matched", matched), ("previous", previous)):
                    speeds = ratios(baseline, candidate)
                    row.update({label: baseline, f"{label}_speedup": median(speeds),
                                f"{label}_process_speedups": speeds, f"{label}_ns": median(times[baseline][split:]),
                                f"{label}_heap_bytes": entries[baseline][0]["heap_bytes"]})
            selected.append(row)
    return {"training": list(range(4)), "evaluation": list(range(4, 8)), "rows": len(rows),
            "conditions": len(rows)//TRIALS, "selected": selected}


def verify(out, check_source):
    meta = json.loads((out/"manifest.json").read_text())
    if meta["schema"] not in ("upstream-pipeline-v1", "upstream-pipeline-v2") or meta["trials"] != TRIALS:
        raise ValueError("unexpected study schema or trial count")
    files = {f"trial-{i}.jsonl" for i in range(TRIALS)}
    if set(meta["raw_sha256"]) != files or {p.name for p in out.glob("*.jsonl")} != files:
        raise ValueError("incorrect raw file set")
    if check_source and meta["source_sha256"] != inputs():
        raise ValueError("source hashes differ")
    rows = []
    for trial in range(TRIALS):
        path = out / f"trial-{trial}.jsonl"
        if sha(path) != meta["raw_sha256"][path.name]:
            raise ValueError(f"changed raw file: {path.name}")
        trial_rows = [json.loads(line) for line in path.read_text().splitlines()]
        validate(trial_rows, trial, meta["schema"] == "upstream-pipeline-v2")
        rows.extend(trial_rows)
    summary = summarize(rows)
    if encode(summary) != (out/"summary.json").read_text():
        raise ValueError("saved summary differs from raw records")
    print(f"Verified {summary['conditions']} conditions x {TRIALS} processes = {len(rows)} records.")


def record(out, cpu_label):
    if out.exists():
        raise FileExistsError(out)
    run(sys.executable, "scripts/generate_radix5.py", "--check")
    sources = inputs()
    build = run("cargo", "build", "--release", "--locked", "--offline", "--features", "upstream-experiments",
                "--example", "upstream_pipeline", "--message-format=json-render-diagnostics")
    binary, = [Path(d["executable"]) for d in map(json.loads, build.splitlines()) if d.get("executable")]
    out.mkdir(parents=True)
    data = []
    raw_sha = {}
    for i in range(TRIALS):
        print(f"Recording pipeline {i+1}/{TRIALS}", flush=True)
        raw = run(binary, str(i))
        rows = [json.loads(line) for line in raw.splitlines()]
        validate(rows, i, True)
        p = out / f"trial-{i}.jsonl"
        # Hash the same LF bytes that Git will check out on every platform.
        p.write_text(raw + "\n", encoding="utf-8", newline="\n")
        raw_sha[p.name] = sha(p)
        data.extend(rows)
    if inputs() != sources:
        raise ValueError("source changed during timing")
    meta = dict(schema="upstream-pipeline-v2", trials=TRIALS, revision=run("git", "rev-parse", "HEAD"),
                cpu=cpu_label or platform.processor(), machine=platform.machine(), platform=platform.platform(),
                rustc=run("rustc", "-Vv"), rustflags=os.environ.get("RUSTFLAGS", ""), source_sha256=sources,
                binary_sha256=sha(binary), raw_sha256=raw_sha, ended_at=datetime.now(timezone.utc).isoformat(),
                protocol="Warm, sequential fresh processes. Two complete rotations per block. Setup excluded. "
                         "No affinity or frequency lock. Select in trials 0–3; evaluate unchanged in trials 4–7.")
    (out/"summary.json").write_text(encode(summarize(data)))
    (out/"manifest.json").write_text(encode(meta))
    verify(out, True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--record", type=Path)
    action.add_argument("--verify", type=Path)
    parser.add_argument("--check-source", action="store_true")
    parser.add_argument("--cpu-label", help="CPU model when platform.processor() only reports the architecture")
    args = parser.parse_args()
    if args.record:
        record(args.record.resolve(), args.cpu_label)
    else:
        verify(args.verify.resolve(), args.check_source)
