"""Record, validate and summarize the opt-in upstream FFT experiments.

Python standard library only. Results compare process medians of warm-cache
batch means; they are not individual-call latency percentiles. Every candidate
uses the same immutable input and caller-owned natural-order output as its
current-implementation control. Historical archives are never overwritten.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import statistics
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
SHAPES = {96: [3], 120: [3, 5, 15], 240: [3, 15], 480: [3, 5, 15],
          960: [3, 5, 15], 1008: [7, 9, 16], 4800: [3, 25, 75]}


def command(*args):
    return subprocess.check_output(args, cwd=ROOT, text=True).strip()


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source_hashes():
    paths = {ROOT / "Cargo.toml", ROOT / "Cargo.lock"}
    for folder in ("src", "examples", "tests", "scripts"):
        paths.update(p for p in (ROOT / folder).rglob("*") if p.suffix in (".rs", ".py"))
    return {p.relative_to(ROOT).as_posix(): digest(p) for p in sorted(paths)}


def normalize(suite, row):
    if suite == "coprime":
        return dict(trial=row["trial"], n=row["n"], bits=row["bits"], cpu=row["cpu"],
                    algorithm=row["algorithm"], direction=row["direction"],
                    method=row["method"], first=row["first"], second=row["second"],
                    layout=row["layout"], execution_cpu=row["execution_cpu"], rows=1, reps=row["reps"], times=row["batches_ns"],
                    allocations=row["allocations"], planning_ns=row["planning_ns"],
                    heap_bytes=row["heap_bytes"], relative_error=row["relative_l2_vs_current"],
                    direct_error=row["max_abs_vs_direct"])
    return dict(trial=row["run"], n=5, bits=int(row["precision"][1:]),
                cpu=row["cpu"].lower(), algorithm="radix5", direction=row["direction"],
                method=row["method"], first=0, second=0, layout="rows", execution_cpu=row["cpu"].lower(), rows=row["rows"],
                reps=row["reps"], times=row["elapsed_ns"], allocations=row["allocation_calls"],
                planning_ns=row["planning_ns"], heap_bytes=0,
                relative_error=row["relative_l2_error"], direct_error=row["max_absolute_error"])


def group_key(r):
    return tuple(r[k] for k in ("n", "bits", "cpu", "algorithm", "direction", "rows"))


def method_key(r):
    return tuple(r[k] for k in ("method", "first", "second", "layout"))


def expected_keys(suite):
    expected = set()
    for bits in (32, 64):
        for cpu in ("scalar", "auto"):
            for direction in ("forward", "inverse"):
                if suite == "radix5":
                    for rows in (1, 3, 8, 32, 512):
                        for method in ("current", "cosine_factored", "winograd"):
                            expected.add((5, bits, cpu, "radix5", direction, rows,
                                          method, 0, 0, "rows"))
                else:
                    for alg in ("classical", "newton8"):
                        for n, factors in SHAPES.items():
                            base = (n, bits, cpu, alg, direction, 1)
                            expected.add((*base, "current", 0, 0, "current"))
                            expected.add((*base, "current_other_cpu", 0, 0, "current"))
                            for p in factors:
                                for a, b in ((p, n // p), (n // p, p)):
                                    for layout in ("compact", "batched"):
                                        expected.add((*base, "good_thomas", a, b, layout))
    return expected


def validate(suite, rows, trial):
    expected = expected_keys(suite)
    for raw in rows:
        if suite == "coprime":
            expected_rounds = 2 * (2 + 4 * len(SHAPES[raw["n"]]))
            if raw["schema"] != 2 or raw["suite"] != suite or raw["rounds"] != expected_rounds:
                raise ValueError("unexpected coprime schema")
            if raw["checked_bins"] != (raw["n"] if raw["n"] <= 1008 else 32):
                raise ValueError("incomplete direct-DFT validation")
        elif raw["schema"] != "radix5-study-v1" or raw["input_banks"] != 4:
            raise ValueError("unexpected radix-five schema")
        else:
            expected_rounds = 9
        r = normalize(suite, raw)
        key = (*group_key(r), *method_key(r))
        if key not in expected:
            raise ValueError(f"duplicate or unexpected condition: {key}")
        expected.remove(key)
        expected_cpu = ("scalar" if r["cpu"] == "auto" else "auto") if r["method"] == "current_other_cpu" else r["cpu"]
        if r["execution_cpu"] != expected_cpu:
            raise ValueError("wrong control dispatch")
        required_reps = math.ceil((32768 / r["n"]) if suite == "coprime" else (65536 / r["rows"]))
        tolerance = ((8e-7 if r["bits"] == 32 else 4e-15) if suite == "radix5"
                     else (3e-6 if r["bits"] == 32 else 5e-13))
        # Radix-five input components are bounded by one. Parseval gives a
        # conservative absolute bound from its measured normwise threshold.
        direct_limit = (tolerance * math.sqrt(50 * r["rows"]) / (5 if r["direction"] == "inverse" else 1)
                        if suite == "radix5" else tolerance * (r["n"] if r["direction"] == "forward" else 1))
        if (r["trial"] != trial or r["reps"] != required_reps or r["allocations"] != 0
                or len(r["times"]) != expected_rounds or any(type(v) is not int or v <= 0 for v in r["times"])
                or not math.isfinite(r["relative_error"]) or not 0 <= r["relative_error"] <= tolerance
                or not math.isfinite(r["direct_error"]) or not 0 <= r["direct_error"] <= direct_limit
                or type(r["planning_ns"]) is not int or r["planning_ns"] < 0):
            raise ValueError(f"invalid timing/accuracy/allocation record: {key}")
    if expected:
        raise ValueError(f"{len(expected)} missing conditions")


def cpu_description():
    cpuinfo = Path("/proc/cpuinfo")
    if cpuinfo.exists():
        for line in cpuinfo.read_text().splitlines():
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    if sys.platform == "darwin":
        return command("sysctl", "-n", "machdep.cpu.brand_string")
    return platform.processor()


def record(out, trials, suites, cpu_label=None):
    if trials < 1 or out.exists():
        raise ValueError("record needs a new directory and at least one trial")
    # Build once. The child processes below run sequentially, never concurrently.
    build = ["cargo", "build", "--locked", "--offline", "--release", "--features", "upstream-experiments",
             "--message-format=json-render-diagnostics"]
    for suite in suites:
        build.extend(("--example", f"{suite}_study"))
    artifacts = [json.loads(line) for line in command(*build).splitlines()]
    binaries = {a["target"]["name"].removesuffix("_study"): Path(a["executable"])
                for a in artifacts if a.get("executable")}
    out.mkdir(parents=True)
    hashes = source_hashes()
    meta = dict(schema="upstream-study-v2", recorded_at=datetime.now(timezone.utc).isoformat(),
                revision=command("git", "rev-parse", "HEAD"), trials=trials, suites=suites,
                platform=platform.platform(), machine=platform.machine(), cpu=cpu_label or cpu_description(),
                rustc=command("rustc", "-Vv"), rustflags=os.environ.get("RUSTFLAGS", ""),
                source_hashes=hashes, binary_sha256={s: digest(binaries[s]) for s in suites},
                protocol="Sequential fresh processes; coprime two complete cyclic method rotations (12/20/28 batches), radix5 nine batches; warm-cache; planning excluded; no CPU affinity/frequency lock.",
                timer_statistic="process median of batch means; not individual-call p99",
                external_libraries=False, complete=False)
    (out / "manifest.json").write_text(json.dumps(meta, indent=2) + "\n")
    for trial in range(trials):
        for suite in suites if trial % 2 == 0 else reversed(suites):
            print(f"Recording {suite} process {trial + 1}/{trials}", flush=True)
            rows = [json.loads(line) for line in command(str(binaries[suite]), str(trial)).splitlines()]
            validate(suite, rows, trial)
            path = out / f"{suite}-{trial}.jsonl"
            # Git checks out these hashed records with LF on every platform.
            with path.open("x", encoding="utf-8", newline="\n") as f:
                for row in rows:
                    print(json.dumps(row, separators=(",", ":")), file=f)
    if source_hashes() != hashes:
        raise ValueError("source changed during measurement; keep archive incomplete and rerun")
    meta["raw_sha256"] = {p.name: digest(p) for p in sorted(out.glob("*.jsonl"))}
    meta["complete"] = True
    (out / "manifest.json").write_text(json.dumps(meta, indent=2) + "\n")
    summarize(out, write=True)


def load(out):
    meta = json.loads((out / "manifest.json").read_text())
    if meta.get("schema") != "upstream-study-v2" or meta.get("complete") is not True:
        raise ValueError("incomplete or unknown archive")
    files = {f"{suite}-{i}.jsonl" for suite in meta["suites"] for i in range(meta["trials"])}
    if set(meta["raw_sha256"]) != files or {p.name for p in out.glob("*.jsonl")} != files:
        raise ValueError("missing or unexpected raw files")
    result = []
    for suite in meta["suites"]:
        for trial in range(meta["trials"]):
            path = out / f"{suite}-{trial}.jsonl"
            if digest(path) != meta["raw_sha256"][path.name]:
                raise ValueError(f"raw hash mismatch: {path.name}")
            rows = [json.loads(line) for line in path.read_text().splitlines()]
            validate(suite, rows, trial)
            result.extend((suite, normalize(suite, row)) for row in rows)
    return meta, result


def summarize(out, write=False):
    meta, rows = load(out)
    controls = {}
    groups = defaultdict(list)
    for suite, row in rows:
        per_call = statistics.median(row["times"]) / row["reps"]
        row["ns"] = per_call
        key = (suite, *group_key(row))
        groups[(*key, *method_key(row))].append(row)
        if row["method"] == "current":
            controls[(key, row["trial"])] = per_call
    summary = []
    for key, values in sorted(groups.items()):
        times = [v["ns"] for v in values]
        ratios = [controls[(key[:7], v["trial"])] / v["ns"] for v in values]
        r = values[0]
        summary.append(dict(zip(("suite", "n", "bits", "cpu", "algorithm", "direction", "rows",
                                "method", "first", "second", "layout"), key),
                            processes=len(values), timing_unit="ns per plan call",
                            execution_cpu=r["execution_cpu"],
                            median_ns=statistics.median(times),
                            median_ns_per_transform=statistics.median(times) / r["rows"],
                            min_process_ns=min(times), max_process_ns=max(times),
                            median_paired_speedup=statistics.median(ratios),
                            faster_processes=sum(s > 1 for s in ratios),
                            planning_median_ns=statistics.median(v["planning_ns"] for v in values),
                            heap_bytes=r["heap_bytes"],
                            max_relative_error=max(v["relative_error"] for v in values),
                            max_absolute_error_direct=max(v["direct_error"] for v in values),
                            process_ns={v["trial"]: v["ns"] for v in values}))
    # Select using only the first half, then report later-process performance.
    # This reduces winner selection bias, but is still one-host exploratory evidence.
    heldout = []
    split = meta["trials"] // 2
    if split >= 1 and meta["trials"] - split >= 1:
        choices = defaultdict(list)
        control_choices = defaultdict(list)
        for key, values in groups.items():
            cost = statistics.median(v["ns"] for v in values if v["trial"] < split)
            if values[0]["method"] in ("current", "current_other_cpu"):
                control_choices[key[:7]].append((cost, key))
            else:
                choices[key[:7]].append((cost, key))
        for key, choices_ in sorted(choices.items()):
            _, selected = min(choices_)
            _, selected_control = min(control_choices[key])
            values = [v for v in groups[selected] if v["trial"] >= split]
            ratios = [controls[(key, v["trial"])] / v["ns"] for v in values]
            fixed_control = {v["trial"]: v for v in groups[selected_control] if v["trial"] >= split}
            best_ratios = [fixed_control[v["trial"]]["ns"] / v["ns"] for v in values]
            heldout.append(dict(zip(("suite", "n", "bits", "cpu", "algorithm", "direction", "rows",
                                    "method", "first", "second", "layout"), selected),
                                selection_trials=list(range(split)), validation_trials=list(range(split, meta["trials"])),
                                validation_speedup=statistics.median(ratios),
                                validation_faster_processes=sum(s > 1 for s in ratios),
                                selected_control_method=selected_control[7],
                                selected_control_cpu=next(iter(fixed_control.values()))["execution_cpu"],
                                validation_speedup_vs_selected_control=statistics.median(best_ratios),
                                validation_wins_vs_selected_control=sum(s > 1 for s in best_ratios),
                                validation_candidate_ns=statistics.median(v["ns"] for v in values),
                                validation_control_ns=statistics.median(v["ns"] for v in fixed_control.values()),
                                validation_processes=len(values)))
    report = dict(schema="upstream-summary-v2", measurement_revision=meta["revision"],
                  conditions=len(summary), rows=len(rows), results=summary, heldout=heldout)
    if write:
        (out / "summary.json").write_text(json.dumps(report, indent=2) + "\n")
    print(f"Verified {len(summary)} conditions x {meta['trials']} processes; {len(rows)} records.")
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--record", type=Path, metavar="NEW_DIR")
    action.add_argument("--verify", type=Path, metavar="ARCHIVE_DIR")
    parser.add_argument("--trials", type=int, default=4)
    parser.add_argument("--cpu-label", help="CPU model when the OS reports only the architecture")
    parser.add_argument("--suites", nargs="+", choices=("radix5", "coprime"), default=["radix5", "coprime"])
    parser.add_argument("--check-source", action="store_true", help="also compare current source with archived hashes")
    args = parser.parse_args()
    if args.record:
        record(args.record.resolve(), args.trials, list(dict.fromkeys(args.suites)), args.cpu_label)
    else:
        meta, _ = load(args.verify)
        if args.check_source and source_hashes() != meta["source_hashes"]:
            raise ValueError("current source differs from measured source")
        report = summarize(args.verify)
        saved = args.verify / "summary.json"
        if saved.exists() and json.loads(saved.read_text()) != json.loads(json.dumps(report)):
            raise ValueError("saved summary differs from recomputed raw samples")


if __name__ == "__main__":
    main()
