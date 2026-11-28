"""Derive application evidence from recorded samples; never run a benchmark.

Run from any directory. The default writes JSON to stdout. Use --output to
save it, or --check to compare it with results/derived/application-evidence.json.
With both flags, --output selects the file to check without changing that file.
Only Python's standard library is required.
"""

import argparse
import csv
from decimal import Decimal
import hashlib
import json
from pathlib import Path
import re
from statistics import median
import sys


ROOT = Path(__file__).resolve().parents[1]
SNAPSHOT = "7852867836c7cc6e7c01312e939d4611dfc5bc32"
DEFAULT_OUTPUT = Path("results/derived/application-evidence.json")
SOURCES = (
    "results/raw/audio-stft.json",
    "results/raw/audio-effect.json",
    "results/raw/matched-cpp-rust.csv",
    "results/raw/use-cases.csv",
    "docs/CPP_BENCHMARK.md",
    "docs/USE_CASES.md",
    "examples/audio_stft/effect_demo.rs",
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def timing_summary(samples):
    require(bool(samples), "A timing series is empty")
    require(all(type(x) is int and x > 0 for x in samples),
            "Timing samples must be positive integer nanoseconds")
    ordered = sorted(samples)
    return {
        "sample_count": len(ordered),
        "q1_ns": ordered[len(ordered) // 4],
        "median_ns": median(ordered),
        "q3_ns": ordered[3 * len(ordered) // 4],
    }


def comparison(baseline_ns, candidate_ns):
    """Compare medians, without treating separate trials as paired samples."""
    change = candidate_ns - baseline_ns
    return {
        "baseline_median_ns": baseline_ns,
        "candidate_median_ns": candidate_ns,
        "candidate_time_over_baseline": candidate_ns / baseline_ns,
        "processing_time_added_ns": max(change, 0),
        "processing_time_saved_ns": max(-change, 0),
        "processing_time_change_percent": 100 * change / baseline_ns,
    }


def read_csv(root, path):
    with (root / path).open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def audio_evidence(root, kind):
    path = f"results/raw/audio-{kind}.json"
    data = json.loads((root / path).read_text(encoding="utf-8"))
    modes = data["mode_order"]
    require(modes == ["radix2", "newton8_hybrid"], f"Unexpected modes in {path}")
    sample_key = "stft_ns" if kind == "stft" else "sample_times_ns"
    require(len(data[sample_key]) == len(modes), f"Missing timing series in {path}")
    timings = {}
    for index, mode in enumerate(modes):
        summary = timing_summary(data[sample_key][index])
        for metric in ("q1_ns", "median_ns", "q3_ns"):
            require(summary[metric] == data[metric][index],
                    f"Saved {metric} disagrees with samples: {path}, {mode}")
        summary["amortized_batch_ns_per_frame"] = summary["median_ns"] / data["frames"]
        timings[mode] = summary

    sample_count = data["input_samples"] if kind == "stft" else data["samples"]
    sample_rate = data["sample_rate"]
    result = {
        "source": path,
        "arithmetic": "complex f64, cyclic DFT",
        "baseline": "radix2",
        "candidate": "newton8_hybrid",
        "candidate_scope": "8-point Newton leaves inside ordinary radix-2 FFT; not the general saving circuit",
        "input_audio_duration_seconds": sample_count / sample_rate,
        "frames_per_timed_batch": data["frames"],
        "signal_parameters": {
            "sample_rate_hz": sample_rate,
            "fft_size_samples": data["fft_size"],
            "hop_samples": data["hop"],
            "window_span_ms": 1000 * data["fft_size"] / sample_rate,
            "hop_interval_ms": 1000 * data["hop"] / sample_rate,
            "frequency_bin_spacing_hz": sample_rate / data["fft_size"],
            "interpretation": "Signal geometry, separate from CPU execution time; bin spacing is not two-tone resolution",
        },
        "timings": timings,
        "comparison": comparison(timings[modes[0]]["median_ns"], timings[modes[1]]["median_ns"]),
        "saved_summary_checks": "All saved median and quartile values match recomputed sorted samples",
        "amortized_time_scope": "Batch median divided by frame count; NOT measured callback latency or channel capacity",
    }
    if kind == "stft":
        expected_frames = 1 + (sample_count - data["fft_size"]) // data["hop"]
        require(data["frames"] == expected_frames, "Unexpected unpadded STFT frame count")
        require(data["hz_per_bin"] == sample_rate / data["fft_size"], "Saved bin spacing disagrees")
        result.update({
            "timed_scope": f"{data['frames']} complete frames: windowing, forward FFT and one-sided magnitude extraction; setup, inverse checks and I/O excluded",
            "covered_samples": data["covered_samples"],
            "reconstruction_samples_checked": data["overlap_add_samples_checked"],
            "correctness_scope": "Synthetic signal; reconstruction excludes small overlap weights and the unprocessed tail",
            "recorded_error": {
                "hybrid_vs_radix2_relative_l2": data["hybrid_relative_l2"],
                "hybrid_vs_radix2_max_absolute": data["hybrid_max_abs_error"],
                "hybrid_overlap_add_max_absolute": data["hybrid_overlap_add_max_abs_error"],
                "standalone_newton_relative_l2_by_size": dict(zip(map(str, data["newton_sizes"]), data["newton_relative_l2"])),
            },
        })
    else:
        duration_ns = sample_count / sample_rate * 1_000_000_000
        for summary in timings.values():
            summary["real_time_factor_processing_seconds_over_audio_seconds"] = summary["median_ns"] / duration_ns
        result.update({
            "timed_scope": "Entire synthetic clip: windowing, forward FFT, band-pass, ordinary inverse FFT and overlap-add; synthesis, setup and encoding/I/O excluded",
            "real_time_factor_scope": "Offline processing-time/audio-duration ratio; lower is better, not a streaming deadline guarantee",
            "recorded_error": {
                "hybrid_vs_radix2_relative_l2": data["hybrid_relative_l2"],
                "hybrid_vs_radix2_max_absolute": data["hybrid_max_abs_error"],
                "pcm16_different_samples": data["pcm16_different_samples"],
            },
            "memory_bytes": {
                "classical_processor_explicit_buffers_including_input_output": data["explicit_buffers_bytes_including_input_output"],
                "hybrid_processor_additional_coefficients_and_scratch": data["hybrid_extra_bytes"],
                "separate_benchmark_verification_reference_clone": sample_count * 8,
                "reference_clone_source": "examples/audio_stft/effect_demo.rs: reference = output.clone()",
                "scope": "Processor array accounting excludes the separate retained verification clone; neither number is whole-process RSS",
            },
        })
    return result


def matched_timings(rows):
    cases = {}
    for language in ("rust", "cpp"):
        for method in ("classical", "contracted"):
            subset = [row for row in rows if row["language"] == language and row["method"] == method]
            require(len(subset) == 93, f"Expected 93 matched samples: {language}/{method}")
            require({(int(row["round"]), int(row["sample"])) for row in subset}
                    == {(r, s) for r in (1, 2, 3) for s in range(31)},
                    f"Missing or duplicate matched trial: {language}/{method}")
            cases[f"{language}_{method}"] = {
                metric.removesuffix("_ns"): timing_summary([int(row[metric]) for row in subset])
                for metric in ("transform_ns", "prepare_ns", "total_ns")
            }
    require(len(rows) == 4 * 93, "Unexpected matched CSV cases")
    return cases


def matched_evidence(root):
    path = "results/raw/matched-cpp-rust.csv"
    cases = matched_timings(read_csv(root, path))

    # The CSV stores samples; its published medians and quartiles are in this table.
    labels = {"Rust classical": "rust_classical", "Rust path cancellation": "rust_contracted",
              "C++ classical": "cpp_classical", "C++ path cancellation": "cpp_contracted"}
    verified = set()
    for line in (root / "docs/CPP_BENCHMARK.md").read_text(encoding="utf-8").splitlines():
        cells = [cell.strip() for cell in line.split("|")]
        if len(cells) != 6 or cells[1] not in labels:
            continue
        key = labels[cells[1]]
        values = re.findall(r"\d+(?:\.\d+)?", " ".join(cells[2:5]))
        published_ns = [int(Decimal(value) * 1000) for value in values]
        case = cases[key]
        computed_ns = [case["transform"][metric] for metric in ("median_ns", "q1_ns", "q3_ns")]
        computed_ns += [case[metric]["median_ns"] for metric in ("prepare", "total")]
        require(published_ns == computed_ns, f"Published matched summary disagrees: {key}")
        verified.add(key)
    require(verified == set(cases), "Cannot find all four summary rows in docs/CPP_BENCHMARK.md")

    memory = {}
    for key in cases:
        plan_bytes = 0 if key.endswith("_classical") else (1024 if key.startswith("rust_") else 256)
        memory[key] = {"input_bytes": 524288, "output_bytes": 524288,
                       "reusable_scratch_bytes": 1024, "extra_plan_bytes": plan_bytes,
                       "total_explicit_working_data_bytes": 524288 * 2 + 1024 + plan_bytes}
    return {
        "source": path,
        "summary_and_memory_source": "docs/CPP_BENCHMARK.md",
        "workload": "512 independent 256-point unnormalized WHTs over F_998244353",
        "recorded_environment": "Apple M4 Pro; one thread; recorded Rust and Apple Clang builds",
        "timing_unit": "nanoseconds per complete 512-row batch",
        "cases": cases,
        "within_language_comparisons": {
            language: comparison(cases[f"{language}_classical"]["transform"]["median_ns"],
                                 cases[f"{language}_contracted"]["transform"]["median_ns"])
            for language in ("rust", "cpp")
        },
        "saved_summary_checks": "All four published median/Q1/Q3 transform values and prepare/total medians match pooled samples",
        "memory": memory,
        "evidence_scope": "Both methods use the same 1 KiB scratch. Counts are explicit arrays and plan payload, not RSS. This is not a general language comparison or complex FFT benchmark.",
        "phase_timing_scope": "Transform, preparation and total are separately timed invocations; their medians must not be added or subtracted to infer phase costs",
    }


def input_representation_evidence(root):
    path = "results/raw/use-cases.csv"
    rows = read_csv(root, path)
    cases = []
    indexed = {}
    for row in rows:
        require(int(row["rows"]) == 512, "Expected 512 groups per use-case batch")
        summary = timing_summary([int(value) for value in row["samples_ns"].split("|")])
        for metric in ("q1_ns", "median_ns", "q3_ns"):
            require(summary[metric] == int(row[metric]), f"Saved {metric} disagrees in {path}: {row['input']}/{row['method']}")
        key = (row["input"], int(row["events_per_row"]), row["method"])
        require(key not in indexed, f"Duplicate use-case row: {key}")
        indexed[key] = summary["median_ns"]
        cases.append({"input": key[0], "events_per_row": key[1], "method": key[2],
                      "rows_per_batch": int(row["rows"]), **summary})
    algorithm_comparisons = []
    for (representation, events, method), candidate_ns in indexed.items():
        if method == "contracted":
            algorithm_comparisons.append({
                "input": representation, "events_per_row": events,
                "baseline": "classical", "candidate": "contracted",
                **comparison(indexed[representation, events, "classical"], candidate_ns),
            })
    representation_comparisons = []
    for events in (32, 256, 2048):
        representation_comparisons.append({
            "events_per_row": events, "transform_method_for_both": "classical",
            "baseline_input": "unpacked_8xu8", "candidate_input": "native_packed_u8",
            **comparison(indexed["unpacked_8xu8", events, "classical"],
                         indexed["packed_u8", events, "classical"]),
            "attribution": "Input representation, ingestion and aggregation; NOT a gain from the new Fourier theory",
        })
    return {
        "source": path, "scope_source": "docs/USE_CASES.md",
        "timing_unit": "nanoseconds per complete 512-group batch",
        "cases": cases,
        "within_input_algorithm_comparisons": algorithm_comparisons,
        "native_input_representation_comparisons": representation_comparisons,
        "saved_summary_checks": "All saved median and quartile values match recomputed samples",
        "evidence_scope": "Synthetic observations; packed/unpacked paths include aggregation and all 256 coefficients. Histogram timings start after aggregation. Dense finite-field rows are a separate workload.",
        "packing_scope": "Native packed input assumes masks already exist. pack_only is a separately measured conversion; do not add medians to invent an end-to-end converted-input measurement.",
    }


def build_evidence(root):
    return {
        "schema": "fourier-circuit-lab/application-evidence/v1",
        "source_snapshot_commit": SNAPSHOT,
        "generation_scope": "Deterministic arithmetic over checked-in recorded measurements; no new benchmark, correctness test or hardware measurement is run",
        "source_files": [{"path": path, "sha256": hashlib.sha256((root / path).read_bytes()).hexdigest()} for path in SOURCES],
        "metric_definitions": {
            "candidate_time_over_baseline": "Candidate median / baseline median; unitless; higher than 1 means slower (worse)",
            "processing_time_added_ns": "max(candidate median - baseline median, 0); nanoseconds per measured batch",
            "processing_time_saved_ns": "max(baseline median - candidate median, 0); nanoseconds per measured batch",
            "processing_time_change_percent": "100 * (candidate median - baseline median) / baseline median; positive means slower",
            "quartiles": "Sorted sample indices floor(n/4) and floor(3n/4), matching the recorded benchmark convention",
            "error_metrics": "Copied recorded correctness observations, not recomputed from signal data by this script",
        },
        "audio_stft": audio_evidence(root, "stft"),
        "audio_effect": audio_evidence(root, "effect"),
        "matched_finite_field_wht": matched_evidence(root),
        "input_representation": input_representation_evidence(root),
        "missing_evidence": [
            "Same-contract comparisons against mature FFT libraries at required precision",
            "Streaming callback latency tails, deadline misses and measured concurrent-channel capacity",
            "General complex-DFT stability across sizes, adversarial inputs and floating-point precisions",
            "Image-processing pipeline measurements with matched padding, boundaries and appropriate direct/separable baselines",
            "Application end-to-end profiles including input/output, actual data and setup amortization",
            "Multi-platform results, energy measurements and complete process-memory accounting",
            "An all-width saving recursive circuit with repair and padding costs included",
        ],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT, help="Repository root (default: script's parent repository)")
    parser.add_argument("--output", type=Path, help="Write JSON here, or select the comparison file with --check; relative to --root")
    parser.add_argument("--check", action="store_true", help="Fail if deterministic output differs from the saved derived JSON")
    args = parser.parse_args()
    try:
        rendered = json.dumps(build_evidence(args.root), indent=2, ensure_ascii=False, allow_nan=False) + "\n"
        target = args.root / (args.output or DEFAULT_OUTPUT)
        if args.check:
            require(target.read_bytes() == rendered.encode("utf-8"),
                    f"Derived output differs: {target}; regenerate with --output")
            print("Application evidence matches recorded samples and saved output.", file=sys.stderr)
        elif args.output:
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_text(rendered, encoding="utf-8")
        else:
            sys.stdout.write(rendered)
    except (OSError, ValueError, KeyError, TypeError) as error:
        parser.exit(1, f"application_evidence: {error}\n")


if __name__ == "__main__":
    main()
