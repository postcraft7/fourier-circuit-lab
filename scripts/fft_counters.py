"""Collect macOS process counters and optional hardware L1D counters for warmed FFTs and WHTs."""
import argparse
from datetime import datetime
import hashlib
import json
from pathlib import Path
import platform
import statistics
import subprocess
import tempfile
import xml.etree.ElementTree as ET


def run(*args):
    return subprocess.check_output(args, text=True)


EVENTS = ("cycle", "l1d_load_miss", "l1d_store_miss", "l1d_tlb_miss")


def l1_buckets(toc_file, metrics_file, worker):
    toc = ET.parse(toc_file)
    process = toc.find(".//target/process")
    if process is None or process.get("return-exit-status") != "0":
        raise ValueError("the launched FFT worker did not exit successfully")
    # The trace origin is an ISO timestamp rounded to milliseconds. Exclude 4 ms
    # from each end, then take only complete ten-millisecond target-thread buckets.
    origin = datetime.fromisoformat(toc.findtext(".//start-date"))
    origin_ns = round(origin.timestamp() * 1e9)
    begin = worker["unix_start_ns"] - origin_ns + 4_000_000
    end = worker["unix_end_ns"] - origin_ns - 4_000_000
    if abs(worker["unix_end_ns"] - worker["unix_start_ns"] - worker["elapsed_ns"]) > 2_000_000:
        raise ValueError("wall clock changed during the worker interval")
    doc = ET.parse(metrics_file)
    ids = {e.get("id"): e for e in doc.iter() if "id" in e.attrib}

    def resolve(e):
        return ids[e.get("ref")] if "ref" in e.attrib else e

    buckets = {}
    for row in doc.iter("row"):
        t, dt, thread, proc, value, _, name, precise = map(resolve, row)
        pid = resolve(proc.find("pid")).text
        if pid != process.get("pid") or not thread.get("fmt", "").startswith("Main Thread ("):
            continue
        # The one-millisecond and ten-millisecond tables describe the same work.
        # Keep the latter once. Xcode exports explicit zeros for missing events.
        if precise.text != "0" or dt.text != "10000000" or name.text not in EVENTS:
            continue
        start = int(t.text)
        if begin <= start and start + int(dt.text) <= end:
            counts = buckets.setdefault(start, {})
            if name.text in counts:
                raise ValueError("duplicate hardware counter in one bucket")
            counts[name.text] = int(value.text)
    if len(buckets) < 10 or any(set(b) != set(EVENTS) for b in buckets.values()):
        raise ValueError("incomplete L1D counter table in the measured FFT interval")
    samples = [[t, *(b[e] for e in EVENTS)] for t, b in sorted(buckets.items())]
    cycles = sum(s[1] for s in samples)
    if not 0.75 < cycles / worker["cycles"] < 1.1:
        raise ValueError("trace and worker cycle counts disagree about the measurement window")
    return {"instruments_version": toc.findtext(".//instruments-version"),
            "bucket_columns": ["trace_start_ns", *EVENTS], "bucket_ns": 10_000_000,
            "buckets": samples}


def trace(xctrace, exe, method, n, reps, options):
    with tempfile.TemporaryDirectory(prefix="fft-l1d-") as temp:
        work = Path(temp)
        recording = work / "fft.trace"
        stdout = work / "worker.json"
        config = work / "options.json"
        config.write_text(json.dumps(options))
        run(xctrace, "record", "--no-prompt", "--template", "CPU Counters",
            "--recording-options", config, "--output", recording, "--target-stdout", stdout,
            "--launch", "--", exe, method, str(n), str(reps))
        worker = json.loads(stdout.read_text())
        toc = work / "toc.xml"
        metrics = work / "metrics.xml"
        run(xctrace, "export", "--input", recording, "--toc", "--output", toc)
        run(xctrace, "export", "--input", recording, "--xpath",
            '/trace-toc/run[@number="1"]/data/table[@schema="MetricAggregationForThread"]',
            "--output", metrics)
        return worker | l1_buckets(toc, metrics, worker)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--binary", type=Path, default=Path("target/release/examples/fft_counters"))
    ap.add_argument("--baseline", type=Path, help="optional pre-change fft_counters executable")
    ap.add_argument("--workload", choices=["fft", "wht"], default="fft")
    ap.add_argument("--sizes", type=int, nargs="+", help="FFT lengths or counts of 256-point WHT rows")
    ap.add_argument("--trials", type=int, default=4)
    ap.add_argument("--xctrace", type=Path, help="Xcode 27+ xctrace executable for L1D sampling")
    ap.add_argument("--trace-sizes", type=int, nargs="+", help="subset of --sizes for one L1D trace per case")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    fft = args.workload == "fft"
    sizes = args.sizes or ([2048, 65536, 1048576] if fft else [7, 32, 512])
    if platform.system() != "Darwin" or args.trials < 1:
        ap.error("recording requires macOS and at least one trial")
    if args.trace_sizes and (not args.xctrace or not set(args.trace_sizes) <= set(sizes)):
        ap.error("--trace-sizes requires --xctrace and sizes also listed in --sizes")
    if any(n <= 0 or (fft and (n < 16 or n & (n - 1))) for n in sizes):
        ap.error("expected positive WHT row counts or power-of-two FFT lengths >= 16")
    binary = args.binary.resolve()
    cases = ([("current", "newton8", binary), ("accelerate", "vdsp", binary)] if fft else
             [("current", "wht-classical", binary), ("current", "wht-contracted", binary)])
    if args.baseline:
        cases = [("baseline", method, args.baseline.resolve()) for tag, method, _ in cases
                 if tag == "current"] + cases
    hashes = {tag: hashlib.sha256(exe.read_bytes()).hexdigest() for tag, _, exe in cases}
    manifest = {"record": "manifest", "counter_api": "proc_pid_rusage RUSAGE_INFO_V4",
                "cpu": run("sysctl", "-n", "machdep.cpu.brand_string").strip(),
                "macos": platform.mac_ver()[0], "arch": platform.machine(),
                "workload": args.workload, "sizes": sizes, "trials": args.trials, "binary_sha256": hashes}
    rows = []
    for trial in range(args.trials):
        for n in sizes:
            reps = max(4, (1 << 22) // (n if fft else 256 * n))
            for k in range(len(cases)):
                tag, method, exe = cases[(trial + k) % len(cases)]
                worker = json.loads(run(exe, method, str(n), str(reps)))
                rows.append({"record": "process", "build": tag, "trial": trial} | worker)
    if args.xctrace:
        options = json.loads(run(args.xctrace, "record", "--template", "CPU Counters",
                                 "--show-recording-options"))
        cpu = options["CPU Counters"]
        cpu["selectedCountingMode"] = {"analysisMode": "bottleneck", "countingMode": "l1d_miss_sampling"}
        cpu["selectedCountingModeDisplayName"] = "L1D Miss Sampling"
        for n in args.trace_sizes or sizes:
            for tag, method, exe in cases:
                times = [r["elapsed_ns"] / r["reps"] for r in rows
                         if r["record"] == "process" and r["build"] == tag and r["method"] == method
                         and r["n" if fft else "rows"] == n]
                reps = max(1, round(600_000_000 / statistics.median(times)))
                rows.append({"record": "l1d", "build": tag}
                            | trace(args.xctrace, exe, method, n, reps, options))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w") as output:
        for row in [manifest, *rows]:
            print(json.dumps(row, separators=(",", ":")), file=output)


if __name__ == "__main__":
    main()
