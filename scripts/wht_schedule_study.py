"""Collect independent WHT schedule and square-composition timings on this host."""
import argparse
import hashlib
import json
import os
import platform
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parents[1]


def output(args, root):
    return subprocess.check_output(args, cwd=root, text=True)


def build(root, name):
    rows = output(["cargo", "build", "--release", "--example", name,
                   "--message-format=json"], root)
    return next(Path(row["executable"]) for row in map(json.loads, rows.splitlines())
                if row["reason"] == "compiler-artifact" and row["target"]["name"] == name
                and row.get("executable"))


def source(root, names):
    return {name: hashlib.sha256((root / name).read_bytes()).hexdigest() for name in names}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--previous", type=Path, help="optional checkout of PR #11 for paired fixed-plan timings")
    parser.add_argument("--runs", type=int, default=5)
    parser.add_argument("--out", type=Path, default=ROOT / "target" / "wht-axis-schedules.jsonl")
    args = parser.parse_args()
    if args.runs < 1:
        parser.error("--runs must be positive")
    worker = build(ROOT, "wht_schedule")
    files = ["Cargo.toml", "src/lib.rs", "src/wht_kernel.rs", "examples/wht_schedule.rs"]
    files.extend(p.relative_to(ROOT).as_posix() for p in sorted((ROOT / "src/wht_kernel").glob("*.rs")))
    manifest = dict(suite="manifest", os=platform.platform(), arch=platform.machine(), processor=platform.processor(),
                    rustc=output(["rustc", "-Vv"], ROOT).strip(), rustflags=os.getenv("RUSTFLAGS", ""),
                    sources=source(ROOT, files), fresh_processes=args.runs)
    comparison = None
    if args.previous:
        old = args.previous.resolve()
        comparison = {"parent": (old, build(old, "phase5")), "current": (ROOT, build(ROOT, "phase5"))}
        manifest["previous_commit"] = output(["git", "rev-parse", "HEAD"], old).strip()
        manifest["previous_sources"] = source(old, ["src/wht_kernel.rs", "examples/phase5.rs"])
        manifest["current_phase5_sha256"] = source(ROOT, ["examples/phase5.rs"])["examples/phase5.rs"]

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.out.parent) as temp_dir:
        temp = Path(temp_dir) / "timings.jsonl"
        with temp.open("w", encoding="utf-8") as f:
            def write(data):
                print(json.dumps(data, separators=(",", ":")), file=f)
            write(manifest)
            for run in range(args.runs):
                for row in map(json.loads, output([worker, str(run)], ROOT).splitlines()):
                    write({"suite": "schedule" if "rows" in row else "square", **row})
                if comparison is None:
                    continue
                versions = ["parent", "current"] if run % 2 == 0 else ["current", "parent"]
                methods = ["contracted", "classical"] if run % 2 == 0 else ["classical", "contracted"]
                for version in versions:
                    root, exe = comparison[version]
                    for method in methods:
                        row = json.loads(output([exe, "wht", "v4", method], root))
                        write(dict(suite="previous_512", run=run, version=version, method=method, **row))
        temp.replace(args.out)


if __name__ == "__main__":
    main()
