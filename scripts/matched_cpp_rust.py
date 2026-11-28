"""Build and run the matched Clang / Rust finite-field benchmark."""
import argparse
import csv
import io
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--rounds", type=int, choices=range(1, 5), default=3)
    args = parser.parse_args()
    windows = sys.platform == "win32"
    suffix = ".exe" if windows else ""
    watchdog = "scripts/bounded_windows.py" if windows else "scripts/bounded.py"
    binaries = [f"target/release/examples/matched{suffix}",
                f"target/release/examples/matched-cpp{suffix}"]
    commands = (
        ["cargo", "build", "--locked", "--offline", "--release", "--example", "matched"],
        [os.environ.get("CXX", "clang++") if windows else "clang++", "-std=c++20", "-O3", "-DNDEBUG",
         "-Wall", "-Wextra", "-Werror", *(["-static"] if windows else []),
         "cpp/matched.cpp", "-o", binaries[1]],
    )
    for command in commands:
        print(" ".join(command), file=sys.stderr)
        subprocess.run(command, cwd=ROOT, timeout=60, check=True)
    mode = "--check" if args.check else "--bench"
    writer = csv.writer(sys.stdout, lineterminator="\n")
    if not args.check:
        writer.writerow(["round", "language", "method", "sample",
                         "transform_ns", "prepare_ns", "total_ns"])
    for i in range(1 if args.check else args.rounds):
        for binary in (binaries if i % 2 == 0 else binaries[::-1]):
            result = subprocess.run(
                [sys.executable, watchdog, "--seconds", "60", "--", binary, mode],
                cwd=ROOT, text=True, stdout=subprocess.PIPE, timeout=65, check=True,
            )
            for row in csv.reader(io.StringIO(result.stdout)):
                writer.writerow([i + 1, *row])


if __name__ == "__main__":
    main()
