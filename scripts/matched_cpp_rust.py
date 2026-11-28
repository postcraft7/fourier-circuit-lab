"""Build and run the matched Apple-Clang / Rust finite-field benchmark."""
import argparse
import csv
import io
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--rounds", type=int, choices=range(1, 5), default=3)
    args = parser.parse_args()
    commands = (
        ["cargo", "build", "--locked", "--offline", "--release", "--example", "matched"],
        ["clang++", "-std=c++20", "-O3", "-DNDEBUG", "-Wall", "-Wextra", "-Werror",
         "cpp/matched.cpp", "-o", "target/release/examples/matched-cpp"],
    )
    for command in commands:
        print(" ".join(command), file=sys.stderr)
        subprocess.run(command, cwd=ROOT, timeout=60, check=True)
    binaries = ["target/release/examples/matched", "target/release/examples/matched-cpp"]
    mode = "--check" if args.check else "--bench"
    writer = csv.writer(sys.stdout, lineterminator="\n")
    if not args.check:
        writer.writerow(["round", "language", "method", "sample",
                         "transform_ns", "prepare_ns", "total_ns"])
    for i in range(1 if args.check else args.rounds):
        for binary in (binaries if i % 2 == 0 else binaries[::-1]):
            result = subprocess.run(
                [sys.executable, "scripts/bounded.py", "--seconds", "60", "--", binary, mode],
                cwd=ROOT, text=True, stdout=subprocess.PIPE, timeout=65, check=True,
            )
            for row in csv.reader(io.StringIO(result.stdout)):
                writer.writerow([i + 1, *row])


if __name__ == "__main__":
    main()
