"""Audit all checked-in application evidence without running hardware benchmarks."""
from pathlib import Path
import subprocess
import sys


def main():
    root = Path(__file__).resolve().parents[1]
    scripts = (
        "application_evidence.py",
        "audio_backend_study.py",
        "audio_limits.py",
        "workload_study.py",
        "windows_benchmark.py",
        "image_hybrid_study.py",
    )
    for script in scripts:
        subprocess.run([sys.executable, "-B", root/"scripts"/script, "--check"], cwd=root, check=True)


if __name__ == "__main__":
    main()
