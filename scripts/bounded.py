"""Run one single-process experiment with a wall deadline and a macOS RSS guard."""
import argparse
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
LIMIT_KIB = 900 * 1024  # reserve 124 MiB ahead of the 1 GiB experiment budget

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seconds", type=int, required=True)
    parser.add_argument("--cwd", type=Path, default=ROOT)
    parser.add_argument("--output", type=Path)
    parser.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    if args.seconds < 1 or len(args.command) < 2 or args.command[0] != "--":
        parser.error("use --seconds S [--output PATH] -- COMMAND ...")
    tmp = ROOT / ".tmp"
    tmp.mkdir(exist_ok=True)
    env = {**os.environ, "TMPDIR": str(tmp), "PYTHONDONTWRITEBYTECODE": "1",
           "OPENBLAS_NUM_THREADS": "1", "VECLIB_MAXIMUM_THREADS": "1",
           "OMP_NUM_THREADS": "1", "PYTEST_DISABLE_PLUGIN_AUTOLOAD": "1"}
    stream = args.output.open("wb") if args.output else None
    try:
        with subprocess.Popen(args.command[1:], stdout=stream, cwd=args.cwd,
                              env=env, start_new_session=True) as process:
            deadline = time.monotonic() + args.seconds
            peak = 0
            try:
                while process.poll() is None:
                    if time.monotonic() >= deadline:
                        raise TimeoutError(f"{args.seconds}s wall deadline")
                    sample = subprocess.run(["/bin/ps", "-o", "rss=", "-p", str(process.pid)],
                                            capture_output=True, text=True, timeout=3)
                    if sample.returncode == 0:
                        peak = max(peak, int(sample.stdout.strip()))
                        if peak >= LIMIT_KIB:
                            raise MemoryError(f"RSS reached {peak} KiB")
                    elif process.poll() is None:
                        raise RuntimeError("RSS sampling failed")
                    time.sleep(.10)
            finally:
                if process.poll() is None:
                    os.killpg(process.pid, signal.SIGKILL)
                    process.wait()
                print(f"sampled_peak_kib={peak} exit={process.returncode}", file=sys.stderr)
            return process.returncode
    finally:
        if stream:
            stream.close()

if __name__ == "__main__":
    raise SystemExit(main())
