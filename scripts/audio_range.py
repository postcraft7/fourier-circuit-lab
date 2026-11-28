"""Measure complete four-hop STFT streams and check the waveforms and spectra with Decimal."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import platform
import subprocess
import tempfile

from audio_backend_study import check_accuracy
from audio_reference import write_fixture


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--control", choices=("vdsp", "fftw", "none"),
                        default="vdsp" if platform.system() == "Darwin" else "none",
                        help="optional platform FFT for power-of-two audio (Windows FFTW needs --features fftw)")
    args = parser.parse_args()
    binary = args.binary.resolve()
    cases = [(32, 480, 2), (64, 960, 6), (64, 1000, 3), (64, 2048, 32)]

    def run(mode, method, bits, n, final):
        raw = subprocess.check_output(
            [binary, "--backend-study", mode, method, str(bits), str(n), str(final)],
            text=True, timeout=120)
        return [json.loads(line) for line in raw.splitlines()]

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8") as out, tempfile.TemporaryDirectory() as temp:
        def save(row):
            print(json.dumps(row, separators=(",", ":")), file=out, flush=True)

        save(dict(suite="audio_range", platform=platform.platform(), cases=cases,
                  binary_sha256=sha256(binary.read_bytes()).hexdigest(), processes=4))
        jobs = []
        for bits, n, channels in cases:
            fixture = Path(temp) / f"audio-{bits}-{n}.bin"
            write_fixture(fixture, n, bits)
            methods = ["p5-batch-newton8", "p5-batch-radix2"]
            if n & (n - 1) == 0 and args.control != "none":
                methods.append(args.control)
            for method in methods:
                errors = run("check", method, bits, n, fixture)
                if not check_accuracy(errors, bits):
                    raise ValueError(f"Decimal waveform or spectrum mismatch: {method} {n}")
                save(dict(record="accuracy", bits=bits, n=n, method=method, errors=errors,
                          fixture_sha256=sha256(fixture.read_bytes()).hexdigest()))
                jobs.append((bits, n, channels, method))
        for trial in range(4):
            for bits, n, channels, method in jobs[::1 if trial % 2 == 0 else -1]:
                row, = run("bench", method, bits, n, channels)
                if row["alloc_calls"] != 0 or len(row["blocks_ns"]) != 512:
                    raise ValueError(f"incomplete audio timings: {method} {n}")
                save(dict(record="timing", trial=trial, bits=bits, n=n, channels=channels,
                          method=method, **row))


if __name__ == "__main__":
    main()
