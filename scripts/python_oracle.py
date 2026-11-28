"""Generate a complete cross-language fixture or profile the audited fixed template."""
import argparse
from array import array
import cProfile
import hashlib
import io
import json
from pathlib import Path
import pstats
from random import Random
import sys
import tracemalloc

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "references" / "NextFFTlab"))
from nextfft_lab.compact_template import compile_compact_square_template
from nextfft_lab.walsh import walsh
from nextfft_lab.exact import P

def serialized(labels):
    values = array("I", (x for block in labels for row in block for x in row))
    if values.itemsize != 4:
        raise RuntimeError("expected 32-bit unsigned ints")
    if sys.byteorder != "little":
        values.byteswap()
    return values.tobytes()

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("fixture", "profile"))
    args = parser.parse_args()
    rng = Random(20261126)
    batch = [[[rng.randrange(P) for _ in range(256)] for _ in range(128)] for _ in range(4)]
    plan = compile_compact_square_template()
    if args.mode == "fixture":
        out = plan.apply(batch)
        assert out == [[walsh(row) for row in block] for block in batch]
        for name, data in (("input", batch), ("output", out)):
            payload = serialized(data)
            path = ROOT / "results" / "raw" / f"python-{name}.u32le"
            path.write_bytes(payload)
            print(path.name, len(payload), hashlib.sha256(payload).hexdigest())
    else:
        profiler = cProfile.Profile()
        profiler.runcall(plan.apply, batch)
        report = io.StringIO()
        pstats.Stats(profiler, stream=report).strip_dirs().sort_stats("tottime").print_stats(15)
        tracemalloc.start()
        result = plan.apply(batch)
        live, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        print(json.dumps({"variant": "compact", "rows": 512, "length": 256,
                          "profile_by_self_time": report.getvalue(),
                          "traced_apply_peak_bytes": peak, "live_output_and_other_bytes": live,
                          "output_sha256": hashlib.sha256(serialized(result)).hexdigest()}, indent=2))

if __name__ == "__main__":
    main()
