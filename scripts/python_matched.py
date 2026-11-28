"""Time the pinned Python plans on the identical Rust fixture and sample protocol."""
import argparse
from array import array
import json
from pathlib import Path
import resource
from statistics import median
import sys
from time import perf_counter_ns

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "references" / "NextFFTlab"))
from nextfft_lab.binary_template import compile_binary_square_template
from nextfft_lab.compact_template import compile_compact_square_template
from nextfft_lab.walsh import walsh

def fixture(name):
    words = array("I")
    with (ROOT / "results" / "raw" / f"python-{name}.u32le").open("rb") as stream:
        words.fromfile(stream, 512 * 256)
    if sys.byteorder != "little":
        words.byteswap()
    return [[words[(128*l+r)*256:(128*l+r+1)*256].tolist()
             for r in range(128)] for l in range(4)]

def classical(batch):
    return [[walsh(row) for row in block] for block in batch]

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("classical", "baseline", "compact"))
    mode = parser.parse_args().mode
    def make_plan():
        if mode == "classical":
            return classical
        if mode == "baseline":
            return compile_binary_square_template().apply
        return compile_compact_square_template().apply
    batch, expected = fixture("input"), fixture("output")
    reuse = make_plan()
    until = perf_counter_ns() + 30_000_000
    while True:
        output = reuse(batch)
        assert output == expected
        del output
        if perf_counter_ns() >= until:
            break
    samples = {"prepare": [], "apply": [], "total": []}
    for _ in range(11):
        start = perf_counter_ns()
        output = reuse(batch)
        samples["apply"].append(perf_counter_ns() - start)
        assert output == expected
        del output
        start = perf_counter_ns()
        fresh = make_plan()
        prepared = perf_counter_ns()
        output = fresh(batch)
        samples["total"].append(perf_counter_ns() - start)
        samples["prepare"].append(prepared - start)
        assert output == expected
        del output, fresh
    print(json.dumps({"variant": mode, "length": 256, "rows": 512, "seed": 20261126,
                      "samples_ns": samples, "median_ns": {k: median(v) for k, v in samples.items()},
                      "max_rss_bytes_darwin": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}, indent=2))

if __name__ == "__main__":
    main()
