"""Source-level forward pass arithmetic, using the pinned upstream schedule counts."""
import json
from pathlib import Path

raw = Path(__file__).resolve().parents[1] / "results" / "raw"
result = {}
for mode in ("classical", "baseline", "compact"):
    report = json.loads((raw / f"python-{mode}.json").read_text())
    counts = report["counts"]
    words = report["rows"] * report["size"]
    pairs = counts.get("pair_kernel_calls", 0)
    if mode == "classical":
        add = sub = counts["walsh_add_sub"] // 2
        mul = 0
        rem = words + add + sub
    else:
        fibers = pairs * report["size"] // 4
        gather = counts["charged_gather_scalar_accumulations"]
        mac = counts["cross_row_mix_mac"] + counts["free_output_scalar_accumulations"]
        # Python compact's _accumulate explicitly multiplies by 1 during gather.
        add = 3 * fibers + mac + gather
        sub = 4 * fibers
        mul = 8 * fibers + mac + (gather if mode == "compact" else 0) + 3 * words
        rem = 4 * fibers + mac + gather + 4 * words
    result[mode] = dict(add=add, sub=sub, mul=mul, remainder=rem,
                        axis_calls=counts["axis_calls"], pair_list_copies=pairs,
                        copied_list_slots=pairs * report["size"])
print(json.dumps(result, indent=2))
