"""Compare measured image strategies under a numerical storage budget and kernel reuse count."""
import argparse
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MIB = 1024**2
BATCH_SIZES = (1, 2, 4, 7)


def cost(row, images):
    if images is None:
        return row["reuse_ns"]
    return row["first_ns"] + (images - 1) * row["reuse_ns"]


def faster_batches(candidate, baseline):
    """Inclusive range of positive batch sizes with a strict advantage in the linear model."""
    first_delta = candidate["first_ns"] - baseline["first_ns"]
    warm_delta = candidate["reuse_ns"] - baseline["reuse_ns"]
    if warm_delta < 0:
        first = 1 if first_delta < 0 else 2 + first_delta // (-warm_delta)
        return {"from": first, "through": None}
    if first_delta >= 0:
        return None
    if warm_delta == 0:
        return {"from": 1, "through": None}
    return {"from": 1, "through": (-first_delta + warm_delta - 1) // warm_delta}


def forward_model(candidate, target):
    warm = candidate["reuse_ns"]
    forward = warm * candidate["forward_fraction"]
    other = warm - forward
    available = target["reuse_ns"] - other
    return {
        "forward_ms": forward / 1e6,
        "other_ms": other / 1e6,
        "target_ms": target["reuse_ns"] / 1e6,
        "forward_speedup_to_tie": forward / available if available > 0 else None,
    }


def compare(rows, side, kernel, cap_mib=None, images=None):
    shape = [r for r in rows if (r["side"], r["kernel"]) == (side, kernel)]
    if not shape:
        raise ValueError("shape was not measured; use --list")
    if images is not None and images < 1:
        raise ValueError("batch size must be a positive integer")
    if cap_mib is not None and (not math.isfinite(cap_mib) or cap_mib < 0):
        raise ValueError("memory limit must be finite and nonnegative")

    feasible = [r for r in shape if cap_mib is None or r["explicit_bytes"] <= cap_mib * MIB]
    result = {
        "side": side, "kernel": kernel, "payload_cap_mib": cap_mib, "images": images,
        "ranked": [], "hybrid_vs_conventional": None, "forward_only": None,
    }
    for row in sorted(feasible, key=lambda r: cost(r, images)):
        observed = row["first_ns"] if images == 1 else None
        if images in BATCH_SIZES and "first_batch_ns" in row:
            observed = row["first_batch_ns"][BATCH_SIZES.index(images)]
        result["ranked"].append({
            "method": row["method"], "fft_side": row["fft_side"],
            "cost_ms": cost(row, images) / 1e6,
            "observed_batch_ms": None if observed is None else observed / 1e6,
            "explicit_bytes": row["explicit_bytes"], "rss_peak_bytes": row["rss_peak_bytes"],
        })

    hybrids = [r for r in feasible if r["method"] == "newton8"]
    controls = [r for r in feasible if r["method"] != "newton8"]
    if hybrids and controls:
        hybrid = min(hybrids, key=lambda r: r["reuse_ns"])
        control = min(controls, key=lambda r: r["reuse_ns"])
        # This control always fits when its hybrid does: same geometry, 320 fewer bytes.
        matched = next(r for r in controls
                       if r["method"] == "radix2" and r["fft_side"] == hybrid["fft_side"])
        result["hybrid_vs_conventional"] = {
            "hybrid_side": hybrid["fft_side"], "control": control["method"],
            "control_side": control["fft_side"],
            "hybrid_strictly_faster_batches": faster_batches(hybrid, control),
            "same_side_extra_bytes": hybrid["explicit_bytes"] - matched["explicit_bytes"],
        }
        result["forward_only"] = {
            "vs_best": forward_model(hybrid, control),
            "vs_matched_radix2": forward_model(hybrid, matched),
        }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--list", action="store_true", help="list measured image and kernel sides")
    parser.add_argument("--side", type=int, default=1024)
    parser.add_argument("--kernel", type=int, default=63)
    parser.add_argument("--images", type=int, help="number of images sharing one plan (default: warm ms/image)")
    parser.add_argument("--memory-mib", type=float, help="numerical data cap, including caller I/O")
    parser.add_argument("--json", action="store_true")
    parser.add_argument("--platform", choices=("macos", "windows"), default="macos")
    args = parser.parse_args()
    name = "image-hybrid-windows.json" if args.platform == "windows" else "image-hybrid.json"
    source = ROOT / "results/derived" / name
    rows = json.loads(source.read_text(encoding="utf-8"))["measurements"]
    if args.list:
        for side in sorted({r["side"] for r in rows}):
            print(side, sorted({r["kernel"] for r in rows if r["side"] == side}))
        return
    try:
        result = compare(rows, args.side, args.kernel, args.memory_mib, args.images)
    except ValueError as err:
        parser.error(str(err))

    if args.json:
        print(json.dumps(result, indent=2, allow_nan=False))
        return
    if not result["ranked"]:
        print("No measured implementation fits the specified numerical-payload cap.")
        return

    if args.images is None:
        print("Warm ms/image")
    else:
        print(f"Estimated total ms for {args.images} image(s) sharing a kernel. "
              "Observed cold batches shown when recorded.")
    peak = "peak working set MiB" if args.platform == "windows" else "peak RSS MiB"
    print(f"method        FFT side   cost ms   observed ms   explicit MiB   {peak}")
    width = max(14, len(peak))
    for row in result["ranked"]:
        actual = row["observed_batch_ms"]
        observed = "-" if actual is None else f"{actual:.3f}"
        print(f"{row['method']:<13} {row['fft_side'] or '-':>8} {row['cost_ms']:>9.3f} "
              f"{observed:>13} {row['explicit_bytes'] / MIB:>14.3f} {row['rss_peak_bytes'] / MIB:>{width}.3f}")
    print("Library-private storage contributes to the process peak. Ranking uses matched in-memory output.")
    pair = result["hybrid_vs_conventional"]
    if pair is None:
        return
    interval = pair["hybrid_strictly_faster_batches"]
    label = "none" if interval is None else f"{interval['from']} through {interval['through'] or 'infinity'}"
    print(f"For the fastest warm hybrid (FFT side {pair['hybrid_side']}) versus the fastest warm control "
          f"({pair['control']}, FFT side {pair['control_side'] or '-'}), the model favors the hybrid "
          f"at batch sizes: {label}.")
    for name, model in result["forward_only"].items():
        factor = model["forward_speedup_to_tie"]
        bound = (f"{factor:.2f}x forward speed to tie" if factor is not None
                 else "forward-only improvement cannot reach the target")
        print(f"{name}: {bound}. Retained {model['other_ms']:.3f} ms, target {model['target_ms']:.3f} ms.")


if __name__ == "__main__":
    main()
