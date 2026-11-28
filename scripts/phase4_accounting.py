#!/usr/bin/env python3
"""Independent forward-transform ledger for the fixed f=1 square (stdout JSON)."""

import argparse
import csv
import json
from collections import Counter
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
N = 256
LABELS = 4
LANES = 128
W = LABELS * LANES
VOLUME = W * N
QUERIES = 3
CHARGED = ((0, 2), (1, 3), (0, 1), (2, 3))
NEGATIVE = sum(((i & 15) & (i >> 4)).bit_count() % 2 for i in range(N))
CSV_FIELDS = (
    "additions", "subtractions", "multiplications", "halvings",
    "modular_remainders", "modular_corrections", "pair_transforms", "axis_calls",
)
TRAFFIC = ("reads", "writes", "copied", "zeroed", "phase_reads", "permutation_reads")


def product(a, b):
    return [[sum(x * y for x, y in zip(row, column)) for column in zip(*b)]
            for row in a]


def verify_contraction():
    # U = 2T. Indices 0,1,2,3 enumerate the two live address bits.
    u = [[1 - 2 * int(i == (j ^ 3)) for j in range(4)] for i in range(4)]
    squared = product(u, u)
    if any(squared[i][j] != 4 * int(i == j) for i in range(4) for j in range(4)):
        raise ValueError("pair kernel is not involutive after normalization")

    # All three query indices are relabelings. j and aux each contribute a
    # four-coordinate digit pair. The other four bits are common spectators.
    local = range(16)
    swap = [4 * (i % 4) + i // 4 for i in local]
    p = [[int(swap[i] == j) for j in local] for i in local]
    a = [[int(i // 4 == j // 4) * u[i % 4][j % 4] for j in local] for i in local]
    query = [[u[i // 4][j // 4] * u[i % 4][j % 4] for j in local] for i in local]
    free = product(product(a, p), a)
    # Clear the denominator 4 of each two-pair map and 2 of each rectangle.
    for src in range(LABELS):
        for dst in range(LABELS):
            charged = sum(src in labels and dst in labels for labels in CHARGED)
            opposite = int((src in (1, 2)) != (dst in (1, 2)))
            for i in local:
                for j in local:
                    out = swap[i] if dst in (1, 2) else i
                    inp = swap[j] if src in (1, 2) else j
                    combined = charged * query[out][inp] - opposite * free[i][j]
                    if combined != 2 * int(src == dst) * query[i][j]:
                        raise ValueError("local charged/free routing differs from diagonal Q")
    return {
        "field": 998244353, "integer_identity": "(2T)^2=4I",
        "pair_matrix_entries_checked": 16,
        "routing_entries_checked_on_two_active_digit_pairs": LABELS**2 * 16**2,
        "route_result": "delta(source,destination) T_j T_aux",
        "cycle": "Each independent lane traverses Q0,Q1,Q2 once. Distinct digit pairs commute.",
        "reduction": "(T0 Ta)(T1 Ta)(T2 Ta)=T0 T1 T2 Ta, via Ta^2=I",
        "scope": "Binary four-label standard zero-exception template, f=1; A=8.",
    }


class Ledger:
    def __init__(self):
        self.events = []
        self.sections = {"axis": Counter(), "outside_axis": Counter()}

    def event(self, name, section, units, **unit_cost):
        self.events.append({"name": name, "section": section, "units": units,
                            "per_unit": unit_cost})
        counts = self.sections[section]
        for key, amount in unit_cost.items():
            counts[key] += units * amount

    def outside(self, name, units, **cost):
        self.event(name, "outside_axis", units, **cost)

    def pairs(self, calls, factored):
        self.event("four-entry pair fibers", "axis", calls * N // 4, reads=4, writes=4,
                   additions=3 if factored else 7, subtractions=4,
                   multiplications=0 if factored else 4, halvings=1 if factored else 0)
        self.event("pair-to-axis convention", "axis", calls, pair_transforms=1, axis_calls=2)


def exported(counts):
    result = {key: counts[key] for key in CSV_FIELDS + TRAFFIC}
    result["modular_corrections"] = counts["additions"] + counts["subtractions"] + counts["halvings"]
    result["modular_remainders"] = counts["multiplications"]
    return result


def routed(ledger, mode):
    faithful = mode == "faithful"
    depth = 16 if faithful else 4
    # These loop cardinalities cover ALL stages of one batch.
    live = QUERIES * (LANES // depth) * depth
    charged_live = len(CHARGED) * live
    charged = len(CHARGED) * QUERIES * LANES * depth if faithful else charged_live
    identities = LABELS * (LANES // depth) * (depth - QUERIES) * depth
    ledger.outside("clear next stage", depth * VOLUME, writes=1, zeroed=1)
    ledger.outside("copy identity lanes", identities * N, reads=1, writes=1, copied=1)
    ledger.outside("sum charged label pair", charged * N, reads=2, writes=1,
                   additions=1, permutation_reads=1)
    if faithful:
        ledger.outside("charged destinations (two independent updates)", charged_live * N,
                       reads=4, writes=2, additions=2, multiplications=2, permutation_reads=1)
        free = 8 * LANES * depth
        ledger.outside("free first block copy", free * N, reads=1, writes=1, copied=1)
        ledger.outside("free mixed block clear", free * N, writes=1, zeroed=1)
        ledger.outside("active free permuted lanes", 8 * live * N, reads=1, writes=1,
                       copied=1, permutation_reads=1)
        ledger.outside("free destination updates", free * N, reads=2, writes=1,
                       additions=1, multiplications=1)
        ledger.pairs(2 * (charged + free), factored=False)
        return 2 * VOLUME + 2 * LANES * N

    ledger.outside("charged value shared between two destinations", charged_live * N,
                   reads=3, writes=2, additions=2, halvings=1, permutation_reads=1)
    if mode == "compact":
        free = LABELS * live
        ledger.outside("free first row copies", free * N, reads=1, writes=1, copied=1)
        ledger.outside("free permuted label sum", free * N, reads=2, writes=1,
                       additions=1, permutation_reads=1)
        ledger.outside("free destination updates", free * N, reads=2, writes=1,
                       subtractions=1, halvings=1)
        scratch = 2 * VOLUME + 5 * N
    else:
        free = 2 * live
        ledger.outside("free parity sum", free * N, reads=2, writes=1, additions=1)
        ledger.outside("free parity permutation", free * N, reads=1, writes=1,
                       copied=1, permutation_reads=1)
        ledger.outside("free value shared between two destinations", free * N, reads=3,
                       writes=2, subtractions=2, halvings=1)
        scratch = 2 * VOLUME + 2 * N
    ledger.pairs(2 * (charged + free), factored=True)
    return scratch


def schedule(mode):
    ledger = Ledger()
    ledger.outside("canonical input validation (successful)", VOLUME, reads=1)
    if mode == "classical":
        scratch = 0
        ledger.event("butterflies", "axis", W * (N // 2) * 8, additions=1,
                     subtractions=1, reads=2, writes=2)
        ledger.event("binary axes", "axis", 8 * W, axis_calls=1)
    else:
        ledger.outside("input phase and output scaled, swapped phase", VOLUME,
                       reads=2, writes=2, multiplications=1, phase_reads=2)
        ledger.outside("negative sites in both phase maps", 2 * W * NEGATIVE, subtractions=1)
        if mode in ("contracted", "symbolic_diagonal"):
            calls_per_row = 4 if mode == "contracted" else 6
            ledger.pairs(calls_per_row * W, factored=True)
            scratch = N
        else:
            scratch = routed(ledger, mode)
    totals = exported(ledger.sections["axis"] + ledger.sections["outside_axis"])
    return {
        "status": "symbolic evaluation only" if mode == "symbolic_diagonal" else "implemented",
        "axis_calls_per_independent_row": totals["axis_calls"] // W,
        "scratch_bytes": 4 * scratch,
        "input_plus_output_plus_scratch_bytes": 4 * (2 * VOLUME + scratch),
        "plan_table_setup": {
            "phase_bool_entries_written": 0 if mode == "classical" else N,
            "swap_u8_entries_written": 0 if mode == "classical" else QUERIES * N,
            "runtime_field_coefficient_generations": 0,
        },
        "fresh_benchmark_setup": {
            "zero_initialized_u32_slots": scratch + (0 if mode == "classical" else VOLUME),
            "copied_input_u32_slots": VOLUME if mode == "classical" else 0,
        },
        "untimed_reset_copy_u32_slots": VOLUME if mode == "classical" else 0,
        "by_section": {name: exported(counts) for name, counts in ledger.sections.items()},
        "totals": totals,
        "events": ledger.events,
    }


def compare_csv(paths, schedules):
    checked = []
    for path in paths:
        with path.open(newline="") as stream:
            samples = list(csv.DictReader(stream))
        matched = 0
        for row in samples:
            mode = row["mode"]
            if mode == "classical_row":
                continue  # The ledger unit is the fixed batch of 512 independent rows.
            if mode not in schedules or mode == "symbolic_diagonal":
                raise ValueError(f"unrecognized measured schedule {mode!r} in {path}")
            blocks = int(row["blocks"])
            expected = schedules[mode]
            want = {key: expected["totals"][key] * blocks for key in CSV_FIELDS}
            want.update(row_len=N, rows=W * blocks, scratch_bytes=expected["scratch_bytes"],
                        payload_bytes=4 * VOLUME * blocks,
                        reset_copy_bytes=4 * expected["untimed_reset_copy_u32_slots"] * blocks)
            for key, value in want.items():
                if value != int(row[key]):
                    raise ValueError(f"{path.name}: {mode} blocks={blocks}, {key}: {value} != {row[key]}")
            checked.append({"csv": path.name, "mode": mode, "blocks": blocks, "matched": len(want)})
            matched += 1
        if not matched:
            raise ValueError(f"no fixed-batch comparison rows in {path}")
    return checked


def compare_upstream(schedules):
    raw = ROOT / "results/raw"
    python_totals = json.loads((raw / "python-counts.json").read_text())
    checks = []
    for upstream, mode in (("classical", "classical"), ("baseline", "faithful"), ("compact", "compact")):
        path = raw / f"python-{upstream}.json"
        report = json.loads(path.read_text())
        totals = schedules[mode]["totals"]
        counts = report["counts"]
        want = {"axis_calls": totals["axis_calls"]}
        pairs = totals["pair_transforms"]
        if upstream == "classical":
            want["walsh_add_sub"] = totals["additions"] + totals["subtractions"]
        else:
            fibers = pairs * N // 4
            want.update(pair_kernel_calls=pairs, pair_kernel_add_sub=7 * fibers,
                        pair_kernel_multiplications=8 * fibers)
        if (report["size"], report["rows"]) != (N, W):
            raise ValueError(f"{path}: different batch dimensions")
        for field, expected in want.items():
            if counts[field] != expected:
                raise ValueError(f"{path}: {field} differs from derived {expected}")
        archived = python_totals[upstream]
        if archived["axis_calls"] != want["axis_calls"] or archived["pair_list_copies"] != pairs:
            raise ValueError(f"python-counts.json: {upstream} axis count or pair copies differ")
        checks.append({
            "upstream_file": path.name, "rust_schedule": mode, "matched_counts": want,
            "archived_python_totals_file": "python-counts.json",
            "archived_python_counts": archived,
        })
    return checks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", type=Path, action="append", help="benchmark CSV to verify (repeatable)")
    args = parser.parse_args()
    paths = args.csv or [ROOT / "results/raw/rust-release.csv"]
    modes = ("classical", "faithful", "compact", "optimized", "symbolic_diagonal", "contracted")
    schedules = {mode: schedule(mode) for mode in modes}
    print(json.dumps({
        "N": N, "W": W, "fixed_f": 1, "direction": "forward", "negative_phase_sites_per_row": NEGATIVE,
        "conventions": {
            "unit": "One full 512-row call. Inputs are valid canonical residues; reads include validation.",
            "arithmetic": "Rust field-helper invocations, including one modular correction site per add/sub/half and one remainder per mul. Integer work, compile-time constants and CPU instructions use different units.",
            "traffic": "reads/writes count explicit u32 field-array element accesses. copied is a subset of writes for plain (including permuted) payload copies; zeroed is a subset for explicit fill. Values held in loop locals need no array reload. No cache/DRAM inference.",
            "metadata": "phase_reads and permutation_reads count indexed bool/u8 plan table elements only. Scalar register, iterator, bounds, address calculation and fixed topology accesses excluded.",
            "plan": "FixedPlan::new builds one sign table and three swap tables once, even when contracted only uses signs. HALF/NEG_HALF/forward scale are compile-time constants. Init/reset are logical slots outside timed apply.",
            "symbolic_diagonal": "Six pair passes on each prephased row (three Q), before Ta^2 contraction. Setup/traffic assume the same one-row workspace, fixed plan and endpoints as contracted. This intermediate was not run or timed.",
            "python_counts": "Archived Python schedule counts come from pinned nextfft_lab/bench_optimization.py. _pair_query charges three additions + four subtractions and eight multiplications per four-point fiber (including four doublings), plus four remainders. Separate whole-pass source estimates are in results/raw/python-counts.json (scripts/python_counts.py); list copies and Python remainders use their own convention. Axis and pair cardinalities compare directly to the Rust schedule.",
            "gate": "Each T pair call represents two paper axis calls for this template. A classical axis call is one binary axis. No minimum linear-gate count or CPU timing inferred.",
        },
        "algebra": verify_contraction(),
        "checked_csv_rows": compare_csv(paths, schedules),
        "checked_upstream_python": compare_upstream(schedules),
        "schedules": schedules,
    }, indent=2))


if __name__ == "__main__":
    main()
