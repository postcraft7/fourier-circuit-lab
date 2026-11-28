"""Evaluate necessary call and explicit input-storage bounds without tensor allocation."""
import csv
import json
from math import isqrt
from pathlib import Path

raw = Path(__file__).resolve().parents[1] / "results" / "raw"
with (raw / "rust-release.csv").open() as stream:
    schedules = [row for row in csv.DictReader(stream)
                 if row["blocks"] == "1" and row["mode"] in ("faithful", "compact", "optimized")]
gate = []
for row in schedules:
    axes = int(row["axis_calls"])
    rows = int(row["rows"])
    gate.append({"mode": row["mode"], "A": 8, "W": rows, "sigma": axes,
                 "calls_per_row": axes / rows, "strictly_below_A": axes < 8 * rows})
def window(m):
    ceil_log = (2 * m - 1).bit_length()
    radicand = 2 * m * ceil_log
    margin = 1 + isqrt(radicand - 1)
    return [m // 2 - margin, (m + 1) // 2 + margin]
first = next(m for m in range(3, 64, 2) if window(m)[0] > 0 or window(m)[1] < m)
print(json.dumps({"fixed_f": 1, "schedules": gate, "first_odd_m_with_exceptions": first,
                  "window": window(first), "single_explicit_u32_row_min_bytes": 4 << (2*first),
                  "m9_min_bytes_all_shifts_four_labels": 1 << (3*9+4)}, indent=2))
