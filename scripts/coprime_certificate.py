#!/usr/bin/env python3
"""Exact integer checks for the experimental Good--Thomas decomposition.

No floating-point arithmetic, external packages, or randomized checks are used.
For every requested ordered pair, check the whole N-by-N coefficient matrix by
comparing root exponents modulo N. Also check the actual row/column index maps,
their independent CRT inverses, and inverse normalization as a rational number.

This is exhaustive verification of the listed finite maps, not a Lean proof,
verification of compiled Rust, or an IEEE-754 error guarantee. See
docs/UPSTREAM_SOURCES.md for the general algebraic derivation and scope.
"""

import argparse
from fractions import Fraction
from functools import lru_cache
import hashlib
import json
from math import gcd
from pathlib import Path
import re


DEFAULT_FACTORS = (
    (1, 1), (1, 13), (3, 5), (5, 8), (7, 9),
    # The complete ordered factor grid of examples/coprime_study.rs and
    # scripts/upstream_study.py. main() also checks every reversed pair.
    (3, 32),
    (3, 40), (5, 24), (15, 8),
    (3, 80), (15, 16),
    (3, 160), (5, 96), (15, 32),
    (3, 320), (5, 192), (15, 64),
    (7, 144), (9, 112), (16, 63),
    (3, 1600), (25, 192), (75, 64),
)


def require(condition, message):
    """Do not let python -O disable the certificate checks."""
    if not condition:
        raise ValueError(message)


def parse_factors(text):
    try:
        p, q = (int(v) for v in text.lower().replace(":", "x").split("x"))
        require(p > 0 and q > 0, "factors must be positive")
        require(gcd(p, q) == 1, "factors must be coprime")
        return p, q
    except (ValueError, TypeError) as error:
        raise argparse.ArgumentTypeError(f"invalid ordered factors {text!r}: {error}") from error


def crt(a, b, p, q):
    """Independently recover k from k mod p=a and k mod q=b."""
    n = p * q
    return (a * q * pow(q, -1, p) + b * p * pow(p, -1, q)) % n


def first_phase_mismatch(p, q, wrong_output=False):
    """Find a counterexample, including for a bijective but wrong output map."""
    n = p * q
    for r in range(p):
        for s in range(q):
            j = (q * r + p * s) % n
            for k in range(n):
                a, b = divmod(k, q) if wrong_output else (k % p, k % q)
                direct = j * k % n
                separated = (q * r * a + p * s * b) % n
                if direct != separated:
                    return {"r": r, "s": s, "j": j, "k": k,
                            "direct_exponent": direct, "separated_exponent": separated}
    return None


def verify_pair(p, q):
    require(p > 0 and q > 0 and gcd(p, q) == 1, "positive coprime factors required")
    n = p * q
    # These layouts match CoprimePlan: input rows are indexed r*q+s;
    # each transformed column scatters using output_index[b*p+a].
    input_index = [(q * r + p * s) % n for r in range(p) for s in range(q)]
    output_index = [None] * n
    for k in range(n):
        slot = (k % q) * p + k % p
        require(output_index[slot] is None, f"output index collision for {p}x{q}")
        output_index[slot] = k
    require(sorted(input_index) == list(range(n)), f"input map is not bijective for {p}x{q}")
    require(sorted(output_index) == list(range(n)), f"output map is not bijective for {p}x{q}")

    for j in range(n):
        r = j * pow(q, -1, p) % p
        s = j * pow(p, -1, q) % q
        require(input_index[r * q + s] == j, "independent input CRT inverse mismatch")
    for a in range(p):
        for b in range(q):
            k = output_index[b * p + a]
            require(k == crt(a, b, p, q), "independent output CRT inverse mismatch")

    # Enumerate every input/output coefficient. This deliberately does not
    # replace k by the unreduced k on the right: the child transforms receive
    # a=k mod p and b=k mod q, so the actual frequency correspondence is checked.
    residues = [(k % p, k % q) for k in range(n)]
    checked = 0
    for r in range(p):
        qr = q * r
        for s in range(q):
            ps = p * s
            j = input_index[r * q + s]
            for k, (a, b) in enumerate(residues):
                if (j * k) % n != (qr * a + ps * b) % n:
                    raise ValueError(f"phase mismatch at p={p},q={q},r={r},s={s},k={k}")
                checked += 1
    require(checked == n * n, "incomplete coefficient enumeration")
    norm = Fraction(1, p) * Fraction(1, q)
    require(norm == Fraction(1, n), "inverse normalization mismatch")

    negative = None
    if p > 1 and q > 1:
        negative = first_phase_mismatch(p, q, wrong_output=True)
        require(negative is not None, "deliberately wrong output map escaped detection")
    return {
        "p": p, "q": q, "n": n,
        "input_index_bijection": True, "output_index_bijection": True,
        "independent_crt_inverse_entries": 2 * n,
        "coefficient_exponents_verified": checked,
        "inverse_phase": "same congruence with both exponents negated",
        "inverse_normalization": str(norm),
        "wrong_row_major_output_counterexample": negative,
    }


def baseline_model():
    """Read and guard the ordinary planner rules used in a limited cost model.

    Count only Mixed::merge cross-factor complex-product SITES recursively.
    Power-of-two transforms and fixed codelets are opaque leaves. Their own
    arithmetic/twiddles are excluded, so this is not a total FFT operation count.
    """
    root = Path(__file__).resolve().parents[1]
    length_path = root / "src/kernels/length.rs"
    columns_path = root / "src/kernels/columns.rs"
    length_source = length_path.read_text()
    columns_source = columns_path.read_text()
    fixed_match = re.search(
        r"fn coprime_length\(n: usize\) -> bool\s*\{\s*matches!\(n,\s*([^)]*)\)",
        columns_source,
    )
    require(fixed_match is not None, "update the cost model: coprime_length changed")
    fixed = tuple(int(v.strip()) for v in fixed_match.group(1).split("|"))
    require("[3, 5, 7, 2].into_iter().find(|&r| n.is_multiple_of(r))" in length_source,
            "update the cost model: mixed-radix selection changed")
    require("if n <= 7" in length_source and "matches!(n, 11 | 13 | 17)" in length_source,
            "update the cost model: short-transform selection changed")
    require("for r in 1..radix" in length_source and "(0..m).map" in length_source,
            "update the cost model: mixed twiddle table construction changed")

    @lru_cache(maxsize=None)
    def mixed_sites(n):
        if n in fixed or n <= 7 or n in (11, 13, 17) or (n & (n - 1)) == 0:
            return 0
        for radix in (3, 5, 7, 2):
            if n % radix == 0:
                m = n // radix
                return (radix - 1) * m + radix * mixed_sites(m)
        raise ValueError(f"cost model deliberately excludes convolution fallback at N={n}")

    metadata = {
        "counted": "recursive Mixed::merge cross-factor complex-product sites",
        "excluded": "power-of-two internals, fixed-codelet arithmetic, and convolution fallback",
        "includes": "unity and special roots; not real multiplies, FMAs, or CPU instructions",
        "fixed_coprime_leaves": fixed,
        "mixed_radix_priority": [3, 5, 7, 2],
        "source_sha256": {
            str(path.relative_to(root)): hashlib.sha256(path.read_bytes()).hexdigest()
            for path in (length_path, columns_path)
        },
    }
    return mixed_sites, metadata


def cost_record(p, q, mixed_sites):
    n = p * q
    baseline = mixed_sites(n)
    children = p * mixed_sites(q) + q * mixed_sites(p)
    return {
        "matched_outer_p_cooley_tukey_sites": (p - 1) * q,
        "coprime_outer_sites": 0,
        "baseline_recursive_mixed_sites": baseline,
        "coprime_children_recursive_mixed_sites": children,
        "net_mixed_sites_removed": baseline - children,
        "own_logical_complex_payload_elements": 6 * n,
        "own_workspace_complex_elements_by_layout": {"compact": n + p, "batched": 2 * n},
        "index_map_usize_elements": 2 * n,
        "payload_scope": "gather + column gather + output scatter; excludes children and index loads",
    }


def negative_noncoprime(p, q):
    require(gcd(p, q) > 1, "negative-control factors must not be coprime")
    n = p * q
    seen = {}
    collision = None
    for r in range(p):
        for s in range(q):
            j = (q * r + p * s) % n
            if j in seen and collision is None:
                collision = {"j": j, "first_pair": seen[j], "second_pair": [r, s]}
            seen[j] = [r, s]
    require(collision is not None and len(seen) < n, "noncoprime negative control not detected")
    return {"p": p, "q": q, "gcd": gcd(p, q), "n": n,
            "unique_input_indices": len(seen), "collision": collision}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--factor", action="append", type=parse_factors, metavar="PxQ",
                        help="replace the default factor list; may be repeated")
    parser.add_argument("--no-reversals", action="store_true",
                        help="check only the supplied order, instead of both orders")
    parser.add_argument("--max-coefficients", type=int, default=25_000_000,
                        help="per-pair exhaustive-check limit (default permits N=4800)")
    parser.add_argument("--skip-cost-model", action="store_true",
                        help="only check algebra; permits factors outside the ordinary-plan model")
    parser.add_argument("--output", type=Path, help="also write the same JSON report to this file")
    args = parser.parse_args()
    pairs = list(args.factor or DEFAULT_FACTORS)
    if not args.no_reversals:
        pairs += [(q, p) for p, q in pairs]
    pairs = list(dict.fromkeys(pairs))
    for p, q in pairs:
        require((p * q) ** 2 <= args.max_coefficients,
                f"{p}x{q} exceeds the exhaustive limit; no sampled certificate is emitted")
    mixed_sites, metadata = (None, None) if args.skip_cost_model else baseline_model()
    rows = []
    for p, q in pairs:
        row = verify_pair(p, q)
        if mixed_sites is not None:
            row["structural_cost"] = cost_record(p, q, mixed_sites)
        rows.append(row)
    report = {
        "schema": "coprime-exact-certificate-v1",
        "arithmetic": "unbounded Python integers and Fraction; no floating point",
        "scope": "listed finite index maps and all N^2 root-exponent coefficients",
        "not_verified": ["Lean kernel", "compiled Rust implementation", "IEEE-754 error bounds"],
        "input_map": "input_index[r*q+s] = (q*r+p*s) mod N",
        "output_map": "output_index[(k mod q)*p+(k mod p)] = k",
        "phase_identity": "j*k = q*r*(k mod p)+p*s*(k mod q) (mod N)",
        "ordered_factor_pairs": len(rows),
        "total_coefficient_exponents_verified": sum(v["coefficient_exponents_verified"] for v in rows),
        "total_crt_inverse_entries": sum(v["independent_crt_inverse_entries"] for v in rows),
        "wrong_output_negative_controls_detected": sum(
            v["wrong_row_major_output_counterexample"] is not None for v in rows),
        "noncoprime_negative_controls": [negative_noncoprime(p, q) for p, q in ((4, 8), (6, 10), (3, 9))],
        "cost_model": metadata,
        "cases": rows,
    }
    encoded = json.dumps(report, indent=2, sort_keys=True) + "\n"
    if args.output is not None:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(encoded)
    print(encoded, end="")


if __name__ == "__main__":
    main()
