"""Normalize the pinned four-label pencil over F_p; allocate no Fourier tensors."""
from collections import Counter, defaultdict
import json
from pathlib import Path
from time import perf_counter_ns
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
UPSTREAM = ROOT / "references" / "NextFFTlab"
PIN = "cf5de0a83461a0df993ef98908bdf969f246dc2f"
AUX = 3


def swap(mask, j):
    difference = ((mask >> AUX) ^ (mask >> j)) & 1
    return mask ^ (difference << AUX) ^ (difference << j)


def normalize(word, j):
    """Return (mask, swap) for T_mask S^swap; word is in execution order."""
    mask = 0
    permuted = False
    for operation in word:
        if operation == "swap":
            mask = swap(mask, j)
            permuted = not permuted
        else:
            # Distinct bit-pair operators commute. Each squares to the identity.
            mask ^= 1 << operation
    return mask, permuted


def check_involution(p):
    half = pow(2, -1, p)
    matrix = [[(half - int(j == (i ^ 3))) % p for j in range(4)] for i in range(4)]
    for i in range(4):
        for j in range(4):
            assert sum(matrix[i][k] * matrix[k][j] for k in range(4)) % p == int(i == j)


def reduce_labels(plan, j, p):
    paths = defaultdict(Counter)
    # Actual permutation and charged weights are read from the pinned plan.
    for i, mapped in enumerate(plan.routing.permutations[j]):
        assert mapped == swap(i & 15, j) | (swap(i >> 4, j) << 4)
    for rect in plan.routing.rectangles:
        for source in rect.sources:
            for dest in rect.destinations:
                if rect.charged:
                    word = (["swap"] if source in (1, 2) else []) + [j, AUX]
                    if dest in (1, 2):
                        word.append("swap")
                else:
                    word = [AUX, "swap", AUX]
                paths[source, dest][normalize(word, j), rect.weight % p] += 1
    diagonals = {}
    cancelled = 0
    path_count = 0
    weighted_terms = 0
    reduced_weight_slots = 0
    for source in range(4):
        for dest in range(4):
            terms = Counter()
            signed_paths = paths[source, dest]
            weighted_terms += len(signed_paths)
            for (normal, weight), count in signed_paths.items():
                terms[normal] += weight * count
                path_count += count
            reduced_weight_slots += len(terms)
            reduced = {normal: weight % p for normal, weight in terms.items() if weight % p}
            if source == dest:
                mask = (1 << j) | (1 << AUX)
                assert reduced == {(mask, False): 1}
                diagonals[source] = mask
            else:
                assert not reduced
                cancelled += bool(signed_paths)
    return diagonals, {"query": j, "paths_before_combining": path_count,
                       "weighted_coefficient_updates": weighted_terms,
                       "distinct_coefficient_sums": reduced_weight_slots,
                       "opposite_label_blocks_cancelled": cancelled, "diagonal_blocks": len(diagonals)}


def main():
    revision = subprocess.check_output(["git", "-C", str(UPSTREAM), "rev-parse", "HEAD"], text=True).strip()
    if revision != PIN:
        raise ValueError(f"unexpected reference revision {revision}")
    subprocess.run(["git", "-C", str(UPSTREAM), "diff", "--quiet", "HEAD", "--", "nextfft_lab"], check=True)
    sys.path.insert(0, str(UPSTREAM))
    from nextfft_lab.compact_template import compile_compact_square_template
    from nextfft_lab.exact import P

    before_plan = perf_counter_ns()
    plan = compile_compact_square_template()
    prepared = perf_counter_ns()
    check_involution(P)
    normal_forms = [reduce_labels(plan, j, P) for j in range(3)]
    edges = {}
    for kind, group in enumerate(plan.edges):
        for dest, source, coeff in group:
            assert coeff == 1 and source not in edges
            edges[source] = dest, kind
    assert len(edges) == plan.rows_per_label == 128
    final_masks = Counter()
    pair_calls_before_folding = 0
    for label in range(4):
        for start in range(plan.rows_per_label):
            mask, lane = 0, start
            for _ in range(plan.stages):
                lane, kind = edges[lane]
                if kind:
                    term = normal_forms[kind-1][0][label]
                    pair_calls_before_folding += term.bit_count()
                    mask ^= term
            assert lane == start and mask == 0b1111
            final_masks[mask] += 1
    before = 2 * pair_calls_before_folding
    after = 2 * sum(mask.bit_count() * count for mask, count in final_masks.items())
    width = sum(final_masks.values())
    audit_ns = perf_counter_ns() - prepared
    return {"upstream_plan_build_ns": prepared - before_plan, "symbolic_audit_ns": audit_ns,
            "revision": PIN, "p": P, "f": 1, "A": 8, "W": width, "stages": plan.stages,
            "queries": [entry[1] for entry in normal_forms],
            "unit_pencil_edges_per_label": len(edges), "four_step_closed_rows": width,
            "surviving_pair_masks": dict(final_masks), "axis_calls_after_label_cancellation": before,
            "axis_calls_after_auxiliary_folding": after, "sigma_over_W": after / width,
            "strictly_below_A": after < 8 * width}


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
