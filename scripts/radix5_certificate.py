"""Exact radix-five linear-map certificates and source-level DAG costs.

Uses only Python's standard library. Q[z]/Phi_20(z), with
Phi_20(z) = z^8-z^6+z^4-z^2+1, contains i and the fifth roots.
Every entry of each 10-by-10 real linear map is compared exactly with the
DFT; checking a basis here is exhaustive because the recipes are linear.
This verifies the stated algebra, not Rust compilation or IEEE rounding.
"""
from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
import hashlib
import json
from pathlib import Path


@dataclass(frozen=True)
class Field:
    coefficients: tuple[Fraction, ...]

    @staticmethod
    def scalar(value=0):
        return Field((Fraction(value),) + (Fraction(0),) * 7)

    def __add__(self, other):
        if not isinstance(other, Field):
            other = Field.scalar(other)
        return Field(tuple(a + b for a, b in zip(self.coefficients, other.coefficients)))

    __radd__ = __add__

    def __neg__(self):
        return Field(tuple(-x for x in self.coefficients))

    def __sub__(self, other):
        return self + (-other if isinstance(other, Field) else -Fraction(other))

    def __mul__(self, other):
        if not isinstance(other, Field):
            other = Field.scalar(other)
        result = [Fraction(0)] * 15
        for j, a in enumerate(self.coefficients):
            for k, b in enumerate(other.coefficients):
                result[j + k] += a * b
        # z^8 = z^6-z^4+z^2-1; reduce highest degrees first.
        for degree in range(14, 7, -1):
            value = result[degree]
            for delta, sign in ((2, 1), (4, -1), (6, 1), (8, -1)):
                result[degree - delta] += sign * value
        return Field(tuple(result[:8]))

    __rmul__ = __mul__

    def __pow__(self, exponent):
        if exponent < 0:
            raise ValueError("negative powers must use the known root period")
        result, value = ONE, self
        while exponent:
            if exponent & 1:
                result = result * value
            exponent //= 2
            value = value * value
        return result

    def encoded(self):
        return [str(x) for x in self.coefficients]


ZERO, ONE = Field.scalar(), Field.scalar(1)
Z = Field((Fraction(0), Fraction(1)) + (Fraction(0),) * 6)
I = Z ** 5
W = Z ** 16  # exp(-2*pi*i/5)
C1, C2 = (Z ** 4 + Z ** 16) * Fraction(1, 2), (Z ** 8 + Z ** 12) * Fraction(1, 2)
S1 = (Z ** 4 - Z ** 16) * (-I) * Fraction(1, 2)
S2 = (Z ** 8 - Z ** 12) * (-I) * Fraction(1, 2)


@dataclass
class Node:
    kind: str
    parents: tuple[int, ...]
    form: tuple[Field, ...]
    depth: int
    constant: Field | None = None


class Dag:
    def __init__(self):
        self.nodes = [Node("input", (), tuple(ONE if k == j else ZERO for k in range(10)), 0)
                      for j in range(10)]

    def operation(self, kind, a, b=None, constant=None):
        left = self.nodes[a]
        parents = (a,) if b is None else (a, b)
        if kind == "mul":
            form = tuple(value * constant for value in left.form)
        elif kind == "neg":
            form = tuple(-value for value in left.form)
        elif kind == "add":
            form = tuple(x + y for x, y in zip(left.form, self.nodes[b].form))
        else:
            assert kind == "sub"
            form = tuple(x - y for x, y in zip(left.form, self.nodes[b].form))
        self.nodes.append(Node(kind, parents, form, 1 + max(self.nodes[p].depth for p in parents), constant))
        return len(self.nodes) - 1

    def add(self, a, b):
        return tuple(self.operation("add", x, y) for x, y in zip(a, b))

    def sub(self, a, b):
        return tuple(self.operation("sub", x, y) for x, y in zip(a, b))

    def scale(self, a, constant):
        return tuple(self.operation("mul", x, constant=constant) for x in a)

    def minus_i(self, a):
        return a[1], self.operation("neg", a[0])

    def metrics(self, outputs):
        output_ids = [node for pair in outputs for node in pair]
        remaining = Counter(p for node in self.nodes for p in node.parents)
        remaining.update(output_ids)  # all outputs retained to final output sink
        live = {j for j in range(10) if remaining[j]}
        peak = len(live)
        for j, node in enumerate(self.nodes[10:], 10):
            # Count the destination before freeing final-use operands. This is
            # an explicit conservative SSA schedule, not register allocation.
            if remaining[j]:
                live.add(j)
            peak = max(peak, len(live))
            for parent in node.parents:
                remaining[parent] -= 1
                if remaining[parent] == 0:
                    live.discard(parent)
        counts = Counter(node.kind for node in self.nodes)
        return {
            "real_multiplications": counts["mul"],
            "real_additions_subtractions": counts["add"] + counts["sub"],
            "unary_sign_changes": counts["neg"],
            "unit_operation_depth": max(self.nodes[j].depth for j in output_ids),
            "peak_live_scalar_values": peak,
            "dag_operation_nodes_including_signs": len(self.nodes) - 10,
        }


def recipe(method, corruption=None):
    dag = Dag()
    # These deliberately invalid variants exercise the independent oracle.
    s1 = S1 + Fraction(1, 1024) if corruption == "coefficient" else S1
    a, b, c, d, e = [(2*j, 2*j+1) for j in range(5)]
    p, q = dag.add(b, e), dag.add(c, d)
    u, v = dag.minus_i(dag.sub(b, e)), dag.minus_i(dag.sub(c, d))
    if method == "current":
        h1 = dag.add(a, dag.add(dag.scale(p, C1), dag.scale(q, C2)))
        h2 = dag.add(a, dag.add(dag.scale(p, C2), dag.scale(q, C1)))
        t1 = dag.add(dag.scale(u, s1), dag.scale(v, S2))
        t2 = dag.sub(dag.scale(u, S2), dag.scale(v, s1))
        dc = dag.add(a, dag.add(p, q))
    else:
        total = dag.add(p, q)
        base = dag.add(a, dag.scale(total, Field.scalar(Fraction(-1, 4))))
        delta = dag.scale(dag.sub(p, q), (C1-C2) * Fraction(1, 2))
        h1, h2 = dag.add(base, delta), dag.sub(base, delta)
        if method == "cosine_factored":
            t1 = dag.add(dag.scale(u, s1), dag.scale(v, S2))
            t2 = dag.sub(dag.scale(u, S2), dag.scale(v, s1))
        else:
            assert method == "winograd"
            shared = dag.scale(dag.add(u, v), S2)
            t1 = dag.add(shared, dag.scale(u, s1-S2))
            t2 = dag.add(shared, dag.scale(v, -(s1+S2)))
        dc = dag.add(a, total)
    output = [dc, dag.add(h1, t1), dag.add(h2, t2), dag.sub(h2, t2), dag.sub(h1, t1)]
    if corruption == "sign":
        output[1] = dag.sub(h1, t1)
    return dag, output


def expected_matrix():
    result = []
    for k in range(5):
        real, imag = [], []
        for j in range(5):
            root = W ** ((j*k) % 5)
            reflected = W ** ((-j*k) % 5)
            cosine = (root + reflected) * Fraction(1, 2)
            sine = (root - reflected) * (-I) * Fraction(1, 2)
            real.extend((cosine, -sine))
            imag.extend((sine, cosine))
        result.extend((tuple(real), tuple(imag)))
    return result


def certificate(include_matrix=False):
    def require(condition, message):
        if not condition:
            raise ArithmeticError(message)

    require(Z ** 20 == ONE and I * I == -ONE and W ** 5 == ONE and W != ONE, "root identities")
    require(C1+C2 == Field.scalar(Fraction(-1, 2)), "cosine sum")
    require((C1-C2) * (C1-C2) == Field.scalar(Fraction(5, 4)), "cosine difference")
    expected = expected_matrix()
    records = []
    for method in ("current", "cosine_factored", "winograd"):
        dag, output = recipe(method)
        matrix = [dag.nodes[j].form for pair in output for j in pair]
        require(matrix == expected, f"{method}: incorrect linear map")
        # A negative control prevents a checker that only compares a recipe
        # with itself from silently accepting an incorrect output order.
        wrong = matrix.copy()
        wrong[2], wrong[4] = wrong[4], wrong[2]
        require(wrong != expected, f"{method}: output-order corruption went undetected")
        for corruption in ("coefficient", "sign"):
            corrupt_dag, corrupt_output = recipe(method, corruption)
            bad_matrix = [corrupt_dag.nodes[j].form for pair in corrupt_output for j in pair]
            require(bad_matrix != expected, f"{method}: {corruption} corruption went undetected")
        records.append({"variant": method, "exact_coefficients_checked": 100,
                        "equivalent": True, "negative_controls_rejected": ["output_order", "coefficient", "sign"],
                        **dag.metrics(output)})
    root = Path(__file__).resolve().parents[1]
    source = root / "src/kernels/radix5_experiment.rs"
    result = {
        "schema": "radix5-algebra-v1",
        "field": "Q[z]/(z^8-z^6+z^4-z^2+1)",
        "forward_root": "z^16, z=exp(i*pi/10)",
        "linear_map": "10x10 real representation of a 5x5 complex DFT",
        "claim": "Exact algebraic identity; not an IEEE-754 or Rust compiler proof",
        "cost_model": "Real scalar mul/add/sub; unary signs separate; no loads, stores, constants, or inverse normalization",
        "liveness_model": "Source construction order, inputs and retained outputs included, constants excluded; allocate result before releasing final-use operands",
        "production_default_changed": False,
        "rust_source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        "baseline_leaf_source_sha256": hashlib.sha256((root / "src/kernels/leaf.rs").read_bytes()).hexdigest(),
        "variants": records,
    }
    if include_matrix:
        result["matrix"] = [[value.encoded() for value in row] for row in expected]
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matrix", action="store_true", help="include all exact coefficient vectors")
    parser.add_argument("--output", type=Path, help="write JSON certificate as well as printing it")
    args = parser.parse_args()
    result = json.dumps(certificate(args.matrix), indent=2) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(result, encoding="utf-8")
    print(result, end="")


if __name__ == "__main__":
    main()
