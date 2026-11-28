"""Exact cyclic order-three check over Q(w), w²+w+1=0. Standard library only."""
from fractions import Fraction
import json


def element(a=0, b=0):
    return Fraction(a), Fraction(b)


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def mul(x, y):
    a, b = x
    c, d = y
    return a*c - b*d, a*d + b*c - b*d


def inverse(x):
    a, b = x
    norm = a*a - a*b + b*b
    return (a-b)/norm, -b/norm


ZERO, ONE, ROOT = element(), element(1), element(0, 1)


def newton(values):
    n = len(values)
    assert n == 3
    h, kernel, mid = [ONE], [ONE], [ONE]
    q_power = sign_power = ONE
    for _ in range(1, n):
        sign_power = mul(element(-1), mul(sign_power, q_power))
        q_power = mul(q_power, ROOT)
        h.append(mul(h[-1], add(ONE, mul(element(-1), q_power))))
        kernel.append(inverse(h[-1]))
        mid.append(mul(kernel[-1], sign_power))

    def lower(row):
        out = []
        for i in range(n):
            value = ZERO
            for j in range(i+1):
                value = add(value, mul(row[j], kernel[i-j]))
            out.append(value)
        return out

    row = [mul(v, d) for v, d in zip(values, h)]
    row = lower(row[::-1])[::-1]
    row = lower([mul(v, d) for v, d in zip(row, mid)])
    return [mul(v, d) for v, d in zip(row, h)]


def direct(values):
    # Bucket powers modulo three, then replace w² by -1-w once per output.
    result = []
    for k in range(3):
        sums = [Fraction(0)]*3
        for j, (a, b) in enumerate(values):
            sums[(j*k) % 3] += a
            sums[(j*k+1) % 3] += b
        result.append((sums[0]-sums[2], sums[1]-sums[2]))
    return result


def main():
    assert mul(ROOT, ROOT) == element(-1,-1) and mul(mul(ROOT, ROOT), ROOT) == ONE
    inputs = []
    for i in range(3):
        for v in (ONE, ROOT):
            row = [ZERO]*3
            row[i] = v
            inputs.append(row)
    dense = [element(1, "1/2"), element("-7/3", 2), element(5, "-3/4")]
    for row in [*inputs, [ZERO]*3, dense]:
        assert newton(row) == direct(row)
    print(json.dumps({"field": "Q[w]/(w^2+w+1)", "n": 3, "q_basis_cases": len(inputs),
                      "other_cases": 2, "dense_output": [[str(a),str(b)] for a,b in newton(dense)]}))


if __name__ == "__main__":
    main()
