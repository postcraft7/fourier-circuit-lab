"""Compare arithmetic precision on one 128-point Hann-windowed input.

Invoke with the pinned NextFFTlab environment. Rust examples are independent.
"""
from decimal import Decimal, localcontext
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
UPSTREAM = ROOT / "references" / "NextFFTlab"
REVISION = "cf5de0a83461a0df993ef98908bdf969f246dc2f"
N, RATE = 128, 48_000
ONE = (Decimal(1), Decimal(0))
ZERO = (Decimal(0), Decimal(0))


def mul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def inverse(a):
    norm = a[0] ** 2 + a[1] ** 2
    return a[0] / norm, -a[1] / norm


def lift_binary64(value):
    return Decimal.from_float(value.real), Decimal.from_float(value.imag)


def decimal_newton(values, ratio, digits):
    with localcontext() as ctx:
        ctx.prec = digits
        h, c = [ONE], [ONE]
        power = ONE
        for _ in range(1, len(values)):
            c.append(mul(c[-1], (-power[0], -power[1])))
            power = mul(power, ratio)
            h.append(mul(h[-1], (1 - power[0], -power[1])))
        kernel = list(map(inverse, h))

        def toeplitz(row):
            result = []
            for i in range(len(row)):
                re, im = ZERO
                for j in range(i + 1):
                    a, b = mul(row[j], kernel[i - j])
                    re, im = re + a, im + b
                result.append((re, im))
            return result

        scaled = [mul(lift_binary64(x), gain) for x, gain in zip(values, h)]
        upper = toeplitz(scaled[::-1])[::-1]
        middle = [mul(value, mul(coef, inv)) for value, coef, inv in zip(upper, c, kernel)]
        return [complex(*mul(x, gain)) for x, gain in zip(toeplitz(middle), h)]


def main():
    git = ["git", "-C", str(UPSTREAM)]
    actual = subprocess.check_output([*git, "rev-parse", "HEAD"], text=True).strip()
    if actual != REVISION:
        raise ValueError(f"expected NextFFTlab {REVISION}, found {actual}")
    subprocess.run([*git, "diff", "--quiet", "HEAD", "--", "nextfft_lab"], check=True)
    sys.path.insert(0, str(UPSTREAM))
    import numpy as np
    from nextfft_lab.bench_complex_geometric import _ratio, decimal_horner
    from nextfft_lab.complex_geometric import ComplexNewtonPlan

    time = np.arange(N, dtype=np.float64) / RATE
    samples = np.hanning(N) * (np.sin(2 * np.pi * 440 * time)
                              + 0.6 * np.sin(2 * np.pi * 1750 * time))
    ideal_ratio = _ratio(N, 1, "1")
    q = complex(*ideal_ratio)
    rounded_ratio = lift_binary64(q)
    reference, _ = decimal_horner(samples, rounded_ratio)
    ideal, _ = decimal_horner(samples, ideal_ratio)
    ordinary = ComplexNewtonPlan(N, q).evaluate(samples)
    decimal = np.asarray(decimal_newton(samples, rounded_ratio, 40))

    def rel(actual, expected):
        return float(np.linalg.norm(actual - expected) / np.linalg.norm(expected))

    float_error = rel(ordinary, reference)
    decimal_error = rel(decimal, reference)
    ratio_error = rel(reference, ideal)
    assert float_error > 1e12 and decimal_error < 1e-6 and ratio_error < 1e-11
    print(json.dumps({
        "upstream": REVISION, "size": N, "sample_rate": RATE, "hann": "symmetric",
        "frequencies_hz": [440, 1750], "amplitudes": [1, 0.6],
        "q_binary64_hex": [q.real.hex(), q.imag.hex()],
        "reference": "100-digit Horner at the exact binary64 q",
        "relative_l2_binary64_factorization": float_error,
        "relative_l2_decimal40_factorization": decimal_error,
        "relative_l2_q_rounding_only": ratio_error
    }, indent=2))


if __name__ == "__main__":
    main()
