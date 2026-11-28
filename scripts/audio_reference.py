"""Generate independent, 70-decimal-digit one-sided DFT and finite-clip WOLA oracles."""
from decimal import Decimal, localcontext
import math
import random
import struct

D = Decimal
RATE = 48_000


def root_table(n):
    if n & (n - 1):
        # Only one sin/cos pair per length. The argument is at most π/2 for WOLA.
        pi = D("3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628")
        angle = -2*pi/n
        squared = -angle*angle
        cosine, sine = D(1), angle
        c, s = cosine, sine
        k = 2
        while True:
            c *= squared / (k*(k-1))
            s *= squared / (k*(k+1))
            old = cosine, sine
            cosine, sine = cosine+c, sine+s
            if old == (cosine, sine):
                break
            k += 2
    else:
        # Start with the exact negative half turn and bisect its angle.
        cosine = D(-1)
        for _ in range(n.bit_length() - 2):
            cosine = ((1 + cosine) / 2).sqrt()
        sine = -(1 - cosine*cosine).sqrt()
    roots = [(D(1), D(0))]
    for _ in range(1, n):
        a, b = roots[-1]
        roots.append((a*cosine - b*sine, b*cosine + a*sine))
    return roots


def fft(values, roots, inverse=False):
    # Out-of-place decimation in frequency. Split sums and rotated differences;
    # the two recursive outputs interleave into natural frequency order.
    def visit(row):
        if len(row) == 1:
            return row
        h = len(row) // 2
        stride = len(roots) // len(row)
        if len(row) % 2:
            # Finish an odd subtransform by its definition, using the global roots.
            result = []
            for k in range(len(row)):
                re, im = D(0), D(0)
                for j, (a, b) in enumerate(row):
                    w, v = roots[(-k if inverse else k)*j*stride % len(roots)]
                    re += a*w - b*v
                    im += a*v + b*w
                result.append((re, im))
            return result
        sums, differences = [], []
        for k in range(h):
            a, b = row[k]
            c, d = row[h+k]
            w, v = roots[(-k if inverse else k)*stride % len(roots)]
            sums.append((a+c, b+d))
            differences.append(((a-c)*w-(b-d)*v, (a-c)*v+(b-d)*w))
        return [x for pair in zip(visit(sums), visit(differences)) for x in pair]

    result = visit(values)
    return [(a/len(result), b/len(result)) for a, b in result] if inverse else result


def rounded(x, bits):
    return float(x) if bits == 64 else struct.unpack("<f", struct.pack("<f", x))[0]


def noise(seed, n):
    rng = random.Random(seed)
    return [rng.uniform(-0.7, 0.7) for _ in range(n)]


def gain(hz):
    def smooth(lo, hi):
        t = max(0, min(1, (hz-lo)/(hi-lo)))
        return t*t*(3-2*t)
    return smooth(200, 380)*(1-smooth(2350, 3200))


def doubles(out, values):
    numbers = list(map(float, values))
    out.write(struct.pack(f"<{len(numbers)}d", *numbers))


def write_fixture(path, n, bits):
    if n < 4 or n % 4 or bits not in (32, 64):
        raise ValueError("expected four equal hops and f32 or f64 precision")
    with localcontext() as ctx, path.open("wb") as out:
        ctx.prec = 70
        roots = root_table(n)
        h = n//4
        length = 7*h+13
        cases = {
            "zero": [0]*n,
            "impulse": [float(j == n//3) for j in range(n)],
            "dc": [0.25]*n,
            "nyquist": [0.25*(-1)**j for j in range(n)],
            "off_bin": [0.6*math.sin(math.tau*13.25*j/n+0.41) for j in range(n)],
            "mixed_levels": [0.9*(-1)**j + 1e-6*math.cos(math.tau*3*j/n) for j in range(n)],
            **{f"noise_{s}": noise(s,n) for s in (11,37,101)}
        }
        out.write(struct.pack("<4sIIII", b"FCL1", n, bits, len(cases), length))
        for name, values in cases.items():
            x = [rounded(v,bits) for v in values]
            decimal_x = list(map(D.from_float, x))
            bins = fft([(v, D(0)) for v in decimal_x], roots)[:n//2+1]
            # Also check the independent FFT against direct sums at separated bins.
            for k in (0, 1, n//7, n//2):
                direct = [sum(v*roots[(j*k)%n][component] for j,v in enumerate(decimal_x))
                          for component in range(2)]
                if any(abs(a-b)>D("1e-58") for a,b in zip(bins[k],direct)):
                    raise ValueError("decimal oracle disagrees with direct DFT")
            out.write(bytes([len(name)])+name.encode("ascii"))
            doubles(out,x)
            doubles(out,(v for z in bins for v in z))

        # Independent offline overlap-add, including both tails of a partial final hop.
        x = [rounded(0.35*math.sin(math.tau*440*i/RATE)+v*0.15,bits)
             for i,v in enumerate(noise(913,length))]
        signal = list(map(D.from_float,x))
        window = [(1-z[0])/2 for z in roots]
        weights = [sum(window[i+k*h]**2 for k in range(4)) for i in range(h)]
        g = [gain(D(min(k,n-k)*RATE)/n) for k in range(n)]
        wave = [D(0)]*length
        magnitudes = []
        for start in range(-3*h,length,h):
            row = [(signal[start+j]*w if 0<=start+j<length else D(0), D(0))
                   for j,w in enumerate(window)]
            bins = fft(row,roots)
            magnitudes.extend((a*a+b*b).sqrt()*(2 if k in (0,n//2) else 4)/n
                              for k,(a,b) in enumerate(bins[:n//2+1]))
            result = fft([(a*w,b*w) for (a,b),w in zip(bins,g)], roots, inverse=True)
            for j in range(max(0,-start),min(n,length-start)):
                wave[start+j] += result[j][0]*window[j]
        doubles(out,x)
        doubles(out,(v/weights[j%h] for j,v in enumerate(wave)))
        doubles(out,magnitudes)
