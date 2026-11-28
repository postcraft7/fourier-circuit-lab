"""Small independent spectral and coordinate check for two coded Walsh axes."""
import itertools
import json

P = 998244353
# The change of basis mixes the two independent input rows at every address.
ENCODE = ((1, 2), (2, 3))
DECODE = ((P - 3, 2), (2, P - 1))


def mix(matrix, rows):
    return [[(a * x + b * y) % P for x, y in zip(*rows)] for a, b in matrix]


def plusminus(i, j):
    return 1 - 2 * ((i & j).bit_count() % 2)


def direct(row):
    return [sum(plusminus(i, j) * x for j, x in enumerate(row)) % P
            for i in range(len(row))]


def encoded_axis(rows, axis, lane, side):
    # Encode/decode explicitly, including the unchanged spectator lane.
    coded = mix(ENCODE, rows)
    target = coded[lane].copy()
    for x, y in itertools.product(range(side), repeat=2):
        if axis == 0:
            target[x + side * y] = sum(plusminus(x, i) * coded[lane][i + side * y]
                                       for i in range(side)) % P
        else:
            target[x + side * y] = sum(plusminus(y, i) * coded[lane][x + side * i]
                                       for i in range(side)) % P
    coded[lane] = target
    return mix(DECODE, coded)


def tensor(left, right):
    return [a * b % P for a in left for b in right]


def check(f, root):
    side = 1 << f
    eigens = {}
    for sign in (1, -1):
        vec = [1, (sign * root - 1) % P]
        for _ in range(1, f):
            vec = tensor(vec, [1, root - 1])
        eigenvalue = sign * pow(root, f, P) % P
        assert direct(vec) == [eigenvalue * x % P for x in vec]
        eigens[sign] = eigenvalue
    gap = (eigens[1] - eigens[-1]) * eigens[1] % P
    assert gap * gap % P  # determinant of target mode difference gap * I_2

    n = side * side
    cases = [[[int(row * n + i == k) for i in range(n)] for row in range(2)]
             for k in range(2 * n)]
    cases.append([[(97 * i + 17 * i**3 + 9) % P for i in range(n)],
                  [(21 * i**2 + 13 * i + 101) % P for i in range(n)]])
    for rows in cases:
        actual = rows
        for axis, lane in [(0, 0), (1, 1), (0, 1), (1, 0)]:
            actual = encoded_axis(actual, axis, lane, side)
        assert actual == list(map(direct, rows))
    return {"f": f, "row_length": n, "independent_rows": 2,
            "basis_vectors": 2 * n, "dense_batches": 1, "sigma": 4,
            "mode_gap": gap, "target_difference_determinant": gap * gap % P}


if __name__ == "__main__":
    zeta = pow(3, (P - 1) // 8, P)
    root = (zeta + pow(zeta, -1, P)) % P
    assert root**2 % P == 2
    print(json.dumps({"p": P, "sqrt2": root, "checks": [check(f, root) for f in (1, 2)]}, indent=2))
