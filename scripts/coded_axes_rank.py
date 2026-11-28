"""Verify the rank bound on a small set of interleaved row-mixing circuits."""
from itertools import product

p = 998244353
h = pow(2, -1, p)
omega = pow(3, (p-1)//8, p)
s = (omega + pow(omega, -1, p)) % p
assert s*s % p == 2
I = (1, 0, 0, 1)

def mul(A, B):
    a,b,c,d = A
    e,f,g,k = B
    return tuple(t % p for t in (a*e+b*g, a*f+b*k, c*e+d*g, c*f+d*k))

def rank(A):
    a,b,c,d = A
    return 2 if (a*d-b*c) % p else int(any(t % p for t in A))

def gate(P, z):
    return tuple((a+(z-1)*b) % p for a,b in zip(I, P))

plus = (h,h,h,h)
minus = (h,-h,-h,h)
projections = [(1,0,0,0), (0,0,0,1), plus, minus, (1,1,0,0), (0,0,1,1)]
assert all(rank(P) == 1 and mul(P,P) == tuple(x%p for x in P) for P in projections)
mixes = [(1,2,0,1), (1,0,3,1), (2,1,1,1), (1,1,0,1)]
assert all(rank(B) == 2 for B in mixes)
tested = solved = 0
for sequence in product(tuple(product(range(2), projections)), repeat=3):
    transfer = {}
    for eig in product((s, -s), repeat=2):
        M = mixes[0]
        for i,(j,P) in enumerate(sequence):
            M = mul(mixes[i+1], mul(gate(P,eig[j]), M))
        transfer[eig] = M
    exact = True
    for eig,M in transfer.items():
        exact &= M == tuple((eig[0]*eig[1]*a) % p for a in I)
        for j in range(2):
            other = list(eig)
            other[j] = -other[j]
            delta = tuple(a-b for a,b in zip(M,transfer[tuple(other)]))
            assert rank(delta) <= sum(k == j for k,_ in sequence)
    tested += 1
    solved += int(exact)
assert tested == 1728 and solved == 0

# Full payload check, independent of the spectral transfer implementation.
def apply(X, axis, P):
    Y = [[0]*4 for _ in range(2)]
    bit = 1 << axis
    for i in range(4):
        lo = i & ~bit
        dh = [v[lo] + (-1 if i & bit else 1)*v[lo|bit] - v[i] for v in X]
        for row in range(2):
            Y[row][i] = (X[row][i]+P[2*row]*dh[0]+P[2*row+1]*dh[1]) % p
    return Y

for k in range(8):
    X = [[int(4*r+i == k) for i in range(4)] for r in range(2)]
    Y = X
    for j in range(2):
        for P in (plus, minus):
            Y = apply(Y,j,P)
    oracle = [[sum((-1)**((i&t).bit_count())*v[t] for t in range(4)) % p
               for i in range(4)] for v in X]
    assert Y == oracle
print(f"sqrt2={s}, three_call_plans={tested}, exact={solved}, four_call_basis=8/8")
