"""Exact small controls for Priority laws and numerical Fourier normalization."""
from fractions import Fraction as F
from itertools import product
from cmath import exp, pi

# Nonuniform law with unequal local masses and rejected earlier proposals.
p = {0: F(1, 5), 1: F(3, 10), 3: F(1, 4), 5: F(1, 4)}
def conflict(x, y):
    return (x-y) % 7 in (0, 1, 6)

h = {x: sum(p[y] for y in p if conflict(x, y)) for x in p}
rho = max(h.values())
for i in range(4):
    for x in p:
        mass = F(0)
        for prev in product(p, repeat=i):
            w = p[x]
            for y in prev:
                w *= p[y] * (not conflict(x, y))
            mass += w * ((1-rho)/(1-h[x]))**i
        assert mass == p[x]*(1-rho)**i

# Exact coefficients by residue counts for a nontrivial seed.
C = {0, 2}
V = {y for y in range(7) if any(conflict(x, y) for x in C)}
r = 1-F(len(V), 7)
L = 4
counts = [[0]*7 for _ in range(L)]
for shifts in product(range(7), repeat=L):
    covered = set()
    for t in shifts:
        for x in {(t+c)%7 for c in C} - covered:
            for i, u in enumerate(shifts):
                counts[i][(x-u)%7] += 1
        covered.update((t+y)%7 for y in V)
for i in range(L):
    residuals = set()
    for j in range(7):
        pred = r**i*F(j in C, len(C))-(r**i-r**(L-1))*F(j in V, len(V))
        residuals.add(F(counts[i][j], 7**L*len(C))-pred)
    assert len(residuals) == 1  # constant vanishes on all nonzero characters

# Physical projection and double transform, deliberately signed.
f = [F(2, 7)+s*F(3, 7) for s in (1, 0, -1, 0, 0, 0, 0)]
pairs = list(product(range(7), repeat=2))
g = {(x,y): (f[x] if x == y else 0) if conflict(x,y) else f[x]*f[y]
     for x,y in pairs}
def chi(k):
    return exp(2j*pi*(k%7)/7)
A = [sum(f[x]*chi(j*x) for x in range(7)) for j in range(7)]
B = {(j,l): sum(g[x,y]*chi(j*x+l*y) for x,y in pairs) for j,l in pairs}
for k,d in product(range(7), (-1,0,1)):
    assert abs(sum(B[j,(k-j)%7]*chi(d*j) for j in range(7))-7*A[k]*(d==0)) < 1e-11
E = sum((f[x]*f[y]-g[x,y])**2 for x,y in pairs)
assert abs(sum(abs(B[j,l]-A[j]*A[l])**2 for j,l in pairs)/49-E) < 1e-11
print("Local thinning, shift coefficients and double Parseval OK")
