"""Exact controls for the parity reduction, response and prefix selection."""
from fractions import Fraction as F
from itertools import product
from math import prod

if not __debug__:
    raise RuntimeError("Run without -O")


def gap(i, j):
    return min((i-j) % 7, (j-i) % 7)


# Rational substitution checks polynomial identities only, not spectral bounds.
u, p, z = F(5, 9), F(1, 11), F(1, 19)
w = 1+2*u
d, b, c = 1-p+p*(1+2*u*u)/w, u*(1-p)+2*u*p/w-z, p*u*u/w
B = (d, b, c, 0)
alphabet = [(0, 2, 4), (5, 3, 1)]
indices = range(3)
H = [[int(abs(i-j) == 1) for j in indices] for i in indices]
Y = [[gap(i, j) for j in alphabet[1]] for i in alphabet[0]]
assert Y == [[2, 3, 1], [3, 1, 1], [1, 1, 3]]
D = [[sum((Y[i][k] == 1)*H[k][j] for k in indices)*(Y[i][j] == 3)
      for j in indices] for i in indices]
assert D == [[0, 1, 0], [1, 0, 0], [0, 0, 1]]

headers = list(product(range(2), repeat=2))
tails = list(product(indices, repeat=2))
code = {(h, a): tuple(2*i for i in h)+tuple(alphabet[sum(h) % 2][i] for i in a)
        for h in headers for a in tails}
assert len(set(code.values())) == 36
even, odd = ((d+c)**2+(d-c)**2)/2, ((d+c)**2-(d-c)**2)/2
for (h, a), x in code.items():
    for v in tails:
        direct = 0
        for g in headers:
            y = code[g, v]
            gaps = [gap(i, j) for i, j in zip(x, y, strict=True)]
            assert x == y or max(gaps) >= 2
            direct += prod(B[r] for r in gaps)
        pairs = list(zip(a, v, strict=True))
        within = prod(d*(i == j)+c*H[i][j] for i, j in pairs)
        across = prod(B[Y[i][j]] for i, j in pairs)
        assert direct == even*within+odd*across
print("PASS: parity code, all header sums and marked two-step matrix")

# Check the masking identity in PREFIX on all two-coordinate displacements.
for x in product(range(7), repeat=2):
    distances = [gap(i, 0) for i in x]
    value = sum(prod((1-u if bit else u) for bit in mask)
                for mask in headers
                if all(r <= 1-bit for r, bit in zip(distances, mask, strict=True)))
    assert value == prod((1, u, 0, 0)[r] for r in distances)
assert len({((j-i) % 7, (j+i) % 7) for i, j in product(range(7), repeat=2)}) == 49


def cubic(q):
    return 8*q**3-4*q**2-4*q+1


ql, qh = F(".9009688679"), F(".9009688680")
assert cubic(ql) < 0 < cubic(qh)
ul, uh = 1/(2*qh), 1/(2*ql)
wl, wh = 1+2*ul, 1+2*uh
assert 7*(1+2*ul**2)/wh**2 > F("2.54")
assert 2*(1-(2*qh**2-1)/ql)/7 > F(".08")
assert 2*(1-(1-ul)/(2*ql))/7 > F(".21")
assert F(".24") < 2*ql-1-uh < 2*qh-1-ul < F(".26")
assert F("-.706") < 2*ul-2*qh < 2*uh-2*ql < F("-.688")
assert 1-(1+2*uh**2)/wl > F("1.415")*uh**2/wl
assert 1-2/wl > 0
assert 2*(1-uh*(1-ul))/wh > F(".71")
print("PASS: prefix masks, phase map, cubic spectral and profile margins")
