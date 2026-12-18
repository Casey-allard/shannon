"""Four-character exact dual for the Lovasz number of one ordinary checksum layer."""
from fractions import Fraction as F
from itertools import product

# Coefficient triples denote polynomials in u = 2 cos(2 pi / 7), in ascending order.
DEN = (-1,3,2)
NUM = [(1047,-217,-404),(-1376,104,811),(202,-221,63),(-411,86,214)]
CHARS = ['0002235','0012235','0011246','0000135']
TYPES = [2,4,6,7]
SIZES = [42,210,140,2]


def mul(a,b):
    c = [0]*5
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j] += x*y
    for k in (4,3):
        c[k-3] += c[k]
        c[k-2] += 2*c[k]
        c[k-1] -= c[k]
    return c[:3]


def main():
    lo,hi = F(1246979,10**6),F(1246980,10**6)
    def cubic(x):
        return x**3+x*x-2*x-1
    assert 1 < lo < hi < 2 and cubic(lo)<0<cubic(hi)
    for poly in [DEN,*NUM]:
        assert sum(min(c*lo**i,c*hi**i) for i,c in enumerate(poly)) > 0
    differences = [z for z in product((-1,0,1),repeat=7) if any(z) and sum(z)%7==0]
    sums = [[[0,0,0] for _ in TYPES] for _ in CHARS]
    # n_1=n_6, n_2=n_5, n_3=n_4 by negation. Combine the two conjugate terms.
    basis = [(1,0,0),(0,1,0),(-2,0,1),(1,-1,-1)]
    for j,label in enumerate(CHARS):
        char = tuple(map(int,label))
        assert all(any((k+s)%7 in (3,4) for k in char) for s in range(7))
        for i,(t,size) in enumerate(zip(TYPES,SIZES,strict=True)):
            residues = [sum(x*y for x,y in zip(z,char,strict=True))%7 for z in differences
                        if sum(x!=0 for x in z)==t]
            assert len(residues) == size
            assert all(residues.count(h)==residues.count(7-h) for h in (1,2,3))
            sums[j][i] = [sum(residues.count(h)*basis[h][k] for h in range(4)) for k in range(3)]
    for i,size in enumerate(SIZES):
        products = [mul(NUM[j],sums[j][i]) for j in range(4)]
        assert all(sum(row[k] for row in products) == -size*DEN[k] for k in range(3))
    print('four exact positive weights balance the four physical edge orbits; all diagonal shifts hit a zero Fourier factor')


if __name__ == '__main__':
    main()
