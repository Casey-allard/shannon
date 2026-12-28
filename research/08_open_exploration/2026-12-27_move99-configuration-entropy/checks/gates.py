"""Exact margins for GATE_COST and G23. Replay the thinning inversion."""
from fractions import Fraction as F
from itertools import product
from math import comb, prod
from terminal import ln

if not __debug__:
    raise RuntimeError("Run without -O")


def gram(l, r):
    s = 7/(1+2*l)-1
    d = [F("1.02")]+[F(".98735")]*4+[F("1.02")]
    edge = list(map(F, [".556295", ".479376", ".666976", ".479376", ".556295"]))
    w = [l, F(0), F(0), F(0), F(0), l]
    A = [[(int(i == j)+(edge[min(i, j)] if abs(i-j) == 1 else 0))
          -d[i]*d[j]*(w[i]*w[j]+(1-w[i])*(1-w[j])/s)
          -F("1e-7")*int(i == j) for j in range(6)] for i in range(6)]
    # s>2, |s'|<4, |w'|<=1. Each scaled Gram entry has
    # derivative bounded by 1.02^2*(2+2/2+4/4) < 5.
    assert 7/(1+2*r)-1 > 2 and 14/(1+2*l)**2 < 4
    assert 6*5*(r-l) < F("1e-7")
    pivots = []
    for k in range(6):
        assert A[k][k] > 0
        pivots.append(A[k][k])
        for i, j in product(range(k+1, 6), repeat=2):
            A[i][j] -= A[i][k]*A[k][j]/A[k][k]
    base = 2*ln((7/(1+2*r)-1)/2, False)
    assert base > F(".29")
    gaps = []
    d.insert(0, F(1))
    for i, j in product(range(7), repeat=2):
        count = sum(a in (1, 6) for a in (i, j))
        cost = (1-l)**count*ln(F(2), True) if i*j and count else 0
        gaps.append(base+2*ln(d[i]*d[j], False)-cost)
    assert min(gaps) > F(".00049")
    print("PASS gates: rational LDL pivot and net gain", float(min(pivots)), float(min(gaps)))


def guards(l, r):
    assert F("1.08")*F("1.6")*(1+r**4)/2 < 1
    q = l*(1+l)/2
    assert 0 < q < F(1, 2) < l < r < 1
    # r_i(1-r_i) <= 1/4 in both cases.
    assert 2-4*l*(1-r)/2 < F("1.51")
    assert 2-4*(1-r*r)*l/(1+r)**2 < F("1.51")
    # Acceptance counts of the two-pair background distribution.
    gate = lambda y: bool((y[0] or y[1]) and (y[2] or y[3]))
    assert sum(map(gate, product(range(2), repeat=4))) == 9
    assert all(2*bias != 1 for bias in [F(1), (1-l)**2, (1-(1-l)**2)**2])
    assert (1-l)**2 < F(1, 2) < (1-(1-l)**2)**2
    print("PASS G23: rational separation, covering factors and gate counts")


def sparse():
    # Check coefficients of the size-l test on a non-symmetric example.
    vals = {bits: F((-1)**sum(i*b for i, b in enumerate(bits)), 2)
            for bits in product(range(2), repeat=5)}
    f = lambda y: 2*y[1]*y[4]-y[3]
    for size in range(6):
        a = [F(0)]*6
        for t in (F(1, 6), F(1, 4)):
            direct = F(0)
            for x, val in vals.items():
                for y in vals:
                    if sum(y) != size or any(b > c for b, c in zip(y, x)):
                        continue
                    if t == F(1, 6):
                        a[sum(x)] += val*f(y)
                    direct += val*f(y)*prod(t if b else 1-t for b, c in zip(y, x) if c)
            assert direct == t**size*sum(a[n]*(1-t)**(n-size) for n in range(size, 6))
        assert a[size] == sum(val*f(x) for x, val in vals.items() if sum(x) == size)
        assert all(abs(a[n]) <= comb(n, size)*len(vals) for n in range(size, 6))
    print("PASS sparse thinning: signed identity-sensitive coefficients")


if __name__ == "__main__":
    lo, hi = F(".554958132"), F(".554958133")
    def cubic(x):
        return x**3-2*x**2-x+1
    assert cubic(lo) > 0 > cubic(hi)
    gram(lo, hi)
    guards(lo, hi)
    sparse()
