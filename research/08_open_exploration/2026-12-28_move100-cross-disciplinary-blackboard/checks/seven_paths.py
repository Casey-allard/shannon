"""Exact certificate checks. Needs only Python integers and rationals."""
from fractions import Fraction as Q
from pathlib import Path


def classes(penalized):
    # U=0 (unreached), D=1 (deleted), R=2 (reached).
    return [(i,c) for i in range(7) for c in (0,1,2)
            if (penalized or c != 1) and (i,c) not in ((0,0),(6,2))]


def forced(x,y):
    i,c = x
    j,d = y
    return x != y and ((i-j)%7 in (0,3,4)
                       or (i+1 == j and c == 2 and d == 0)
                       or (j+1 == i and c == 0 and d == 2))


def positive(A):
    # Bareiss elimination, pivots are successive leading principal minors.
    last = 1
    for k in range(len(A)):
        pivot = A[k][k]
        assert pivot > 0
        for i in range(k+1,len(A)):
            for j in range(k+1,len(A)):
                A[i][j], rem = divmod(A[i][j]*pivot-A[i][k]*A[k][j],last)
                assert not rem
        last = pivot


def verify():
    scale = 10**10
    rows = iter(Path(__file__).with_name("seven_paths.txt").read_text().splitlines())
    for t, penalty in [('3.167185','0'),('3.204244','3'),('3.31758161','0.001')]:
        assert next(rows) == t+' '+penalty
        V = classes(penalty != '0')
        assert all(((2*i-2*j)%7 in (0,1,6)) == ((i-j)%7 in (0,3,4))
                   for i in range(7) for j in range(7))
        A = [[-scale]*len(V) for _ in V]
        for i,x in enumerate(V):
            norm = scale*(Q(t) + (x[1] == 1)*Q(penalty))
            assert norm.denominator == 1
            A[i][i] += int(norm)
            vs = iter(map(int,next(rows).split()))
            for j in range(i):
                if forced(x,V[j]):
                    A[i][j] = A[j][i] = next(vs)-scale
            assert next(vs,None) is None
        positive(A)
    assert next(rows,None) is None
    # T=7/(1+2u) with cubic decreasing on [1/2,1].
    u = Q('0.554958133')
    assert 1-u-2*u*u+u**3 < 0
    assert 7/(1+2*u) > Q('3.31766720')
    for t, z, h, base in [('3.204244','3',Q(51,2000),'3.25885'),
                          ('3.31758161','0.001',Q(599,7000),'3.31766720')]:
        # log(1+z/t)*h < log(base/t), an exact power comparison.
        a,b = h.numerator,h.denominator
        assert Q(t)**(b-a)*(Q(t)+Q(z))**a < Q(base)**b
    print("All three integer Gram certificates and both rate thresholds OK")


if __name__ == '__main__':
    verify()
