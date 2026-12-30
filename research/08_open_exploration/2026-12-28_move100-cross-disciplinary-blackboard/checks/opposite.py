"""Exact recurrence, phase event and quotient controls."""
from fractions import Fraction as F
from itertools import combinations, product


def check():
    # P_i / P_{i-1} = b_i with P_0=P_-1=1, q^2=2q-1/2.
    a = b = (F(1), F(0))
    for i in range(1, 7):
        a,b = b,(b[0]+a[1]/2,b[1]-a[0]-2*a[1])
        x,y = b
        if i < 6:
            assert min(x+y*F(292,1000), x+y*F(293,1000)) > 0
    assert b == (0,0)
    for bits in product(range(2), repeat=5):
        states = (1,)+bits+(0,)
        assert any(states[i] > states[i+1] for i in range(6))
    line = [(2*j % 7,j,j) for j in range(7)]
    words = [(x,(y+s) % 7,z) for x,y,z in line for s in (0,2,4)]
    assert all(any((a-b) % 7 in (2,3,4,5) for a,b in zip(u,v))
               for u,v in combinations(words,2))
    assert len({((x-2*z)%7,(y-z)%7)
                for x,y,z in product((-1,0,1),repeat=3)}) == 23
    outer = [(i,j,(-i-j)%7) for i,j in product(range(7),repeat=2)]
    assert min(sum(a!=b for a,b in zip(u,v))
               for u,v in combinations(outer,2)) == 2
    print("Exact six steps, 32 cuts, 21 words, degree 22 and checksum verified")


if __name__ == "__main__":
    check()
