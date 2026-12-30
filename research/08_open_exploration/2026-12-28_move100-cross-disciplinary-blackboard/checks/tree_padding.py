"""Exact finite controls for the last active block and signed root constants."""
from fractions import Fraction as F
from itertools import product
from math import comb, cos, log, pi

# Two levels. Exhaust every translation of the child at every parent.
# Character sums are represented in the group ring by residue counts.
for q in (5, 7):
    S = tuple(range(0,q-1,2))
    a = len(S)
    for k in range(q):
        for l in range(1,q):
            total = [0]*q
            base = [0]*q
            for y,z in product(S,repeat=2):
                base[l*(y-z)%q] += 1
            for shifts in product(range(q),repeat=a):
                hist = [0]*q
                for x,t in zip(S,shifts):
                    for y in S:
                        hist[(k*x+l*(y+t))%q] += 1
                for j in range(q):
                    total[j] += sum(hist[i]*hist[i-j] for i in range(q))
            # Multiples of the all-ones vector vanish at a primitive root.
            assert len({total[j]-q**a*a*base[j] for j in range(q)}) == 1
    for w in range(1,10):
        assert F(comb(4,w),comb(9,w)) <= F(4,9)**w

assert F(15,13)**14*F(803,1000)**13*F(232,100)<1
b = log(7/3)
T = 7/(1+1/cos(pi/7))
assert (log(T)-b)/b < .415396
for eps in (.5,.25,.125):
    z=256
    p=2.718281828459045**(-z)
    d=(1-eps)*b*p/z
    # H(d) <= d log(e/d).
    assert d*(1+log(6/d)) < (b*p+z*d)/2
    assert log(6*(1-d)/d)>z and d/p<log(3)
print("Tree phases, support sampling, Clues constant and small-p margins OK")
