"""Small direct checks. No asymptotic inference from the examples."""
from collections import Counter
from itertools import product
from math import cos, pi, prod
import numpy as np


def tree(p, base, bad):
    b = len(base)
    first = [(i % 2, i // 2) for i in range(b)] if bad else base
    shifts = [(i % 3, i * i % p) for i in range(b)]
    leaves = [x + tuple((r + t) % p for r, t in zip(y, s))
              for x, s in zip(first, shifts) for y in base]
    M = b*b
    u = .5/cos(pi/p)
    T = p/(1+2*u)
    root = np.exp(2j*pi/p)
    diff = Counter(tuple((a-c) % p for a,c in zip(x,y))
                   for x in leaves for y in leaves)
    hard = {k: m for k,m in diff.items() if set(k) <= {0,1,p-1}}
    assert (len(hard) == 1) == (not bad)
    amp = np.zeros((p,)*4)
    mass = np.zeros(3)
    for k in product(range(p), repeat=4):
        def phase(x, l):
            return root**(sum(r*t for r,t in zip(x,l)) % p)
        direct = sum(phase(x,k) for x in leaves)
        fact = sum(phase(y,k[2:]) for y in base) * sum(
            phase(x+s,k) for x,s in zip(first, shifts))
        assert abs(direct-fact) < 1e-10
        amp[k] = abs(direct)**2/M
        j = 2 if any(k[2:]) else int(any(k))
        mass[j] += amp[k]*prod((1+2*u*cos(2*pi*a/p))/p for a in k)
    q = b/T**2
    if not bad:
        assert np.allclose(mass, [q*q,q*(1-q),1-q])
    lam = 1+2*np.cos(2*pi*np.arange(p)/p)
    spec = np.einsum('i,j,k,l->ijkl',lam,lam,lam,lam)
    energy = np.fft.ifftn(np.fft.fftn(amp)*np.fft.fftn(spec)).real/p**4
    assert abs(energy.flat[0]-sum(hard.values())/M) < 1e-10
    assert abs(energy.mean()-1) < 1e-10
    assert abs(energy.var()-(sum(m*m for m in hard.values())/M**2-1)) < 1e-10
    print(p, bad, 'mass', mass, 'hard', energy.flat[0], 'variance', energy.var())


for p, base in [(5, [(x,2*x%5) for x in range(5)]),
                (7, list(product([0,2,4],repeat=2)))]:
    for bad in [False,True]:
        tree(p,base,bad)

cols = [(1,0),(0,1),(1,2),(1,4),(3,1)]
assert len({tuple(sum(a*b for a,b in zip(w,row))%7 for row in zip(*cols))
            for w in product(range(2),repeat=5)}) == 32
u = .5/cos(pi/7)
def dual(i,j):
    return prod(1+2*u*cos(2*pi*(i*x+j*y)/7) for x,y in cols)

assert abs(sum(dual(i,j) for i,j in product(range(7),repeat=2))-49)<1e-10
print('zero, conditional',dual(0,0)/49,dual(0,0)/sum(dual(0,j) for j in range(7)))
