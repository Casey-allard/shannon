"""Exact tilt, ambient double count, and sign energy controls."""
from fractions import Fraction as F
from collections import Counter
from itertools import product, permutations
from math import cos, pi, exp
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Assertions required")

base = Path(__file__).parent
tri = run_path(str(base/'chiral_triangle.py'))
board = run_path(str(base/'octave.py'))['board']
r = F(103, 100)
assert 2*(r**2-1) + 3*r**3/4 < 1
# Strict positivity of h - log(7/R) without a numerical log.
# Each conditional mass <= 1/w. Improve via average row collision:
# exp(-H(Z|XY)) <= sum p(x,y) sum_z p(z|x,y)^2.
p = tri['p']
root = tri['r']
lo, hi = [F(root[x], root['den']) for x in ('lo', 'hi')]


def bound(c, upper):
    return sum(a*(hi if (a > 0) == upper else lo)**i
               for i, a in enumerate(c))


rows = [[p[x, y, z] for z in range(7)] for x, y in product(range(7), repeat=2)]
tot = sum(bound(v, False) for v in p.values())
collision = F(0)
for row in rows:
    mass = sum(bound(v, False) for v in row)
    assert mass > 0
    collision += sum(bound(v, True)**2 for v in row)/mass
assert 0 < collision / tot < F(3, 7)
# A small orbit with repeated body symbols and multiple completions.
# Each request is the permuted pair, each entry its set of third words.
requests = {}
for order in permutations(range(6)):
    x, y, z = [tuple(w[i] for i in order)
               for w in ((0,0,1,1,2,2), (1,1,0,2,2,0), (1,2,0,2,1,0))]
    requests.setdefault((x, y), set()).add(z)
assert len(requests) == 360 and all(len(s) == 2 for s in requests.values())
degrees = Counter(z for s in requests.values() for z in s)
assert len(degrees) == 90 and set(degrees.values()) == {8}
# Verify sign energy on all 1024 signings of the ten squares.
u = .5/cos(pi/7)
b = [(1+2*u*cos(2*pi*j/7))/7 for j in range(-2, 3)]
assert abs(sum(b)-1) < 1e-12
phase = [complex(cos(2*pi*j/7), cos(pi/2-2*pi*j/7)) for j in range(7)]
freq = [(b[i+2]*b[j+2], [phase[(i*x+j*y) % 7] for x,y in board])
        for i,j in product(range(-2, 3), repeat=2)]
means = [0.]*len(freq)
for signs in product((-1, 1), repeat=len(board)):
    energy = [w*abs(sum(a*z for a,z in zip(signs, col)))**2
              for w,col in freq]
    assert abs(sum(energy)-len(board)) < 1e-10
    means = [x+y/1024 for x,y in zip(means, energy)]
assert all(abs(x-len(board)*w) < 1e-10 for x,(w,_) in zip(means,freq))
h = tri['triple']-tri['pair']
print('Tilt, collision bound, orbit and all signings passed.')
print('Numerical h, message roots', h, *(exp(h)*c/7 for c in
      (3.2588588840205, 3.3176672073940954)))
