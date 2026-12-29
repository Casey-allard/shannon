"""Generate B129 cone inputs for a prescribed line."""
from fractions import Fraction as F
from itertools import product
from math import prod, ceil
import sys
from anneal import (board_law, interval, check_cone_constants, interaction_bounds,
                    near_constants, power)

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
a,p,_ = board_law()
check_cone_constants(a,p)
u = (7*p[0]-1)/2
Q = range(7)
L = [interval(1),u,interval(0),interval(0),interval(0),interval(0),u]
slope = int(sys.argv[1])
assert 0<=slope<=7
x,y = (1,slope) if slope<7 else (0,1)
K = [[interval(0) for _ in Q] for _ in Q]
for i,j,h in product((-1,0,1),repeat=3):
    K[j+h][i+j-h] += L[i]*L[j]*L[h]
k = [K[i*x%7][i*y%7] for i in Q]
assert k[0].lo == k[0].hi == 1
v = [(a*x+b*y)%7 for a,b in [(2,2),(2,5),(3,1),(3,6),(1,3)]]
assert all(sum(b*i%7 in range(2,6) for b in v)>=2 for i in range(1,7) if k[i].hi)
w = [interval(1),p[1]/(2*p[0]),p[2]/(2*p[0]),interval(0)]
cos = [(w[min(j,7-j)]*7*p[0]-1)/(2*u) for j in Q]
if slope in (1,6):
    assert [i for i in Q if k[i].hi] == [0,1,6]
    assert sum(j == 0 for j in v)==1 and 0 in v[:2]
    assert all(j in (0,2,3,4,5) for j in v)
if slope == 7:
    assert max(t.hi for t in k[1:]) < F(".73")
    k = [F(".9")*z+F(".1") for z in k]
elif slope not in (1,6):
    k = [k[0]]+[F("1.03")*z for z in k[1:]]
spectrum = [sum(k[j]*cos[j*i%7] for j in Q) for i in Q]
if slope in (7,1,6):
    # PSD by restriction and convex combination with the constant law.
    assert min(t.lo for t in spectrum)>-F("1e-44")
else:
    assert min(t.lo for t in spectrum)>0
board = {}
for z in product(range(3),repeat=5):
    board[z] = sum(spectrum[sum(x*y*s for x,y,s in zip(v,z,signs))%7]
                   for signs in product((-1,1),repeat=5))/32
norms = interaction_bounds(p,board)
numbers = []
for i,j,ci in [(2,3,".5"),(2,4,".5"),(3,4,".5"),(2,3,".4"),(2,4,".4")]:
    c = [interval(F(2,3))]*2+[1-a]*3
    c[i],c[j] = interval(ci),1-interval(ci)
    near_constants(c,{i,j},norms)
    for key in product(range(3),repeat=5):
        z = [0]*5
        for axis,t in zip((0,1,9-i-j,j,i),key):
            z[axis] = t
        coeff = board[tuple(z)] * prod(power(p[t],1-u) for t,u in zip(z,c))
        numbers.append(ceil(coeff.hi * 10**12))
print(*numbers)
