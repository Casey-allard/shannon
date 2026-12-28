"""Check the one-block data in the G01 reply directly from the quotient."""
from itertools import product

if not __debug__:
    raise RuntimeError("Run without -O")

F = range(7)
nu = {((b-2*a)%7,(c-3*a)%7):a for a,b,c in product((-1,0,1),repeat=3)}


def label(u,v):
    t = (v-u) % 7
    return nu.get((t,2*t % 7))


assert [label(0,v) for v in F] == [0,-1,-1,None,None,1,1]
phi = [(1,0),(1,1),(0,1),(-1,0)]
for i,j in product(range(4),repeat=2):
    a,b = phi[i]
    c,d = phi[j]
    assert b*c-a*d == (label(i,j) or 0)
    assert (label(i,j) is None) == ({i,j} == {0,3})
print("PASS: line shifts and all 16 ordered diamond pairs")

def shifts(x,y):
    s = [label(a,b) for a,b in zip(x,y)]
    if None not in s:
        return sum(c*d for c,d in zip((-2,-1,2),s)) % 7


V = [(j,2*j % 7,3*j % 7) for j in F]
U = [(a,(b+1)%7,(c+2)%7) for a,b,c in V]
for C in [V,U]:
    for x,y in product(C,repeat=2):
        assert (shifts(x,y) is None) == (x!=y)
for i,x in enumerate(V):
    adjacent = {(j-i)%7: shifts(x,y) for j,y in enumerate(U) if shifts(x,y) is not None}
    assert adjacent == {0:6,2:6,6:6}
assert all(shifts(x,y) == 6 for x,y in zip(V,U))
print("PASS: two independent 7-sets, three crossing shifts per word, perfect matching")
