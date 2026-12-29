"""Rational constants, single restricted rows and physical switches."""
from fractions import Fraction as F
from itertools import product, combinations

if not __debug__:
    raise RuntimeError("assertions required")
scale = 10**14
a = F(5549581320873711914, 10**19)
b = a + F(1, 10**19)
def cubic(x):
    return x**3 - 2*x*x - x + 1

assert cubic(a) > 0 > cubic(b)
assert [int(scale*a**i/(1+2*b)**3) for i in range(4)] == [
    10646438270899, 5908327496201, 3278874391052, 1819638007407]
assert [int(scale*7*a**i/(1+2*b)) for i in range(2)] == [
    331766720739409, 184116639630295]

forms = ((2,2),(2,5),(3,1),(3,6),(1,3))
def port(x):
    u,v,w = x
    return tuple((i*(v+w)+j*(u+v-w)+3)%7-3 for i,j in forms)

def det(x,y,z):
    return sum(x[i]*(y[i-2]*z[i-1]-y[i-1]*z[i-2]) for i in range(3)) % 7

triples = list(product((-1,0,1), repeat=3))
for j in range(5):
    coeff = [port(x)[j] for x in ((1,0,0),(0,1,0),(0,0,1))]
    for k in (1,2):
        assert any((v*k)%7 in (3,4) for v in coeff)
    for i in range(5):
        if i == j or j < 2:
            continue
        for c in range(7):
            assert len({port(x)[i] for x in triples
                        if (port(x)[j]-c+1)%7 < 3}) >= 5

for j in (None,2,3,4):
    allowed = [x for x in triples if j is None or abs(port(x)[j]) <= 1]
    moves = [tuple(s-t for s,t in zip(x,y)) for x,y in combinations(allowed,2)]
    moves = [z for z in moves if max(map(abs,port(z))) <= 2]
    basis = next(q for q in combinations(moves,3) if det(*q))
    print("parent pair port", j+1 if j is not None else "none", basis)
    # Connectivity matters for arbitrary maps of a triple.
    seen = {(0,0,0)}
    while True:
        new = {x for x in allowed if x not in seen and
               any(max(map(abs,port(tuple(s-t for s,t in zip(x,y))))) <= 2
                   for y in seen)}
        if not new:
            break
        seen.update(new)
    assert seen == set(allowed)
    print("connected switch graph", len(seen))

# Two successive pairs, with the grandparent held at zero. The middle
# board can supply any of these offsets, closed under negation.
for i,j,k in ((2,3,2),(3,2,3),(3,4,3),(4,3,4)):
    vals = {port(x)[j] for x in triples if abs(port(x)[i]) <= 1}
    assert vals == {-v for v in vals}
    def compatible(x,y):
        if max(map(abs,port(tuple(s-t for s,t in zip(x,y))))) > 2:
            return False
        return any(all((port(z)[k]+v+1)%7 < 3 for z in (x,y)) for v in vals)
    seen = {(0,0,0)}
    while True:
        more = {y for y in triples if any(compatible(x,y) for x in seen)} - seen
        if not more:
            break
        seen.update(more)
    assert len(seen) == 27
    print("adjacent pairs", i+1,j+1,k+1,"offsets",sorted(vals),"connected",len(seen))
