"""Exact finite checks of the rotating phase construction and folding map."""
from itertools import product, combinations
from fractions import Fraction as F

def near(a, b, n):
    return (a-b) % n in (0, 1, n-1)

def overlap(a, b):
    return all(near(x,y,7) for x,y in zip(a,b))

def cells(width):
    return {(i, (3*i+j)%7): (3*i+j)%21
            for i in range(7) for j in range(width)}

for width in (3,4,5,6):
    points = cells(width)
    assert len(points) == 7*width
    assert set(points.values()) == set(range(21))
    violations = [(a,b) for a,b in combinations(points,2)
                  if near(points[a],points[b],21) and not overlap(a,b)]
    assert bool(violations) == (width == 6)
    if width == 3:
        assert all(near(points[a],points[b],21) == overlap(a,b)
                   for a,b in combinations(points,2))
    print(width, 'residues, failed pairs', len(violations), violations[:1])

def notes(t):
    return tuple(int((k*t%1)*7) for k in (1,3))

def encode(digits):
    x=y=F(0)
    for d in digits:
        x,y=(d-y)/10,x/10
        yield notes(x)
for h in range(1,10):
    assert max(min(k*h%10,(-k*h)%10) for k in (1,3)) >= 3
for prefix in product(range(10),repeat=3):
    opts=[list(encode(prefix+(d,)))[-1] for d in range(10)]
    assert not any(overlap(a,b) for a,b in combinations(opts,2))
assert list(encode([0,0,0]))[-1] != list(encode([1,0,0]))[-1]
print('All ten branches separate at every tested prefix. Earlier choices affect output.')

# Unfold onto the selected strip and its complement. Test every shift.
for s in range(7):
    lifts = {(a,(b+s)%7):k for (a,b),k in cells(7).items()}
    rescued = set()
    for (a,b),(c,d) in combinations(lifts,2):
        k,l = lifts[a,b],lifts[c,d]
        if near(k,l,21) and not overlap((a,b),(c,d)):
            j,h = (b-3*a-s)%7,(d-3*c-s)%7
            if j<h:
                j,h,k,l = h,j,l,k
            rescued.add((j,h,(l-k)%21))
    assert rescued == {(6,0,0),(5,0,1),(6,1,1)}
for e,l in product(range(-3,4),repeat=2):
    count=sum(near((-s)%7,(3*e+(l-3*e-s)%7)%21,21) for s in range(7))
    assert count == (max(0,7-abs(3*e-l)) if abs(l)<=1 else 0)
print('Dual paths and shift-averaged counts verified for all differences.')
