"""Exact local induction checks for the two orders of the same star family."""
from itertools import product

if not __debug__:
    raise RuntimeError("Assertions required")


def close(x):
    return x % 7 in (0,1,6)


def c(a,b):
    return (3*a+2*b) % 7


for a,b,x,y in product(range(7),repeat=4):
    triple = close(a-x) and close(b-y) and close(c(a,b)-c(x,y))
    assert (2*a+4*c(a,b)) % 7 == b
    assert triple == (close(a-x) and (a+b-x-y)%7==0)
    assert (triple and close(2*a-2*x)) == ((a,b)==(x,y))

for s in (1,2,5,6):
    assert 2*s%7 in (3,4) or 4*s%7 in (3,4)
    assert 3*s%7 in (3,4) or 2*s%7 in (3,4)

# T > 63/19 because cos(pi/7) > .9 by the increasing cubic on [.9,1].
assert 8*9**3-40*9**2-400*9+1000 < 0
assert 100*63**2 > 157*7*19**2
print("PASS 2401 pairs, eight invisible pullbacks and score > 0.57")

# Repeated queries of one letter. The two possible edges intersect only there.
for a in range(7):
    assert ({a,(a+1)%7} & {a,(a-1)%7}) == {a}
for r in range(1,11):
    trials = list(product(range(2), repeat=r))
    cost = failure = 0
    for u in trials:
        t = next((j+1 for j,x in enumerate(u) if x != u[0]), None)
        cost += t or r
        failure += t is None
    assert failure == 2 and cost == 3*2**r-4
print("PASS shared-letter edge intersections and stopping law")
