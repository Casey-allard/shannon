"""Exact constants and a finite second-moment replay for the feedback construction."""
from fractions import Fraction as Q
from itertools import product

if not __debug__:
    raise RuntimeError("Run without -O")

assert (367*Q(2,7)**5)**4 * Q(3,2)**5 > 1
assert Q(21,20)**4 > Q(7,6)
assert Q(5,4) < Q(3,2)  # pentagon comparison after squaring
assert Q(77,24)**5 < 367
assert (Q(3,4)-Q(21,1000))/Q(1001,1000) > Q(72,100)

# Exhaust all root and child shifts of a two-level tree for the one-axis
# alphabet {0,2,4}. Translation invariance fixes the observer at the origin.
letters = (0, 2, 4)
for a,b in product((2,3), repeat=2):
    total = square = hits = 0
    for root,*children in product(range(7), repeat=4):
        count = sum((x+root)%7 < a and (y+children[i])%7 < b
                    for i,x in enumerate(letters) for y in letters)
        total += count
        square += count**2
        hits += count>0
    mean = Q(total,7**4)
    moment = Q(square,7**4)
    p1,p2 = Q(a,7),Q(b,7)
    assert mean == 9*p1*p2
    assert moment/mean**2 <= 1/mean+1/p1+1/(3*p1*p2)
    assert Q(hits,7**4) >= mean**2/moment
print("PASS: prefix growth, strict margin, pentagon comparison, two-level moments")
