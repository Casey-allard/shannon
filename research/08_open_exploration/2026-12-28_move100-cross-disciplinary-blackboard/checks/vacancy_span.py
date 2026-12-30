"""Integer checks for the C343 exterior lists and the two-anchor bound."""
from fractions import Fraction as F
from itertools import combinations, product


def cubic(x):
    return x**3 - x**2 - 2*x + 1


lo, hi = F("1.801937735"), F("1.801937736")
assert cubic(-2) < 0 < cubic(0) and cubic(1) < 0 and cubic(lo) < 0 < cubic(hi)
t_lo, t_hi = (7*x/(x+2) for x in (lo, hi))
g_hi = hi*(2-lo)
s_lo = F("2.23606797")
assert s_lo**2 < 5
cap = 1/t_lo - F(2,7)/(1+g_hi)
assert cap < F("0.090853") < F("0.10255") < s_lo/t_hi-F(4,7)
print("common rank fraction upper", float(cap), "before vanishing errors")

H = ((1,0),(0,1),(1,2),(1,4),(3,1))
G = set(product(range(7), repeat=2))


def syndromes(cols):
    return {tuple(sum(a*b for a,b in zip(e,row)) % 7 for row in zip(*cols))
            for e in product((-1,0,1), repeat=len(cols))}


assert syndromes(H) == G
for i,(a,b) in enumerate(H):
    S = syndromes(H[:i]+H[i+1:])
    assert S | {((x+3*a) % 7, (y+3*b) % 7) for x,y in S} == G
    assert min(sum(((x-a*t) % 7,(y-b*t) % 7) in S for t in range(7))
               for x,y in G) >= 5
print("all five positions, no distance-three vacancy, every list touches at least five")

S = syndromes(H[2:])
assert len(S) == 23
triples = list(combinations(range(7),3))
assert all(not S.isdisjoint(product(a,b)) for a,b in product(triples, repeat=2))
print(len(triples)**2, "three-by-three rectangles hit")

# A nonzero minor after reduction is nonzero over the seventh cyclotomic field.
prime, root = 29, 16
assert root != 1 and pow(root,7,prime) == 1
freq = sorted(set(product(range(-2,3),repeat=2)) - {(0,0)})
pivots = {}
for x,y in sorted(S):
    row = [pow(root,(a*x+b*y) % 7,prime) for a,b in freq]
    for j,v in enumerate(row):
        if v == 0:
            continue
        if j not in pivots:
            pivots[j] = [z*pow(v,-1,prime) % prime for z in row]
            break
        row = [(z-v*t) % prime for z,t in zip(row,pivots[j])]
assert len(pivots) == len(S)
print("nonconstant Fourier rank",len(pivots),"on",len(S),"points")
