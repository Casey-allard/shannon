"""Exact elimination over Q(zeta_7) on the balanced-shift feasibility equations."""
from itertools import product
from math import gcd

if not __debug__:
    raise RuntimeError("Run without -O")

# Reduce polynomials cyclically, then subtract the coefficient at degree 6
# using 1 + z + ... + z^6 = 0. Keep only the first six coefficients.
zero = (0,)*6
root = [tuple(int(i == j)-int(j == 6) for i in range(6)) for j in range(7)]
one = root[0]


def mul(a,b):
    if a == zero or b == zero:
        return zero
    if a == one:
        return b
    r = [0]*7
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                r[(i+j) % 7] += x*y
    return tuple(v-r[6] for v in r[:6])


def normalize(row,i):
    # Multiply through by all other Galois conjugates of the pivot.
    multiplier = one
    for m in range(2,7):
        conjugate = tuple(sum(c*root[(m*j)%7][k] for j,c in enumerate(row[i]))
                          for k in range(6))
        multiplier = mul(multiplier,conjugate)
    scaled = [mul(multiplier,x) for x in row]
    content = gcd(*(c for v in scaled for c in v))
    assert scaled[i][0] and not any(scaled[i][1:])
    return [tuple(c//content for c in x) for x in scaled]


def eliminate(rows):
    pivots = {}
    for row in rows:
        for i,x in enumerate(row):
            if x == zero:
                continue
            if i not in pivots:
                pivots[i] = normalize(row,i)
                break
            p = pivots[i]
            for j in range(i,len(row)):
                row[j] = tuple(u-v for u,v in zip(mul(p[i],row[j]),mul(x,p[j])))
            content = gcd(*(c for v in row[i+1:] for c in v))
            if content > 1:
                for j in range(i+1,len(row)):
                    row[j] = tuple(c//content for c in row[j])
    return pivots


def kernel(k):
    return not any(k) or any(x in (3,4) for x in k)


def freqs(h,t):
    for a,b in product(range(7),repeat=2):
        k = ((t-2*a-3*b) % 7,a,b)
        if kernel(k) and kernel(tuple((v-w) % 7 for v,w in zip(k,h))):
            yield k


def characters(freq,d):
    return [root[sum(a*b for a,b in zip(k,d)) % 7] for k in freq]


def equations(h,T):
    f = [list(freqs(h,t)) for t in [0,*T]]
    for i in range(1,len(f)):
        for d in product((-1,0,1),repeat=3):
            row = characters(f[0],d)
            for j in range(1,len(f)):
                row.extend(characters(f[j],d) if i == j else [zero]*len(f[j]))
            row.append(one if not any(d) else zero)
            yield row


assert all(mul(root[i],root[j]) == root[(i+j) % 7] for i,j in product(range(7),repeat=2))
for a,b in [(0,0),(0,1),(0,3),(1,3),(1,5),(2,2),(3,4)]:
    h = ((-2*a-3*b) % 7,a,b)
    T = [1,4] if (a,b) == (0,1) else [1,2] if (a,b) == (0,3) else [1,2,3]
    rows = list(equations(h,T))
    rhs = len(rows[0])-1
    pivots = eliminate(rows)
    impossible = rhs in pivots
    assert impossible == bool(a or b)
    print("PASS:",(a,b),"sectors",T,"augmented rank",len(pivots),"contradiction",impossible)
