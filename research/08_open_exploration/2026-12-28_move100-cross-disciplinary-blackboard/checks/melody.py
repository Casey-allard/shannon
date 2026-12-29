"""Exact quotient certificates in Z[w], w = 2 cos(2 pi/7)."""
from itertools import product, combinations, permutations
from collections import Counter

if not __debug__:
    raise RuntimeError("Assertions required")
F = range(7)
T = (-1, 0, 1)
plane = list(product(F, repeat=2))
half = [v for v in plane if v < tuple(-x % 7 for x in v)]


def ending(x, y, z):
    return ((-x-y-3*z) % 7, (-2*x-4*y-z) % 7)


words = [u + ending(*u) for u in product(F, repeat=3)]
assert len(words) == 343
assert all(any((x-y) % 7 in range(2, 6) for x, y in zip(a, b))
           for a, b in combinations(words, 2))
multiplicity = Counter(ending(*v) for v in product(T, repeat=3))
assert Counter(multiplicity.values()) == {1: 19, 2: 4}
D = set(multiplicity)
assert len(D) == 23 and ending(1, 1, 1) == (2, 0)
assert {a for a,b in D if b in (0,1,6)} == {0,2,3,4,5}
assert {b for a,b in D if a in (0,1,6)} == {0,2,3,4,5}
assert {v for v in product(F, repeat=3) if ending(*v) == (0,0)} == {
    (-2*i % 7,-i % 7,i) for i in F}
print("343 melodies, 58653 pairs and 23 closed differences verified")


def line(v):
    s = pow(next(a for a in v if a), -1, 7)
    return tuple(s*x % 7 for x in v)


def orbit(v):
    return {line(tuple(x*t % 7 for x,t in zip(p,s)))
            for p in permutations(v) for s in product((-1,1), repeat=3)}


lines = {line(v) for v in product(F, repeat=3) if any(v)}
lines -= {line(v) for v in product(T, repeat=3) if any(v)}
reps = [(1,0,2),(1,1,2),(1,1,3),(1,2,3)]
assert [len(orbit(v)) for v in reps] == [12,12,12,8]
assert set.union(*(orbit(v) for v in reps)) == lines and len(lines) == 44
assert Counter(len({((y-a*x)%7,(z-b*x)%7) for x,y,z in product(T,repeat=3)})
               for _,a,b in reps) == Counter([21,23,25,27])

zero = (0,0,0)
one = (1,0,0)


def add(*args):
    return tuple(map(sum,zip(*args)))


def scale(x,c):
    return tuple(c*a for a in x)


def mul(x,y):
    v = [0]*5
    for i,a in enumerate(x):
        for j,b in enumerate(y):
            v[i+j] += a*b
    for i in [4,3]:
        v[i-3] += v[i]
        v[i-2] += 2*v[i]
        v[i-1] -= v[i]
    return tuple(v[:3])


def cube(x):
    return mul(mul(x,x),x)


# The cubic is increasing on [1,2], where its largest root lies.
den = 10**9
lo,hi = 1246979603,1246979604
def poly(t):
    return t**3+t*t*den-2*t*den**2-den**3
assert den < lo < hi < 2*den and poly(lo)<0<poly(hi)


def positive(x):
    return sum(a*(lo if a>=0 else hi)**i*den**(2-i) for i,a in enumerate(x))>0


cos2 = [(2,0,0),(0,1,0),(-2,0,1),(1,-1,-1)]
def cosine(a,b):
    j = sum(i*k for i,k in zip(a,b)) % 7
    return cos2[min(j,7-j)]


# Pair-combined spectral masses. Origin has mass 1 before normalization.
weights = {(0,1):(0,-2,2), (0,3):(-4,-6,8), (1,0):(-4,-4,6),
           (1,4):(2,-4,2), (2,1):(2,2,-2), (2,2):(2,2,-2),
           (2,4):(-4,-4,6), (2,5):(-2,0,2), (3,0):(-4,-6,8),
           (3,1):(-6,-2,6), (3,2):(-4,-4,6)}
assert all(positive(x) for x in weights.values())
for d in D-{(0,0)}:
    assert add(scale(one,2),*(mul(v,cosine(d,k)) for k,v in weights.items())) == zero
total = add(one,*weights.values())
a = (-1,1,1)  # 2 cos(pi/7)
assert mul(total,cube(a)) == cube(add(a,scale(one,2)))
assert positive(add(scale(one,490),scale(total,-52)))  # 49/total > 5.2


def upper(mask,base,values,limit,nonnegative):
    labels = half if nonnegative else [x for x in half if x in mask]
    assert len(values)==len(labels)
    assert all(v<=0 or d in mask for d,v in zip(labels,values))
    if nonnegative:
        assert {d for d,v in zip(labels,values) if v<0} == {(2,3),(3,5)}
        assert all((v>0)==(d in mask) for d,v in zip(labels,values))
    for k in plane:
        assert positive(add(scale(one,2*base),*(scale(cosine(d,k),v)
                                              for d,v in zip(labels,values))))
    assert 49*base*100 < limit*(base+sum(values))


upper(D,100000,[0,71718,0,0,0,139701,0,114105,0,0,39801,0,0,-13054,63323,0,
                114105,0,114105,63323,39801,71718,-13054,39801],519,True)
D25 = {((y-x)%7,(z-3*x)%7) for x,y,z in product(T,repeat=3)}
upper(D25,10000,[11667,2747,4950,10142,8376,8376,10142,4950,4950,5494,9900,5494],
      505,False)
print("44 lines classified. Degree 22 has theta = T^3/7 > 5.20 and theta prime < 5.19")

# In the new basis the two coordinates are y+z and x-y+z.
def change(u,v):
    return (u+3*v) % 7, (-3*u+v) % 7


assert len({change(*v) for v in plane}) == 49
for x,y,z in product(F, repeat=3):
    assert change(*ending(x,y,z)) == ((y+z)%7,(x-y+z)%7)


def lee(a):
    return min(a,7-a)


assert {change(*v) for v in D} == {(a,b) for a,b in plane
                                  if lee(a)<=2 and lee(a)+lee(b)<=3}
assert {change(s*a,s*b) for a,b in [(2,3),(3,5)] for s in (-1,1)} == set(
    product((3,4),repeat=2))
for slope in F:
    assert any(lee((slope*a)%7)+a<=3 for a in (1,2))
print("Verified the 23-point Lee region, four exceptional corners and all slopes")

# Translations fix the first point of a putative 5-set at the origin.
def separated(S):
    return all(((x-a)%7,(y-b)%7) not in D for (x,y),(a,b) in combinations(S,2))


far = sorted(set(plane)-D)
assert any(separated(t) for t in combinations(far,3))
assert not any(separated(t) for t in combinations(far,4))
print("Degree-22 quotient has independence number four")
