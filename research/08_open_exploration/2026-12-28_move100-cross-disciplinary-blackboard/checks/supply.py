"""Integer certificates for weighted contacts. No enumeration of long words."""
from itertools import product
from math import comb

if not __debug__:
    raise RuntimeError("enable assertions")

a,b,c = 240,400,480
h = 2*a+2*b+c
# Along 0--1--2--3--4--5 the edge counts are a,b,c,b,a.
table = ((a,0,0),(b,c,0),(0,b,a))
left = (a,b+c,b+a)
right = left[::-1]
assert tuple(map(sum,table)) == left and sum(left)==h
assert tuple(map(sum,zip(*table)))==right
assert all(abs(2*i-(2*j+1))==1 for i,j in product(range(3),repeat=2) if table[i][j])
D = comb(b+c,b)*comb(a+b,a)
assert D*14**h > 9*25**h
print(h, "tail weight > 9")

def lee(x,q):
    return min(x%q,(-x)%q)

def contacts(C,q):
    for x in C:
        seen = set()
        for y in C:
            if x == y:
                continue
            ds = [(v-u)%q for u,v in zip(x,y)]
            far = [i for i,d in enumerate(ds) if lee(d,q)>1]
            assert far
            if len(far)==1:
                i = far[0]
                seen.add((i,ds[i]))
        assert all((i,z%q) in seen for i in range(len(x)) for z in (-2,2))

base = {(b,a,(a+b)%7,(2*a+4*b)%7) for a,b in product(range(7),repeat=2)}
assert len(base)==49
contacts(base,7)
contacts({(a,2*a%5) for a in range(5)},5)
contacts({(a,2*a%5,b,(2*b+a*a)%5) for a,b in product(range(5),repeat=2)},5)
print("All signed contacts verified on 49 words and both pentagon controls")

# Block-distance construction at r=3, b=1 with F={0,2,4}.
# Check the actual main coordinates and tags, independent of tail sampling.
F = (0,2,4)
C = [x for x in product(F,repeat=3) if sum(x)%3==0]
assert len(C)==9
shifts = [tuple(v if j==i else 0 for j in range(3)) for i,v in product(range(3),(2,3,4,5))]
tags = list(product((-1,1),repeat=4))
families = [x+(0,)*4 for x in C]
for shift,tag in zip(shifts,tags):
    families.extend(tuple((v+d)%7 for v,d in zip(x,shift))+tag for x in C)
assert len(set(families))==len(families)
assert all(any(lee(u-v,7)>1 for u,v in zip(x,y))
           for i,x in enumerate(families) for y in families[:i])
for x in C:
    for i,d in product(range(3),range(1,7)):
        z = tuple((v+d*(i==j))%7 for j,v in enumerate(x))+(0,)*4
        assert any(all(lee(u-v,7)<=1 for u,v in zip(z,y)) for y in families[len(C):])
print("Primary and translated families, tags and all main one-site probes passed")

# On a pentagon diagonal at s=2/3, test every subcode deletion
# and translation. Use units of 1/9 in the potential.
diag = [(a,2*a%5) for a in range(5)]
for dx,dy in product(range(5),repeat=2):
    rows = []
    for x,y in diag:
        row = []
        for u,v in diag:
            i,j = lee(x+dx-u,5),lee(y+dy-v,5)
            row.append((9,6,4)[i+j] if max(i,j)<=1 else 0)
        rows.append(row)
    for keep in product((0,1),repeat=5):
        loss = sum(max(0,9-sum(w*k for w,k in zip(row,keep)))**2 for row in rows)
        assert loss <= 81*(5-sum(keep))
print("All 800 diagonal deletion and translation tests passed")
