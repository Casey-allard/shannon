"""Exact character ranks, positive spectrum, and strict quotient deletion certificate."""
from collections import Counter
from itertools import product
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O")

Q = list(product(range(7), repeat=2))
zero = (0, 0)
D = {((b-2*a) % 7, (c-3*a) % 7) for a,b,c in product((-1,0,1), repeat=3)}
bad = {(a,b) for a,b in Q if {a,b,(-2*a-3*b) % 7} & {3,4}}
Z = bad | {zero}
assert (len(D),len(bad)) == (27,32)


def diff(x,y):
    return tuple((a-b) % 7 for a,b in zip(x,y))


def rank(rows):
    pivots = {}
    for row in rows:
        v = [x % 29 for x in row]
        for j in range(len(v)):
            x = v[j]
            if not x:
                continue
            if j not in pivots:
                pivots[j] = [y*pow(x,-1,29) % 29 for y in v]
                break
            v = [(a-x*b) % 29 for a,b in zip(v,pivots[j])]
    return len(pivots)


def chi(k,d):
    return pow(16, (k[0]*d[0]+k[1]*d[1]) % 7, 29)


assert pow(16,7,29) == 1
assert rank([[chi(k,d) for k in bad] for d in D]) == 26
counts = Counter()
for h in Q[1:]:
    pairs = [(k,diff(h,k)) for k in Z if diff(h,k) in Z and k <= diff(h,k)]
    mat = [[sum(chi(k,d) for k in pair) for pair in pairs] for d in D-{zero}]
    assert rank(mat) == len(pairs)
    counts[len(pairs)] += 1
print("PASS: bad frequency rank 26, nonzero slice ranks",sorted(counts.items()))

# z = 2 cos(2 pi/7), z^3 = 1 + 2z - z^2. The following are pair masses
# multiplied by 301. At zero the mass represents the single frequency.
weights = [
    (-1333,344,602), (2380,-578,-1048), (102,-26,-40), (102,-26,-40),
    (-256,72,124), (164,-30,-66), (102,-26,-40), (394,-92,-168),
    (-486,134,226), (394,-92,-168), (266,-56,-106), (-778,200,354),
    (102,-26,-40), (-840,204,380), (1376,-344,-602), (-2012,496,902),
    (624,-154,-270)]
reps = sorted(k for k in Z if k <= diff(zero,k))
assert len(reps) == len(weights)


def mul(x,y):
    p = [0]*5
    for i,a in enumerate(x):
        for j,b in enumerate(y):
            p[i+j] += a*b
    for i in (4,3):
        p[i-3] += p[i]
        p[i-2] += 2*p[i]
        p[i-1] -= p[i]
    return tuple(p[:3])


C = [(2,0,0),(0,1,0),(-2,0,1),(1,-1,-1)]
scale,lo,hi = 1000000,1246979,1246980
def cubic(x):
    return x**3+x*x*scale-2*x*scale**2-scale**3


assert cubic(lo) < 0 < cubic(hi)
def lower(a,b,c):
    return a*scale**2+min(b*lo,b*hi)*scale+min(c*lo**2,c*hi**2)


assert all(lower(*w)>0 for w in weights)
assert lower(49*weights[0][0]*100-521*301,
             49*weights[0][1]*100,49*weights[0][2]*100)>0
for x,y in D:
    terms = []
    for (a,b),w in zip(reps,weights):
        t = (a*x+b*y) % 7
        terms.append(mul(w,C[min(t,7-t)]))
    assert tuple(map(sum,zip(*terms))) == (602*int(x==y==0),0,0), (x,y)
print("PASS: positive spectrum on all 33 modes, all 27 moments, theta(Q) > 5.21")

# Reconstruct the quotient dual on the 48 remaining vertices. Generate the
# signed coordinate action on triples and then project it to quotient letters.
def move(i):
    x,y = Q[i]
    a,b,c = y,0,x
    return Q.index(((b-2*a) % 7,(c-3*a) % 7))


entries = {}
path = Path(__file__).resolve().parents[1]/"data/quotient_weights.txt"
for line in path.read_text().splitlines():
    i,j,v = map(int,line.split())
    for _ in range(6):
        assert 0 < i < 49 and 0 < j < 49 and diff(Q[i],Q[j]) in D-{zero}
        for pair in ((i,j),(j,i)):
            assert entries.setdefault(pair,v) == v
        i,j = move(i),move(j)
assert len(entries) == 48*26-26
A = [[(364500000 if i==j else entries.get((i,j),0))-70000000
      for j in range(1,49)] for i in range(1,49)]
# Fraction-free elimination. Each pivot is a leading principal minor.
prev = 1
for k in range(48):
    pivot = A[k][k]
    assert pivot > 0
    for i in range(k+1,48):
        for j in range(i,48):
            num = pivot*A[i][j] - A[k][i]*A[k][j]
            val,rem = divmod(num,prev)
            assert rem == 0
            A[i][j] = val
    prev = pivot
print("PASS: 48 positive principal pivots, theta(Q minus a vertex) <= 729/140")

orbits = []
remaining = set(bad)
while remaining:
    a,b = min(remaining)
    orbits.append((a,b))
    orbit = set()
    for _ in range(6):
        orbit.add((a,b))
        a,b = b,(-2*a-3*b) % 7
    assert orbit <= remaining and (a,b) == orbits[-1]
    remaining -= orbit
assert orbits == [(0,1),(0,3),(1,3),(1,5),(2,2),(3,4)]
print("PASS: six bad-frequency orbits",orbits)
