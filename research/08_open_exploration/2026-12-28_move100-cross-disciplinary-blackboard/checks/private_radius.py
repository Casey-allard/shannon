"""Exact controls for PRIVATE_RADIUS.md and the archived C7 cube packings."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

if not __debug__:
    raise RuntimeError("enable assertions")

# cos(pi/7) is the largest root of 8x^3-4x^2-4x+1.
# Polynomial increasing above .9. Use a rational endpoint for T.
f = lambda x: 8*x**3-4*x**2-4*x+1
c = Q(901,1000)
assert f(Q(9,10))<0<f(c)
T = Q(3318,1000)
assert 7*c/(1+c)<T and 1/(2*c)>Q(11,20)
# Log convex in log s, checked at .55 and 1.
for s,r in [(Q(11,20),Q(1078,1000)),(Q(1),Q(1))]:
    assert s*r**8>=1
    assert (T*(1+r)/7)**8*T*(1+2*s)/7<1
    assert 7*(1+2*s*s)<3*(1+2*s)**2


def profiles(code,q):
    d = len(code[0])
    counts = Counter()
    for z in product(range(q),repeat=d):
        Ds = tuple(sorted(sum(a!=b for a,b in zip(z,x)) for x in code
                          if all((a-b)%q in (0,1,q-1) for a,b in zip(z,x))))
        assert Ds
        if z in code:
            assert Ds==(0,)
        counts[Ds]+=1
    return counts


path = Path(__file__).resolve().parents[4]/"search/upper/c7_cube_33_orbits.txt"
data = {row[0]:row[3:] for line in path.read_text().splitlines()
        if (row:=line.split()) and row[0] in ("467","928")}
assert len(data)==2
for idx,words in data.items():
    C = [(i,j//7,j%7) for i,h in enumerate(words) for j in range(49) if int(h,16)>>j&1]
    assert len(C)==33
    counts = profiles(C,7)
    assert sum(v for k,v in counts.items() if len(k)==1)==33
    assert counts[(2,3)]>0
    s = Q(3,5)
    assert min(sum(s**i for i in k) for k in counts)==s**2+s**3<1
    assert 33*((1+2*s)/7)**3>1
    print(idx, "33 centers, 310 multiply covered, minimum at .60", s**2+s**3)
assert profiles([(0,),(2,),(4,)],7)==Counter({(0,):3,(1,):2,(1,1):2})
for code in [[(i,2*i%5) for i in range(5)],
             [(i,2*i%5,j,(2*j+i*i)%5) for i,j in product(range(5),repeat=2)]]:
    # At the pentagon threshold s^2 = 1-s.
    for ds in profiles(code,5):
        a,b = 0,0
        for degree in ds:
            u,v = 1,0
            for _ in range(degree):
                u,v = v,u-v
            a,b = a+u,b+v
        assert (a,b)==(1,0)
print("Private fibers, rational margins and both pentagon fields passed")

# Every syndrome occurs and only the zero syndrome is private.
columns = [(1,0),(0,1),(1,2),(1,4),(3,1)]
hist = Counter(tuple(sum(x*y for x,y in zip(z,row))%7 for row in zip(*columns))
               for z in product((-1,0,1),repeat=5))
assert len(hist)==49 and hist[(0,0)]==1
assert all(c>1 for h,c in hist.items() if h!=(0,0))
assert 343**3>33**5
print("Length-five syndrome multiplicities", sorted(Counter(hist.values()).items()))

# Full list census, including targets outside the code.
import json
witness = path.parents[2]/"research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"
C = list(map(tuple,json.loads(witness.read_text())["vertices"]))
assert len(set(C))==len(C)==367
lists = {}
for x in C:
    for delta in product((-1,0,1),repeat=5):
        z = tuple((a+b)%7 for a,b in zip(x,delta))
        lists.setdefault(z,[]).append(x)
assert len(lists)==7**5 and all(lists[x]==[x] for x in C)
private = [(z,L[0]) for z,L in lists.items() if len(L)==1 and z!=L[0]]
assert private==[((1,5,1,3,0),(1,5,1,2,0))]
assert 366*((1+2*Q(575,1000))/7)**5>1
print("All 16807 targets checked, unique private exterior pair:",private)
