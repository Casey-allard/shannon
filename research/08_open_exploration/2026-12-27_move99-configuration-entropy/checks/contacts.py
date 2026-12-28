"""Read the 367-word witness directly. Check all arcs and small legal masks."""
from itertools import combinations, product
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("Run without -O")


def near(a,b,q):
    return (a-b)%q in (0,1,q-1)


def independent(C,q):
    return all(any(not near(a,b,q) for a,b in zip(x,y))
               for x,y in combinations(C,2))


def arcs(C,q,i):
    return [(j,k) for j,x in enumerate(C) for k,y in enumerate(C)
            if (y[i]-x[i])%q == 2 and
            all(h == i or near(x[h],y[h],q) for h in range(len(x)))]


def reach(edges):
    found = {0}
    while True:
        more = {b for a,b in edges if a in found} - found
        if not more:
            return len(found)
        found.update(more)


def check(C,q):
    assert independent(C,q)
    sizes = []
    for i in range(len(C[0])):
        edges = arcs(C,q,i)
        sizes.append(len(edges))
        assert reach(edges) == reach([(b,a) for a,b in edges]) == len(C)
    return sizes


root = next(p for p in Path(__file__).resolve().parents if (p/'lakefile.toml').exists())
C = json.loads((root/'external/c7_proof_bundle/certificates/witness_k5_367.json').read_text())['words']
assert len(C)==367 and all(len(x)==5 and set(x)<=set(range(7)) for x in C)
assert check(C,7) == [977,978,972,977,974]
other = root/'research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt'
D = [list(map(int,row.split())) for row in other.read_text().splitlines()]
assert len(D)==367 and independent(D,7)
mins=[]
for axis in range(5):
    edges=arcs(D,7,axis)
    sizes=[]
    for v in range(367):
        found={v}
        while True:
            more={b for a,b in edges if a in found}-found
            if not more:
                break
            found.update(more)
        sizes.append(len(found))
    mins.append(min(sizes))
print('Stage 12 minima',mins)
assert mins==[367,367,1,1,367]
P = [(i,(2*i)%5) for i in range(5)]
assert check(P,5)==[5,5]
print("PASS: all five 367-word contact graphs and both pentagon graphs strongly connected")

count=0
for q,words in [(5,P),(7,json.loads((root/'external/c7_proof_bundle/certificates/witness_k2_10.json').read_text())['words'])]:
    assert independent(words,q)
    for i in (0,1):
        edges=arcs(words,q,i)
        for bits in product((0,1),repeat=len(words)):
            moved=[tuple(v+bit*(j==i) for j,v in enumerate(w)) for w,bit in zip(words,bits)]
            assert independent(moved,q)==all(bits[a]<=bits[b] for a,b in edges)
            count+=1
print("PASS: legal mask criterion on",count,"single-axis assignments")
