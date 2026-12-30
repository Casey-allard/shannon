"""Exact finite checks for the paired phase examples and the layered table."""
from itertools import product, combinations
from collections import Counter

def close(a, b, m):
    return all((x-y)%m in (0, 1, m-1) for x,y in zip(a,b))

for kind in (0,1):
    words = {(x,y): (x,y,(x+y)%7,(x+2*y)%7) if kind else
             (x,y,(2*x+2*y)%7,(2*x-2*y)%7) for x,y in product(range(7),repeat=2)}
    D = {(1,0),(6,0),(1,6),(6,1)} if kind else set()
    for a,b in combinations(words,2):
        diff = tuple((x-y)%7 for x,y in zip(a,b))
        assert close(words[a],words[b],7) == (diff in D)
    for i,j in combinations(range(4),2):
        assert len({(v[i],v[j]) for v in words.values()})==49
    kept = [v for (x,y),v in words.items() if not kind or x in (0,2,4)]
    assert all(not close(a,b,7) for a,b in combinations(kept,2))
    print("Phase", "AB"[kind], "retained", len(kept))

for m,code in [(5,[(i,2*i%5) for i in range(5)]),
               (7,[(0,0),(0,2),(1,4),(2,6),(2,1),(3,3),(4,5),(4,0),(5,2),(6,4)])]:
    # Empty-prefix clones are pairwise nonadjacent. The other level is the cycle.
    E = [((0,i),x,(1,x)) for i,x in product(range(m),repeat=2)]
    E += [((1,x),y,(0,0)) for x,y in code]
    def linked(i,j):
        return i==j or (i[0]==j[0]==1 and close(i,j,m))
    for (i,x,j),(a,y,b) in combinations(E,2):
        if linked(i,a) and close((x,),(y,),m):
            assert j!=b and linked(j,b)
    assert Counter(i[0] for i,x,j in E)=={0:m*m,1:len(code)}
    print("Cycle", m, "legal transitions",len(E))

# Root is 5. Colors of the original physical pentagon labels.
colors = (0,0,2,2,4)
edges = [(5,colors[i],i) for i in range(5)]+[(i,colors[2*i%5],5) for i in range(5)]
def pent(i,j):
    return i==j or (5 not in (i,j) and close((i,),(j,),5))
for (i,x,j),(a,y,b) in combinations(edges,2):
    if pent(i,a) and close((x,),(y,),7):
        assert j!=b and pent(j,b)
for step in (1,2):
    for i in range(5):
        assert not close((colors[2*i%5] if step==1 else colors[i],),
                         (colors[2*(i+1)%5] if step==1 else colors[(i+2)%5],),7)
assert 3.318**2 < 9*5/4
print("Pentagon state control on seven letters verified")
