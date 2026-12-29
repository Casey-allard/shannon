"""B145 and B146. Reuse the interval certificate for partial transforms."""
from itertools import permutations
from pool_tail import F, Q, K, u, cosine, W, interval, product

# One-board dual. Frequencies act on (x,t) with t=x+y.
for x,t in product(range(1,7),range(1,7)):
    if K[x][(t-x)%7].hi:
        gap = sum(w*(cosine[(a*x+b*t)%7]-cosine[b*t%7])
                  for a,b,w in ((1,1,6),(1,5,4),(3,6,1)))
        assert gap.hi < -1

# Ordered pair in three positions. The second board has two directions.
zero = (0,0)
g = {}
for i,j in permutations(range(3),2):
    for d in ((1,2),(2,1)):
        for t,s in product(Q,(-1,0,1)):
            if not W[t].hi:
                continue
            z = [zero]*3
            z[i],z[j] = (0,t),tuple(s*x%7 for x in d)
            z = tuple(z)
            weight = W[t]*(u if s else 1)/12
            g[z] = g.get(z,interval(0))+weight
fibers = [interval(0) for _ in Q]
for z,w in g.items():
    v = 2*sum(x+y for x,y in z)%7
    fibers[v] += w
    if not v:
        assert z==(zero,)*3
    else:
        bound = interval(1)
        for x,y in z:
            bound *= K[x][y]
        assert w.hi < bound.lo
    if v in (1,6):
        assert sum(x!=0 for x,y in z)==1
assert all(w.lo<=1<=w.hi for w in fibers)
print("Single-board rigidity and two-board envelope",len(g),"atoms")

for j in (1,2,3):
    avg = sum((interval(1) if h==0 else u if h in (1,6) else interval(0))
              for h in (j*sum(s)%7 for s in product((-1,1),repeat=3)))/8
    fiber = sum(K[x][y] for x,y in product(Q,repeat=2) if 2*(x+y)%7==j)
    cost = fiber.hi if j==1 else F(".87")
    assert (2*cost)**3*avg.hi < F(".93")
    print("Monochromatic triple",j,"cost upper",float((2*cost)**3*avg.hi))
for a,b in ((1,2),(1,3),(2,3)):
    assert (2*a-b)%7==0 or (2*b+a)%7==0 or (2*a+b)%7==0


# Port magnitude 3 corresponds to |x+y|=2 and magnitude 2 to |x+y|=1.
for j in Q:
    weights = [W[i]*W[(j+2*i)%7]*W[j] for i in Q]
    if not sum(weights).hi:
        continue
    for h,ratio in ((2,F(".555")),(1,F(".863"))):
        sq = sum(weights[i]*weights[l]*cosine[((i-l)*h)%7] for i,l in product(Q,repeat=2))
        assert sq.hi < ratio**2*sum(weights).lo**2
assert 3*8*F(".555")**2*F(".863")*u.hi/4 < F(".89")
print("Two threes and a two cost below .89")

# Gemini G66. A shorter dual and a symmetrized transversal.
from collections import Counter
for x,y in product(range(1,7),Q):
    if K[x][y].hi and (x+y)%7:
        gap = (3*(cosine[(2*x+y)%7]-cosine[(x+y)%7])
               +2*(cosine[(x+2*y)%7]-cosine[(2*x+2*y)%7]))
        assert gap.hi < -F(".22")
counts = Counter()
for order in permutations(range(3)):
    for swaps in product(range(2),repeat=3):
        path = [[0]*6]
        for i in order:
            for j in (swaps[i],1-swaps[i]):
                v = path[-1].copy()
                v[2*i+j] = 1
                path.append(v)
        for v,w in product(path,repeat=2):
            counts[tuple((i-j)%7 for i,j in zip(v,w))] += 1
for z,n in counts.items():
    if not any(z):
        assert n==336
        continue
    bound = interval(1)
    for x,y in zip(z[::2],z[1::2]):
        bound *= K[x][y]
    assert F(n,336)<bound.lo, (z,n,bound.lo)
print("G66 two-frequency dual and transversal envelope",len(counts),"atoms")
