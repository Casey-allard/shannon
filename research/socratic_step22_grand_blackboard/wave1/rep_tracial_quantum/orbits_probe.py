import itertools
from collections import defaultdict
V3 = list(itertools.product(range(-3,4), repeat=3))
V4 = list(itertools.product(range(-3,4), repeat=4))
def adj(x): return all(abs(c)<=1 for c in x) and any(c!=0 for c in x)
for n,V in ((3,V3),(4,V4)):
    A=[x for x in V if not adj(x)]
    print("n",n,"|V|",len(V),"|A|",len(A))
    print("  orbits V:",len(set(tuple(sorted(abs(c) for c in x)) for x in V)))
    print("  orbits A:",len(set(tuple(sorted(abs(c) for c in x)) for x in A)))
for n,V in ((3,V3),(4,V4)):
    A=[x for x in V if not adj(x)]
    S=set()
    for x in A:
        for y in A:
            c1=tuple(sorted((abs(x[i]),abs(y[i])) for i in range(n)))
            c2=tuple(sorted((abs(y[i]),abs(x[i])) for i in range(n)))
            S.add(min(c1,c2))
    print("n",n,"Bn pair orbits on A x A (with global swap):",len(S))
