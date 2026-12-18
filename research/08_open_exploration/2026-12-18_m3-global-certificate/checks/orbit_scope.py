#!/usr/bin/env python3
"""Stage 2 scope: orbit counts of the degree<=4 monomial space under Aut(C7^3).

We use Burnside on multisets of vertices of size k (k=0..4).  These are exactly the
translation/symmetry-invariant monomial orbits of degree k.  The result tells us the
size of the first level beyond the level-0 DNN LP before choosing a formulation.
"""
import itertools, json
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
N=7**3
VERT=list(itertools.product(range(7),repeat=3))
POS={v:i for i,v in enumerate(VERT)}
GROUP=[]
for perm in itertools.permutations(range(3)):
    for signs in itertools.product((1,-1),repeat=3):
        for trans in VERT:
            g=np.empty(N,dtype=np.int16)
            for i,v in enumerate(VERT):
                g[i]=POS[tuple((signs[j]*v[perm[j]]+trans[j])%7 for j in range(3))]
            GROUP.append(g)
assert len(GROUP)==16464 and len({g.tobytes() for g in GROUP})==16464

def multiset_orbit_count(k):
    acc=0
    for g in GROUP:
        seen=np.zeros(N,dtype=bool); cycles=[]
        for i in range(N):
            if not seen[i]:
                j=i; l=0
                while not seen[j]: seen[j]=True; j=g[j]; l+=1
                cycles.append(l)
        dp=[0]*(k+1); dp[0]=1
        for l in cycles:
            if l<=k:
                for r in range(l,k+1): dp[r]+=dp[r-l]
        acc+=dp[k]
    q,rem=divmod(acc,len(GROUP)); assert rem==0
    return q

if __name__=='__main__':
    counts={k:multiset_orbit_count(k) for k in range(4+1)}
    print(json.dumps(counts,indent=2))
    out={'group_order':len(GROUP),'vertices':N,'multiset_orbits_by_degree':counts,
         'monomial_dim_degree_le_2':sum(counts[k] for k in range(3)),
         'monomial_dim_degree_le_4':sum(counts[k] for k in range(5))}
    print(json.dumps(out,indent=2))
    (HERE/'orbit_scope.json').write_text(json.dumps(out,indent=2)+'\n')
