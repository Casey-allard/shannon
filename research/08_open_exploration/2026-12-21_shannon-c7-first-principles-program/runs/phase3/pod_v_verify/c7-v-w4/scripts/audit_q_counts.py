#!/usr/bin/env python3
"""Independent counts of independent sets in Q_H (H=(1,2,3))."""
import itertools, json
from fractions import Fraction
P=7
def conn(b,c):
    S=set()
    for x in itertools.product((-1,0,1),repeat=3):
        if x==(0,0,0): continue
        S.add(((x[1]-b*x[0])%P,(x[2]-c*x[0])%P))
    return S
S=conn(2,3); S0=S|{(0,0)}
V=list(itertools.product(range(P),repeat=2))
def indep_pair(a,b):
    d=((b[0]-a[0])%P,(b[1]-a[1])%P); return d not in S0
counts={k:0 for k in range(7)}
# k=0..2 direct then DFS
counts[0]=1; counts[1]=49
counts[2]=sum(1 for a,b in itertools.combinations(range(49),2) if indep_pair(V[a],V[b]))
# DFS enumerate independent sets up to size 6 with ordering
def dfs(start, chosen):
    counts[len(chosen)]+=1 if len(chosen)>2 else 0
    if len(chosen)>=6: return
    for v in range(start,49):
        if all(indep_pair(V[u],V[v]) for u in chosen):
            chosen.append(v); dfs(v+1,chosen); chosen.pop()
dfs(0,[])
out={"counts":counts,"alpha_is_4":counts[5]==0 and counts[4]>0,
     "total_independent_sets":sum(counts.values())}
th=__import__('auditlib').theta_c7(60); thQ=th**3/7
out["theta_Q"]=str(thQ); out["rational_upper_437986921_over_83956736"]=float(Fraction(437986921,83956736)); out["rational_upper_minus_thetaQ"]=float(Fraction(437986921,83956736))-float(thQ)
print(json.dumps(out,indent=2))
