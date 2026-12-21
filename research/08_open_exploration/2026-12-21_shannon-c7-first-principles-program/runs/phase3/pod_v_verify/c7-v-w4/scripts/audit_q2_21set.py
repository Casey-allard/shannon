#!/usr/bin/env python3
"""Independent verification of w1 phase3 21-set in Q_H^2 (G' indices -> allowed
original indices -> Q^2 vertices) and of the 20-set lower bound."""
import json, itertools, math, os
CR="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program"
P=7
def conn(b,c):
    S=set()
    for x in itertools.product((-1,0,1),repeat=3):
        if x==(0,0,0): continue
        S.add(((x[1]-b*x[0])%P,(x[2]-c*x[0])%P))
    return S
S=conn(2,3); S0=S|{(0,0)}
V=list(itertools.product(range(P),repeat=2))
def q2_indep(idxs):
    pts=[(V[i//49],V[i%49]) for i in idxs]
    assert len(set(pts))==len(pts)
    for i in range(len(pts)):
        for j in range(i+1,len(pts)):
            (a,b),(c,d)=pts[i],pts[j]
            da=((c[0]-a[0])%P,(c[1]-a[1])%P); db=((d[0]-b[0])%P,(d[1]-b[1])%P)
            if da in S0 and db in S0: return False,(i,j)
    return True,None
meta=json.load(open(CR+"/runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_meta.json"))
allowed=meta["allowed"]
best=json.load(open(CR+"/runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_ils_cpp.json"))
gidx=[int(x) for x in open(CR+"/runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_ils_best_vertices.txt").read().split()]
orig=[allowed[i] for i in gidx]
total=[0]+orig
ok,conf=q2_indep(total)
# also verify phase2 20-set
d20=json.load(open(CR+"/runs/phase2/pod_l_lower/members/c7-l-w1/outputs/q2_ils.json"))
idx20=[V.index(tuple(p[0]))*49+V.index(tuple(p[1])) for p in d20["points"]]
ok20,conf20=q2_indep(idx20)
print(json.dumps({"Gprime_size":len(gidx),"Gprime_set_independent_in_Gprime":q2_indep(orig)[0],"total_Q2_size":len(total),"total_independent":ok,"conflict_if_any":conf,
 "q2_alpha_lower":len(total),"q2_alpha_upper_fiber_bound":24,"rate_sqrt21":math.sqrt(21),
 "phase2_20set_independent":ok20,"index_set_size":len(set(total))},indent=2))
