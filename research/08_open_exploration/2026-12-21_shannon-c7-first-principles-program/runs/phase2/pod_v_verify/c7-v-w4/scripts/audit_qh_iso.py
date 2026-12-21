#!/usr/bin/env python3
"""Independent check: all eight Q_H are isomorphic via GL(2,7) on Z7^2;
count independent 4-sets (alpha=4 => these are maximum codes)."""
import itertools, json
P=7
LINES=[(1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)]
def conn(b,c):
    S=set()
    for x in itertools.product((-1,0,1),repeat=3):
        if x==(0,0,0): continue
        S.add(((x[1]-b*x[0])%P,(x[2]-c*x[0])%P))
    return frozenset(S)
Ss=[conn(b,c) for _,b,c in LINES]
GL=[(a,b,c,d) for a in range(P) for b in range(P) for c in range(P) for d in range(P) if (a*d-b*c)%P!=0]
def apply(M,s):
    a,b,c,d=M; x,y=s
    return ((a*x+b*y)%P,(c*x+d*y)%P)
# map each S to class; count GL maps between S0 and each
counts={}
for j,Sj in enumerate(Ss):
    cnt=sum(1 for M in GL if frozenset(apply(M,x) for x in Ss[0])==Sj)
    counts[str(LINES[j])]=cnt
# independent 4-set counts for S0
S0=Ss[0]
verts=list(itertools.product(range(P),repeat=2))
cnt4=0; indep4=[]
for comb in itertools.combinations(range(49),4):
    pts=[verts[k] for k in comb]
    ok=all(((pts[b][0]-pts[a][0])%P,(pts[b][1]-pts[a][1])%P) not in S0 for a in range(4) for b in range(a+1,4))
    if ok: cnt4+=1; indep4.append(comb)
out={"GL_size":len(GL),"maps_S0_to_line":counts,
     "all_eight_one_GL_class": all(v>0 for v in counts.values()),
     "num_independent_4sets_Q_H0":cnt4}
print(json.dumps(out,indent=2))
