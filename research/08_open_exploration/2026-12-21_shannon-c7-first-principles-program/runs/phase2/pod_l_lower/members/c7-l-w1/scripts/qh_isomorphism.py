import itertools, json, math, time, numpy as np
from qh_common import *
verts=verts2(); idx={v:i for i,v in enumerate(verts)}
sizes=[]; Ss=[]
for B in B_LINES:
    S=quotient_S(B); Ss.append(frozenset(S))
    # symmetry check
    sym=all(((-x[0])%7,(-x[1])%7) in S for x in S)
    print("B",B,"|S|",len(S),"sym",sym,"0in",(0,0) in S)
print("distinct S sets:",len(set(Ss)))
# linear equivalence via all GL(2,7) elements
GL=list(gl2_elements())
print("GL size",len(GL))
# For each M, compute image of each S; compare sets
mats={}
for Mi,M in enumerate(GL):
    imgs=[]
    for S in Ss:
        im=frozenset(apply_gl(M,x) for x in S)
        imgs.append(im)
    for i in range(8):
        for j in range(8):
            if imgs[i]==Ss[j]:
                mats.setdefault((i,j),[]).append(M)
classes=[]
assigned=[-1]*8
for i in range(8):
    if assigned[i]>=0: continue
    ci=len(classes); classes.append([i]); assigned[i]=ci
    for j in range(i+1,8):
        if assigned[j]<0 and (i,j) in mats:
            assigned[j]=ci; classes[-1].append(j)
print("linear-equivalence classes (GL(2,7)):",classes)
for (i,j),ms in sorted(mats.items()):
    if i<j and len(ms)>0:
        print("equiv",i,B_LINES[i],"~",j,B_LINES[j],"count",len(ms),"example",ms[0])
# stabilizers
for i in range(8):
    print("H",B_LINES[i],"linear stabilizer size",len(mats.get((i,i),[])))
# invariants: number of independent 4-sets and their orbit-ish difference multiset
inv=[]
for i,B in enumerate(B_LINES):
    S=S0(B)
    indep4=[]
    for comb in itertools.combinations(range(49),4):
        pts=[verts[k] for k in comb]
        ok=True
        for a in range(4):
            for b in range(a+1,4):
                d=((pts[b][0]-pts[a][0])%7,(pts[b][1]-pts[a][1])%7)
                if d in S: ok=False; break
            if not ok: break
        if ok: indep4.append(comb)
    inv.append({'H':B,'num_indep4':len(indep4)})
    print("H",B,"num independent 4-sets",len(indep4))
# difference-multiset of independent 4-sets (sum over all 4-sets of multiset of pairwise differences up to sign/GL?)
from collections import Counter
sig=[]
for i,B in enumerate(B_LINES):
    S=S0(B); cnt=Counter()
    for comb in itertools.combinations(range(49),4):
        pts=[verts[k] for k in comb]
        ok=True
        for a in range(4):
            for b in range(a+1,4):
                d=((pts[b][0]-pts[a][0])%7,(pts[b][1]-pts[a][1])%7)
                if d in S: ok=False; break
            if not ok: break
        if ok:
            for a in range(4):
                for b in range(a+1,4):
                    dx=(pts[b][0]-pts[a][0])%7; dy=(pts[b][1]-pts[a][1])%7
                    dx=min(dx,7-dx); dy=min(dy,7-dy)
                    cnt[tuple(sorted((dx,dy)))]+=1
    sig.append(tuple(sorted(cnt.items())))
print("independent-4-set difference signature classes:")
classes2=[]
a2=[-1]*8
for i in range(8):
    if a2[i]>=0: continue
    c=len(classes2); classes2.append([i]); a2[i]=c
    for j in range(i+1,8):
        if a2[j]<0 and sig[i]==sig[j]: a2[j]=c; classes2[-1].append(j)
print(classes2)
with open('outputs/qh_isomorphism.json','w') as f:
    json.dump({'B_LINES':B_LINES,'linear_classes':classes,'linear_equiv_counts':{f"{i},{j}":len(mats.get((i,j),[])) for i in range(8) for j in range(8) if mats.get((i,j))},'invariants':inv},f,indent=1)
