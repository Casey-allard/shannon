import json, itertools, numpy as np
from qh_common import *
B=B_LINES[0]; S0set=S0(B); verts=verts2(); idx2={v:i for i,v in enumerate(verts)}
# Q^2 vertices indexed a*49+b (a,b are indices in verts=Z7^2)
def q2_adjacent(i,j):
    a,b=divmod(i,49); c,d=divmod(j,49)
    da=((verts[c][0]-verts[a][0])%7,(verts[c][1]-verts[a][1])%7)
    db=((verts[d][0]-verts[b][0])%7,(verts[d][1]-verts[b][1])%7)
    return da in S0set and db in S0set
# closed neighborhood of 0 (index 0*49+0=0)
closed0=[j for j in range(2401) if j==0 or q2_adjacent(0,j)]
allowed=[j for j in range(2401) if j not in set(closed0)]
n=len(allowed); pos={v:i for i,v in enumerate(allowed)}
print("n allowed",n,"closed0",len(closed0))
# conflict edges among allowed
ce=[]; ne=0
for ii in range(n):
    vi=allowed[ii]; a,b=divmod(vi,49)
# build via shifts
conf=set()
for vi in allowed:
    a,b=divmod(vi,49)
    for da in S0set:
        aa=idx2[((verts[a][0]+da[0])%7,(verts[a][1]+da[1])%7)]
        for db in S0set:
            bb=idx2[((verts[b][0]+db[0])%7,(verts[b][1]+db[1])%7)]
            v=aa*49+bb
            j=pos.get(v)
            if j is not None and j>pos[vi]:
                conf.add((pos[vi],j))
print("conflict edges",len(conf))
# complement edges = all pairs not conflict
allpairs=n*(n-1)//2
comp=[]
for i in range(n):
    for j in range(i+1,n):
        if (i,j) not in conf: comp.append((i,j))
print("complement edges",len(comp),"expected",allpairs-len(conf))
assert len(comp)==allpairs-len(conf)
# save conflict edge list binary-ish text and complement
with open('outputs/q2_sub_conflict_edges.txt','w') as f:
    for i,j in sorted(conf): f.write(f"{i} {j}\n")
with open('outputs/q2_sub_complement_edges.txt','w') as f:
    for i,j in comp: f.write(f"{i} {j}\n")
# known 20-set from phase2
import os
p20='../../../../phase2/pod_l_lower/members/c7-l-w1/outputs/q2_ils.json'
with open(p20) as f: d=json.load(f)
pts=[(tuple(p[0]),tuple(p[1])) for p in d['points']]
# convert point (u,v) with u,v in Z7^2 to Q^2 index
def q2_index(pt):
    u,v=pt
    a=idx2[u]; b=idx2[v]; return a*49+b
S=[q2_index(p) for p in pts]
assert len(set(S))==20
# translate so that first point becomes 0
p0=S[0]
a0,b0=divmod(p0,49)
def translate_point(s,shift):
    a,b=divmod(s,49); c,e=divmod(shift,49)
    na=idx2[((verts[a][0]+verts[c][0])%7,(verts[a][1]+verts[c][1])%7)]
    nb=idx2[((verts[b][0]+verts[e][0])%7,(verts[b][1]+verts[e][1])%7)]
    return na*49+nb
# shift = -p0 in Z7^4: shift components
a0,b0=divmod(p0,49)
sa=(-verts[a0][0])%7,(-verts[a0][1])%7; sb=(-verts[b0][0])%7,(-verts[b0][1])%7
shift=idx2[sa]*49+idx2[sb]
Sshift=[translate_point(s,shift) for s in S]
assert 0 in Sshift
allowed_set=set(allowed)
assert all(s==0 or s in allowed_set for s in Sshift)
inc=[pos[s] for s in Sshift if s!=0]
assert len(inc)==19
print("translated 20-set contains0; 19 clique vertices in H")
with open('outputs/q2_meta.json','w') as f:
    json.dump({'n_allowed':n,'allowed':allowed,'n_conflict_edges':len(conf),'n_complement_edges':len(comp),'incumbent_total':20,'incumbent_clique_H':inc,'incumbent_set_Q2':Sshift,'B':B},f,indent=1)
