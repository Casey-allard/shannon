#!/usr/bin/env python3
"""Materialize + verify the best structured d=6 code found (order-49 subgroup, 22 cosets)."""
import json, itertools, hashlib, time
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
P=7; D=6

def dcyc(a,b):
    dx=abs(a-b); return min(dx,7-dx)

def direct_ok(points):
    for i in range(len(points)):
        a=points[i]
        for j in range(i+1,len(points)):
            b=points[j]
            if all(dcyc(a[k],b[k])<=1 for k in range(D)):
                return False,(i,j)
    return True,None

def bigint_ok(points):
    M=len(points); nbytes=(M+7)//8
    bufs=[[bytearray(nbytes) for _ in range(7)] for _ in range(D)]
    for j,pt in enumerate(points):
        bi=j>>3; bit=1<<(j&7)
        for k in range(D): bufs[k][pt[k]][bi]|=bit
    masks=[[int.from_bytes(row[v],"little") for v in range(7)] for row in bufs]
    for j,pt in enumerate(points):
        cand=None
        for k in range(D):
            v=pt[k]; near=masks[k][(v-1)%7]|masks[k][v]|masks[k][(v+1)%7]
            cand=near if cand is None else (cand&near)
            if (cand&(cand-1))==0: break
        if cand&(cand-1):
            oth=cand^(1<<j); low=oth&-oth; kk=low.bit_length()-1
            return False,(j,kk)
    return True,None

rec=json.loads((HERE/'best_order49_record.json').read_text())
R=np.array(rec['R'],dtype=np.int64); piv=rec['piv']; sol=rec['sol']
free=[j for j in range(D) if j not in piv]
Q=7**len(free); reps=np.zeros((Q,D),dtype=np.int64); ids=np.arange(Q); tmp=ids.copy()
for j in free:
    reps[:,j]=tmp%7; tmp//=7
# subgroup elements K = row span of R
subgroup=[]
for coeff in itertools.product(range(P),repeat=len(piv)):
    v=[0]*D
    for a,row in zip(coeff,R):
        for j in range(D): v[j]=(v[j]+int(a)*int(row[j]))%P
    subgroup.append(tuple(v))
assert len(set(subgroup))==49 and (0,)*D in subgroup
points=set()
for cid in sol:
    r=reps[cid]
    for h in subgroup:
        points.add(tuple((int(r[j])+h[j])%P for j in range(D)))
points=sorted(points)
print('cosets',len(sol),'subgroup',len(subgroup),'lift points',len(points),'expected',len(sol)*len(subgroup))
assert len(points)==len(sol)*len(subgroup)==1078
d_ok,pair=direct_ok(points); print('direct_ok',d_ok,pair)
b_ok,pairb=bigint_ok(points); print('bigint_ok',b_ok,pairb)
assert d_ok and b_ok
# H avoids box check
assert all(not any(h) or any(x not in (0,1,6) for x in h) for h in subgroup)
# check union of H-cosets invariance
S=set(points)
for h in subgroup:
    assert {tuple((p[j]+h[j])%7 for j in range(D)) for p in S}==S
w={"witness_id":"lq-p3-w16-d6-M1078-order49-quotient-v1","kind":"discrete_z7","d":6,"claimed_M":1078,
   "points":[list(p) for p in points],
   "source":{"pod":"pod3_d6_support","agent":"lq-p3-w16","method":"order-49 subgroup H<=Z7^6; independent set of 22 cosets in quotient graph (heuristic max; not proven optimal); lift union of cosets"},
   "notes":"Lift of 22-coset independent set in Z7^6/H for RREF subgroup rows "+json.dumps(R.tolist())+"; every point-set is H-invariant. Direct cyclic + bigint checks pass. 1078 < M1120 baseline; no >1120 structured code found."}
p=HERE/'lq-p3-w16-d6-M1078-order49-quotient-v1.json'
data=json.dumps(w,separators=(',',':')).encode()
p.write_bytes(data)
print('wrote',p.name,'sha256',hashlib.sha256(data).hexdigest())
out={"cosets":len(sol),"subgroup_order":len(subgroup),"M":len(points),"R":R.tolist(),"piv":piv,
     "coset_ids":sorted(sol),"direct_ok":d_ok,"bigint_ok":b_ok,"witness_path":p.name,
     "sha256":hashlib.sha256(data).hexdigest(),
     "is_H_invariant":True,
     "baseline_check":{"M":1078,"d":6,"beats_baseline":1078*10**96>32588407547461085**6,"minimal_M_to_beat":1198},
     "comparison_to_M1120": "1078 < 1120; no structured code beating M1120 was found in the searched order-7/order-49 subgroups."}
(HERE/'materialize_best_results.json').write_text(json.dumps(out,indent=1))
print(json.dumps(out['baseline_check']))
