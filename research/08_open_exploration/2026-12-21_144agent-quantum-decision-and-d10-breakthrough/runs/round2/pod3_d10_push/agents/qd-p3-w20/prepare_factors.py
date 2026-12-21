#!/usr/bin/env python3
"""Prepare exact factor codes d=1..9 for round-2 d10 split analysis.
Sources (read-only):
 - d1 M3: constructed {0,2,4} (verified independent & maximal)
 - d2 M10, d3 M33: exact max independent sets found by HiGHS MILP on C7^d
 - d4 M108: prior campaign seeds/d4_M108.txt
 - d5 M367: campaign seeds/d5_M367.txt
 - d6 M1120: campaign seeds/d6_M1120.json
 - d7 M3686: prior campaign seeds/d7_M3686.txt
 - d8 M12143: campaign seeds/d8_M12143.txt (skip # comments)
 - d9: round-1 witnesses M39652 (Gao canonicalPS), M39644 (Gao seed), and product 39636=A108 x B367
Saves factor_d<d>.npy (int8 coords) and factors_meta.json.
"""
import numpy as np, json, os, itertools
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix
W=os.path.dirname(os.path.abspath(__file__))
ROOT="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
CAMP=ROOT+"/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
PRIOR=ROOT+"/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
R1=CAMP+"/runs/round1/pod3_lower_bound/agents/qd-p3-w20"
def cyc_mat(arr):
    diff=np.abs(arr[:,None,:]-arr[None,:,:]); return np.minimum(diff,7-diff)
def is_indep(pts):
    a=np.array(pts,dtype=np.int64); n=len(a)
    if n==0: return True,0
    for i in range(0,n,800):
        block=a[i:i+800]
        diff=np.abs(block[:,None,:]-a[None,:,:]); diff=np.minimum(diff,7-diff)
        conf=(diff<=1).all(axis=2)
        gi=np.arange(i,min(i+800,n))[:,None]; gj=np.arange(n)[None,:]
        conf &= (gi!=gj)
        if conf.any(): return False,int(conf.sum()//2)
    return True,0
def solve_max_indep(d,tl=120):
    pts=list(itertools.product(range(7),repeat=d)); n=len(pts); arr=np.array(pts,dtype=np.int64)
    diff=np.abs(arr[:,None,:]-arr[None,:,:]); diff=np.minimum(diff,7-diff)
    conf=(diff<=1).all(axis=2); iu=np.triu_indices(n,1); mask=conf[iu]
    ei=iu[0][mask]; ej=iu[1][mask]; rows=len(ei)
    data=np.ones(2*rows); rr=np.concatenate([np.arange(rows),np.arange(rows)]); cc=np.concatenate([ei,ej])
    M=csr_matrix((data,(rr,cc)),shape=(rows,n))
    res=milp(c=-np.ones(n),integrality=np.ones(n),bounds=Bounds(0,1),
             constraints=LinearConstraint(M,np.full(rows,-np.inf),np.ones(rows)),
             options={"time_limit":tl,"mip_rel_gap":0})
    sel=[pts[i] for i in np.flatnonzero(res.x>0.5)] if res.x is not None else []
    return sel,int(res.status)
def parse_text(path,comments=False):
    out=[]
    with open(path) as f:
        for l in f:
            s=l.strip()
            if not s or (comments and s.startswith('#')): continue
            out.append([int(t) for t in s.split()])
    return out
def parse_json_points(path):
    with open(path) as f: w=json.load(f)
    return w["points"]
factors={}
# d1
factors[1]=[(0,),(2,),(4,)]
# d2,d3: reuse saved if present, else MILP
for d in (2,3):
    fp=os.path.join(W,f"factor_d{d}.npy")
    if os.path.exists(fp):
        arr=np.load(fp); factors[d]=[tuple(int(x) for x in row) for row in arr]
        print("reused d",d,"M",len(factors[d]),flush=True)
    else:
        sel,st=solve_max_indep(d)
        print("MILP d",d,"M",len(sel),"status",st,flush=True)
        factors[d]=sel
# d4..d8
factors[4]=parse_text(PRIOR+"/seeds/d4_M108.txt")
factors[5]=parse_text(CAMP+"/seeds/d5_M367.txt")
factors[6]=parse_json_points(CAMP+"/seeds/d6_M1120.json")
factors[7]=parse_text(PRIOR+"/seeds/d7_M3686.txt")
factors[8]=parse_text(CAMP+"/seeds/d8_M12143.txt",comments=True)
# d9 variants
factors[9]=parse_json_points(R1+"/witness_qd-p3-w20-hetero-Gao-d9-M39652-canonicalPS.json")
# product d9 = A108 x B367
A=parse_text(PRIOR+"/seeds/d4_M108.txt"); B=parse_text(CAMP+"/seeds/d5_M367.txt")
prod=[list(a)+list(b) for a in A for b in B]
meta={"note":"factor codes d=1..9; d9_seed39644 and d9_product39636 saved separately as factor_d9_seed39644/d9_product39636",
      "sources":{"d1":"constructed {0,2,4}","d2":"HiGHS MIS on Z7^2","d3":"HiGHS MIS on Z7^3",
                 "d4":"prior seeds/d4_M108.txt","d5":"seeds/d5_M367.txt","d6":"seeds/d6_M1120.json",
                 "d7":"prior seeds/d7_M3686.txt","d8":"seeds/d8_M12143.txt","d9":"round1 hetero Gao M39652"}}
for d,pts in factors.items():
    arr=np.array(pts,dtype=np.int8)
    ok,nconf=is_indep(pts); assert ok,(d,nconf)
    np.save(os.path.join(W,f"factor_d{d}.npy"),arr)
    meta[f"d{d}"]={"M":len(pts),"d":d}
    print("factor d",d,"M",len(pts),flush=True)
# save d9 variants
for name,pts in [("d9_seed39644",parse_json_points(R1+"/witness_qd-p3-w20-hetero-Gao-d9-M39644-seed.json")),
                 ("d9_product39636",prod)]:
    arr=np.array(pts,dtype=np.int8); np.save(os.path.join(W,f"factor_{name}.npy"),arr)
    meta[name]={"M":len(pts),"d":9}
    print(name,"M",len(pts),flush=True)
with open(W+"/factors_meta.json","w") as f: json.dump(meta,f,indent=1)
