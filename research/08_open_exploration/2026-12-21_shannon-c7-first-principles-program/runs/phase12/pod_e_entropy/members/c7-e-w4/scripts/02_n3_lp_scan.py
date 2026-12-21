#!/usr/bin/env python3
"""Phase-12 task 2: n=3 random-objective LP vertices of P_3={p>=0 in P3}
(active box Fourier constraints), plus random convex mixtures; compute H2(q),
quartic ratio, H2(p)+H2(q), collision norm.  Numeric/lab scan, not exhaustive."""
import json, math, itertools, time
import numpy as np
from scipy.optimize import linprog
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
N=7; n=3; states=list(itertools.product(range(7),repeat=n)); NV=343
u1=1/(2*math.cos(math.pi/7)); target=(n/3)*math.log(7); bound=7**(-2*n/3)
act=[k for k in itertools.product([0,1,6,2,5],repeat=n) if any(t!=0 for t in k)]
crow=[]
for xi in act:
    ph=[-2*math.pi*sum(a*b for a,b in zip(xi,x))/7 for x in states]
    crow.append(np.cos(ph)); crow.append(np.sin(ph))
R=np.array(crow); Aeq=np.vstack([np.ones((1,NV)),R]); beq=np.zeros(Aeq.shape[0]); beq[0]=1.0
from itertools import chain
def fstats(p,label):
    p=np.asarray(p,float); p=np.clip(p,0,None); p/=p.sum(); P=np.fft.fftn(p.reshape(7,7,7)); a2=np.abs(P)**2; S=a2.sum()
    q=a2/S; sq2=float(np.sum(q*q)); H2q=-math.log(sq2); H2p=-math.log(float(np.sum(p*p)))
    norm=float(np.sum(p*p)); R4=sq2*7 # n/3=1 => 7^{n/3}=7
    return {"label":label,"H2_p":H2p,"norm_sq":norm,"H2_q":H2q,"sum_q2":sq2,"quartic_ratio":R4,
            "target":target,"excess":H2q-target,"fourier_fail":bool(H2q>target+1e-10),
            "collision_pass":bool(norm<=bound+1e-12),"renyi2_sum":H2p+H2q,"renyi2_ok":bool(H2p+H2q>=n*math.log(7)-1e-10)}
rng=np.random.default_rng(20261225); verts=[]; rows=[]; t0=time.time()
for k in range(70):
    c=rng.normal(size=NV); res=linprog(c,A_eq=Aeq,b_eq=beq,bounds=(0,1),method='highs')
    if not res.success: continue
    p=np.clip(res.x,0,None); p/=p.sum()
    # dedupe approximate
    if any(np.linalg.norm(p-v)<1e-8 for v in verts): continue
    verts.append(p); rows.append(fstats(p,"LPvertex%d"%k)); rows[-1]["type"]="LPvertex"
for k in range(150):
    if not verts: break
    idx=rng.choice(len(verts),size=min(6,len(verts)),replace=False); w=rng.dirichlet(np.ones(len(idx))); p=sum(wi*verts[i] for wi,i in zip(w,idx)); p/=p.sum()
    rows.append(fstats(p,"mix%d"%k)); rows[-1]["type"]="mixture"
verts_fail=[r for r in rows if r["fourier_fail"]]; vert_only=[r for r in rows if r.get("type")=="LPvertex"]
out={"n":n,"n_unique_LP_vertices":len(verts),"n_rows":len(rows),"n_LP_vertex_fail":sum(r["fourier_fail"] for r in vert_only),
     "n_all_fail":len(verts_fail),"max_H2q":max(rows,key=lambda r:r["H2_q"]),"min_quartic_ratio":min(rows,key=lambda r:r["quartic_ratio"]),
     "max_norm":max(rows,key=lambda r:r["norm_sq"]),"collision_failures":[r["label"] for r in rows if not r["collision_pass"]],
     "renyi2_failures":[r["label"] for r in rows if not r["renyi2_ok"]],"rows":rows,"elapsed":time.time()-t0,
     "note":"Random LP-vertex/mixture scan of P_3; only vertices/combos sampled, not exhaustive. q computed from unnormalized numpy fftn."}
with open(OUT/"n3_lp_scan.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print("unique vertices",len(verts),"rows",len(rows),"LP vertex fails",out["n_LP_vertex_fail"],"all fails",out["n_all_fail"])
print("max H2q",out["max_H2q"]["label"],out["max_H2q"]["H2_q"],"target",target,"quartic",out["max_H2q"]["quartic_ratio"],"norm",out["max_H2q"]["norm_sq"])
print("min R4",out["min_quartic_ratio"]["label"],out["min_quartic_ratio"]["quartic_ratio"],"max norm",out["max_norm"]["label"],out["max_norm"]["norm_sq"],"collision fails",out["collision_failures"],"renyi2 fails",out["renyi2_failures"])
