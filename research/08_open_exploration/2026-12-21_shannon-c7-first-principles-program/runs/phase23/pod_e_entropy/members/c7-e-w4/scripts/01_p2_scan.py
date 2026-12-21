#!/usr/bin/env python3
"""Phase-23: verify R_J/B2 on P2 at p2,p1^2,uniform; scan P2 LP vertices and
mixtures for below-p2 or negative; local rays from p2. Numeric/lab; no global certificate."""
import json, math, itertools, time
import numpy as np
from scipy.optimize import linprog
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
RUNS=HERE.parents[4]; P6=RUNS/"phase6/pod_e_entropy/members/c7-e-w4/outputs"
N=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
W1=np.eye(7)+u1*A; W2=np.kron(W1,W1); Ac2=np.zeros((49,49),dtype=np.int8)
states2=list(itertools.product(range(7),repeat=2))
for i,x in enumerate(states2):
    for j,y in enumerate(states2):
        a=0; ok=True
        for u,v in zip(x,y):
            d=(u-v)%N
            if d in (1,6): a+=1
            elif d==0: pass
            else: ok=False; break
        if ok: Ac2[i,j]=a
def stats(p):
    p=np.asarray(p,float); p/=p.sum(); S=np.where(p>1e-13)[0]; P=p[S]; xs=[states2[i] for i in S]; k=len(S)
    WS=W2[np.ix_(S,S)]; m=float(P@WS@P); K=(P[None,:]*WS)/m
    E=float(P@(WS*Ac2[np.ix_(S,S)])@P)/m; target=E*math.log(1/u1)
    EC=[]; EC2=[]
    for i in range(2):
        e=e2=0.0
        for xi in range(k):
            groups={}
            for yj in range(k):
                pref=xs[yj][:i]; arr=groups.get(pref)
                if arr is None: arr=np.zeros(7); groups[pref]=arr
                arr[xs[yj][i]]+=K[xi,yj]
            for pref,mass in groups.items():
                mm=float(mass.sum())
                if mm<=1e-15: continue
                q=mass/mm; C=float(np.sum(q*q)); prob=float(P[xi]*mm)
                e+=prob*C; e2+=prob*C*C
        EC.append(e); EC2.append(e2)
    z=[1-x for x in EC]; B2=sum(zi+zi*zi/2 for zi in z)-target; RJ=sum(-math.log(x) for x in EC)-target
    return {"m":m,"E":E,"target":target,"B1":sum(1-x for x in EC)-target,"E_C":EC,"E_C2":EC2,"Var":[EC2[i]-EC[i]**2 for i in range(2)],"z":z,"B2":B2,"R_J":RJ,"support_size":k}
with open(P6/"u1_known_products.json") as f: d6=json.load(f)
p1=np.array(d6["p1"]); p2=np.array(d6["p2"])
def prod(*arrs):
    out=np.array([1.0])
    for a in arrs: out=np.kron(out,a)
    return out
p1sq=prod(p1,p1); puni=np.ones(49)/49
base={}
for lab,p in [("p1^2",p1sq),("p2",p2),("uniform n2",puni)]:
    st=stats(p); base[lab]=st; print(lab,st)
# LP vertices P2
act=[k for k in itertools.product([0,1,6,2,5],repeat=2) if any(t!=0 for t in k)]
crow=[]
for xi in act:
    ph=[-2*math.pi*sum(a*b for a,b in zip(xi,x))/7 for x in states2]
    crow.append(np.cos(ph)); crow.append(np.sin(ph))
R=np.array(crow); Aeq=np.vstack([np.ones((1,49)),R]); beq=np.zeros(Aeq.shape[0]); beq[0]=1.0
rng=np.random.default_rng(20261228); verts=[]; t0=time.time(); rows=[]
for k in range(150):
    c=rng.normal(size=49); res=linprog(c,A_eq=Aeq,b_eq=beq,bounds=(0,1),method='highs')
    if not res.success: continue
    p=np.clip(res.x,0,None); p/=p.sum()
    if any(np.linalg.norm(p-v)<1e-8 for v in verts): continue
    verts.append(p); st=stats(p); st["label"]="LPvertex%d"%k; rows.append(st)
print("unique verts",len(verts),"time",time.time()-t0,"min RJ vertex",min(rows,key=lambda r:r["R_J"])["label"],min(r["R_J"] for r in rows),"min B2",min(r["B2"] for r in rows))
# mixtures of vertices
mix=[]
for k in range(100):
    idx=rng.choice(len(verts),size=min(5,len(verts)),replace=False); w=rng.dirichlet(np.ones(len(idx))); p=sum(wi*verts[i] for wi,i in zip(w,idx)); p/=p.sum()
    st=stats(p); st["label"]="mix%d"%k; mix.append(st)
print("min mix RJ",min(r["R_J"] for r in mix),"B2",min(r["B2"] for r in mix))
# local rays from p2 toward random vertices and p1^2/uniform
rays=[]
for nm,q in [("p1^2",p1sq),("uniform",puni)]+[("vert%d"%i,verts[i]) for i in range(min(10,len(verts)))]:
    for t in [.01,.05,.1]:
        p=(1-t)*p2+t*q; st=stats(p); rays.append({"direction":nm,"t":t,"R_J":st["R_J"],"B2":st["B2"]})
print("ray min RJ",min(r["R_J"] for r in rays),"B2",min(r["B2"] for r in rays))
out={"base":base,"lp_vertices":rows,"mixtures":mix,"rays":rays,"n_vertices":len(verts),
     "min_vertex_RJ":min(rows,key=lambda r:r["R_J"]),"min_vertex_B2":min(rows,key=lambda r:r["B2"]),
     "min_mix_RJ":min(mix,key=lambda r:r["R_J"]),"min_mix_B2":min(mix,key=lambda r:r["B2"]),
     "min_ray_RJ":min(rays,key=lambda r:r["R_J"]),"min_ray_B2":min(rays,key=lambda r:r["B2"]),
     "min_vertex_B1":min(rows,key=lambda r:r["B1"]),"min_mix_B1":min(mix,key=lambda r:r["B1"]),
     "note":"Numeric/lab; LP vertices random-objective sample, not exhaustive; no interval/SOS certificate."}
with open(OUT/"p2_scan.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
for lab in base: print("BASE",lab,"RJ",base[lab]["R_J"],"B2",base[lab]["B2"],"EC",base[lab]["E_C"])
