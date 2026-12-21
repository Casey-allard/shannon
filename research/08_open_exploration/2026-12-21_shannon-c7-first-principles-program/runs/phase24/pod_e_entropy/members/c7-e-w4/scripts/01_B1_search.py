#!/usr/bin/env python3
"""Phase-24: B1 on P2 explicit evaluator, wider LP vertex/mixture/ray search,
verify known B1 values; no SOS/interval certificate (honest)."""
import json, math, itertools, time, warnings
warnings.filterwarnings("ignore")
import numpy as np
from scipy.optimize import linprog
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
RUNS=HERE.parents[4]; P6=RUNS/"phase6/pod_e_entropy/members/c7-e-w4/outputs"
N=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
W1=np.eye(7)+u1*A; W2=np.kron(W1,W1); states2=list(itertools.product(range(7),repeat=2)); Ac2=np.zeros((49,49),dtype=np.int8)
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
    EC=[]
    for i in range(2):
        e=0.0
        for xi in range(k):
            groups={}
            for yj in range(k):
                pref=xs[yj][:i]; arr=groups.get(pref)
                if arr is None: arr=np.zeros(7); groups[pref]=arr
                arr[xs[yj][i]]+=K[xi,yj]
            for pref,mass in groups.items():
                mm=float(mass.sum())
                if mm<=1e-15: continue
                q=mass/mm; C=float(np.sum(q*q)); e+=float(P[xi]*mm)*C
        EC.append(e)
    z=[1-x for x in EC]; B1=sum(z)-target; B2=sum(zi+zi*zi/2 for zi in z)-target; RJ=sum(-math.log(x) for x in EC)-target
    return {"E_C":EC,"z":z,"target":target,"B1":B1,"B2":B2,"R_J":RJ,"support_size":k,"B1_le_B2":bool(B1<=B2+1e-12),"B2_le_RJ":bool(B2<=RJ+1e-12)}
with open(P6/"u1_known_products.json") as f: d6=json.load(f)
p1=np.array(d6["p1"]); p2=np.array(d6["p2"]); p1sq=np.kron(p1,p1); puni=np.ones(49)/49
base={l:stats(p) for l,p in [("p2",p2),("p1^2",p1sq),("uniform",puni)]}
for l,r in base.items(): print(l,'B1',r["B1"],'B2',r["B2"],'RJ',r["R_J"],'EC',r["E_C"])
act=[k for k in itertools.product([0,1,6,2,5],repeat=2) if any(t!=0 for t in k)]
crow=[]
for xi in act:
    ph=[-2*math.pi*sum(a*b for a,b in zip(xi,x))/7 for x in states2]
    crow.append(np.cos(ph)); crow.append(np.sin(ph))
R=np.array(crow); Aeq=np.vstack([np.ones((1,49)),R]); beq=np.zeros(Aeq.shape[0]); beq[0]=1.0
rng=np.random.default_rng(20261229); verts=[]; t0=time.time(); vstats=[]
for k in range(800):
    c=rng.normal(size=49); res=linprog(c,A_eq=Aeq,b_eq=beq,bounds=(0,1),method='highs')
    if not res.success: continue
    p=np.clip(res.x,0,None); p/=p.sum()
    if any(np.linalg.norm(p-v)<1e-8 for v in verts): continue
    verts.append(p)
print("unique verts",len(verts),"LP time",time.time()-t0)
for i,v in enumerate(verts):
    st=stats(v); st["label"]="V%d"%i; vstats.append(st)
minV=min(vstats,key=lambda r:r["B1"])
print("min vertex B1",minV["B1"],minV["label"],"B2",minV["B2"],"RJ",minV["R_J"])
mix=[]
for k in range(300):
    idx=rng.choice(len(verts),size=min(5,len(verts)),replace=False); w=rng.dirichlet(np.ones(len(idx))); p=sum(wi*verts[i] for wi,i in zip(w,idx)); p/=p.sum()
    st=stats(p); st["label"]="M%d"%k; mix.append(st)
minM=min(mix,key=lambda r:r["B1"]); print("min mix B1",minM["B1"],minM["label"])
rays=[]
for i in range(min(20,len(verts))):
    for t in [.01,.05,.1,.25]:
        p=(1-t)*p2+t*verts[i]; st=stats(p); st["label"]="rayV%d_t%.2f"%(i,t); rays.append(st)
minRay=min(rays,key=lambda r:r["B1"]); print("min ray B1",minRay["B1"],minRay["label"])
neg=[r["label"] for r in vstats+mix+rays if r["B1"]<=0]
out={"base":base,"n_vertices":len(verts),"min_vertex":minV,"min_mix":minM,"min_ray":minRay,
     "negative_B1":neg,"min_B1_vertex":minV["B1"],"min_B1_mix":minM["B1"],"min_B1_ray":minRay["B1"],
     "n_vertices_B1_le_p2":sum(1 for r in vstats if r["B1"]<=base["p2"]["B1"]+1e-12),
     "support_hist":{str(k):sum(1 for r in vstats if r["support_size"]==k) for k in sorted(set(r["support_size"] for r in vstats))},
     "vertices":[{"label":r["label"],"B1":r["B1"],"B2":r["B2"],"R_J":r["R_J"],"support_size":r["support_size"]} for r in vstats],
     "note":"Numeric/lab; random-objective LP vertices not exhaustive; no SOS/interval certificate."}
with open(OUT/"B1_search.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print("neg",neg,"vertices<=p2 count",out["n_vertices_B1_le_p2"],"support hist",out["support_hist"])
