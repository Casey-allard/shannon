#!/usr/bin/env python3
"""Phase-18: search R_J=sum_i -ln(E C_i)-target and R_full=-ln C_full-target
over n2/n3 u1 face LP vertices and mixtures around H; R_full for n4/n6
mixtures via tensor operator. Numeric/lab; no global proof."""
import json, math, itertools, time, warnings
warnings.filterwarnings("ignore")
import numpy as np
from scipy.optimize import linprog
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
RUNS=HERE.parents[4]; P6=RUNS/"phase6/pod_e_entropy/members/c7-e-w4/outputs"
N=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
def apply_op(p,n,s):
    x=np.asarray(p,float).reshape((7,)*n); W1=np.eye(7)+s*A
    for ax in range(n): x=np.moveaxis(np.tensordot(W1,x,axes=([1],[ax])),0,ax)
    return x.ravel()
def chain_rj(p,n,s):
    p=np.asarray(p,float); p=p/p.sum(); states=list(itertools.product(range(7),repeat=n))
    W=np.ones((1,1)); W1=np.eye(7)+s*A
    for _ in range(n): W=np.kron(W,W1)
    S=[i for i,v in enumerate(p) if v>1e-13]; P=p[S]; xs=[states[i] for i in S]; k=len(S)
    WS=W[np.ix_(S,S)]; m=float(P@WS@P); K=(P[None,:]*WS)/m
    # E[a] via q and adjacency count
    E=0.0
    for ii in range(k):
        for jj in range(k):
            a=0; ok=True
            for u,v in zip(xs[ii],xs[jj]):
                d=(u-v)%N
                if d in (1,6): a+=1
                elif d==0: pass
                else: ok=False; break
            if ok: E+=P[ii]*P[jj]*WS[ii,jj]*a
    E/=m; target=E*math.log(1/s); perEC=[]
    for i in range(n):
        eci=0.0
        for xi in range(k):
            groups={}
            for yj in range(k):
                pref=xs[yj][:i]; arr=groups.get(pref)
                if arr is None: arr=np.zeros(7); groups[pref]=arr
                arr[xs[yj][i]]+=K[xi,yj]
            for pref,mass in groups.items():
                mm=float(mass.sum())
                if mm<=1e-15: continue
                qrow=mass/mm; C=float(np.sum(qrow*qrow)); eci+=float(P[xi]*mm)*C
        perEC.append(eci)
    RJ=sum(-math.log(x) for x in perEC)-target
    m1=float(p@apply_op(p,n,s)); Cf=float(p@apply_op(p*p,n,s*s))/(m1*m1); Rfull=-math.log(Cf)-target
    return {"n":n,"s":s,"m":m,"target":target,"E_C":perEC,"R_J":RJ,"C_full":Cf,"R_full":Rfull}
def active_constraints(n):
    states=list(itertools.product(range(7),repeat=n)); act=[k for k in itertools.product([0,1,6,2,5],repeat=n) if any(t!=0 for t in k)]
    rows=[]
    for xi in act:
        ph=[-2*math.pi*sum(a*b for a,b in zip(xi,x))/7 for x in states]
        rows.append(np.cos(ph)); rows.append(np.sin(ph))
    return np.array(rows)
def face_lp_vertices(n,nlp,seed):
    rng=np.random.default_rng(seed); NV=7**n; R=active_constraints(n); Aeq=np.vstack([np.ones((1,NV)),R]); beq=np.zeros(Aeq.shape[0]); beq[0]=1
    verts=[]; t0=time.time()
    for k in range(nlp):
        c=rng.normal(size=NV); res=linprog(c,A_eq=Aeq,b_eq=beq,bounds=(0,1),method='highs')
        if res.success:
            p=np.clip(res.x,0,None); p/=p.sum()
            if not any(np.linalg.norm(p-v)<1e-8 for v in verts): verts.append(p)
    return verts, time.time()-t0
with open(P6/"u1_known_products.json") as f: d6=json.load(f)
p1=np.array(d6["p1"]); p2=np.array(d6["p2"]); pH=np.zeros(343)
for i,x in enumerate(itertools.product(range(7),repeat=3)):
    if (x[0]+2*x[1]+3*x[2])%7==0: pH[i]=1/49
def prod(*arrs):
    out=np.array([1.0])
    for a in arrs: out=np.kron(out,a)
    return out
rows=[]
# n2 face LP vertices and mixtures
verts2,t2=face_lp_vertices(2,60,20261226)
v2stats=[dict(label="n2 LPvertex%d"%i,**chain_rj(v,2,u1)) for i,v in enumerate(verts2)]
rows+=v2stats
rng=np.random.default_rng(1)
for k in range(80):
    idx=rng.choice(len(verts2),size=min(5,len(verts2)),replace=False); w=rng.dirichlet(np.ones(len(idx))); v=sum(wi*verts2[i] for wi,i in zip(w,idx)); v/=v.sum()
    rows.append(dict(label="n2 mix%d"%k,**chain_rj(v,2,u1)))
# n3 mixtures of H with other u1 face vertices and uniform
mixlist={"uniform":np.ones(343)/343,"p1^3":prod(p1,p1,p1),"p1xp2":prod(p1,p2)}
for nm,q in mixlist.items():
    for t in [0,.01,.05,.1,.25,.5,.75,1.0]:
        p=(1-t)*pH+t*q; rows.append(dict(label="n3 H+%s t=%.2f"%(nm,t),**chain_rj(p,3,u1)))
# n3 LP vertices (fewer)
verts3,t3=face_lp_vertices(3,25,20261227)
for i,v in enumerate(verts3): rows.append(dict(label="n3 LPvertex%d"%i,**chain_rj(v,3,u1)))
# known products (verify/add)
for lab,p,n in [("H n3 u1",pH,3),("p2 n2 u1",p2,2),("p1^2 n2 u1",prod(p1,p1),2),("HxH n6 u1",prod(pH,pH),6)]:
    if n<=3: rows.append(dict(label=lab,**chain_rj(p,n,u1)))
# n4/n6 non-product R_full-only mixtures (fast tensor operator)
rfull_rows=[]
if True:
    # n4 mixtures of p2^2, p1^4; n6 HxH mixtures with uniform/hyperplane coset
    p2sq=prod(p2,p2); p1q=prod(p1,p1,p1,p1)
    for nm,p in [("n4 p2^2",p2sq),("n4 p1^4",p1q)]:
        r=chain_rj(p,4,u1); r["label"]=nm; rfull_rows.append(r)
    HH=prod(pH,pH)
    # shifted hyperplane coset H1={x0+2x1+3x2=1}; tensor HxH1
    Hc=np.zeros(343)
    for i,x in enumerate(itertools.product(range(7),repeat=3)):
        if (x[0]+2*x[1]+3*x[2])%7==1: Hc[i]=1/49
    HHc=prod(pH,Hc); uni6=np.ones(7**6)/7**6
    for nm,q in [("n6 HxH+Hc",HHc),("n6 HxH+uniform",uni6)]:
        for t in [0.0,.001,.01,.05,.25,.5,1.0]:
            p=(1-t)*HH+t*q; m1=float(p@apply_op(p,6,u1)); Cf=float(p@apply_op(p*p,6,u1*u1))/(m1*m1); target=6*0+0 # need target from p; compute E via derivative? use chain not; approximate target unavailable
            # compute E=[p^T W'(u1) p]/m via finite derivative? use tensor derivative sum
            # use symmetric difference
            h=1e-6; mplus=float(p@apply_op(p,6,u1+h)); mminus=float(p@apply_op(p,6,u1-h)); E=(u1*(mplus-mminus)/(2*h))/m1
            tar=E*math.log(1/u1); Rf=-math.log(Cf)-tar
            rfull_rows.append({"label":"%s t=%.3f"%(nm,t),"n":6,"s":u1,"R_full":Rf,"C_full":Cf,"target":tar,"R_J":None,"note":"R_full only (tensor operator); R_J not computed"})
out={"n2_lp_vertices":len(verts2),"n3_lp_vertices":len(verts3),"n2_time":t2,"n3_time":t3,"rows":rows,"rfull_rows":rfull_rows,
     "min_RJ_all":min([r for r in rows if r["R_J"] is not None],key=lambda r:r["R_J"]),
     "min_Rfull_all":min([r for r in rows+rfull_rows if r["R_full"] is not None],key=lambda r:r["R_full"]),
     "any_RJ_le_zero":[r["label"] for r in rows if r["R_J"] is not None and r["R_J"]<=0],
     "any_Rfull_le_zero":[r["label"] for r in rows+rfull_rows if r["R_full"] is not None and r["R_full"]<=0]}
with open(OUT/"search_rj_rfull.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print("n2 verts",len(verts2),"n3 verts",len(verts3),"rows",len(rows),"rfull_rows",len(rfull_rows))
print("min RJ",out["min_RJ_all"]["label"],out["min_RJ_all"]["R_J"],"min Rfull",out["min_Rfull_all"]["label"],out["min_Rfull_all"]["R_full"])
print("any RJ<=0",out["any_RJ_le_zero"],"any Rfull<=0",out["any_Rfull_le_zero"])
for r in sorted(rows,key=lambda r:r["R_J"])[:10]: print("RJ",r["label"],r["R_J"],r.get("R_full"))
for r in sorted(rfull_rows,key=lambda r:r["R_full"])[:8]: print("Rfull",r["label"],r["R_full"])
