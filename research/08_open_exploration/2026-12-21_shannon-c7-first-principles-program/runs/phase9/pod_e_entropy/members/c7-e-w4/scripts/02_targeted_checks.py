#!/usr/bin/env python3
"""Phase-9 task 1/2: nullspace check for nonuniform face points supported on H;
n=2 FISTA multistart near u1/.56-.60; random convex mixtures of known u1 n=3
vertices; margins vs H floor/collision bound."""
import json, math, itertools
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
RUNS=HERE.parents[4]; PH6=RUNS/"phase6"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
N=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); ln7=math.log(7); Hthr=(2/3)*ln7
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
# 1. support-on-H nullspace rank
states3=list(itertools.product(range(7),repeat=3)); Hidx=[i for i,x in enumerate(states3) if (x[0]+2*x[1]+3*x[2])%7==0]
act=[k for k in itertools.product([0,1,6,2,5],repeat=3) if any(x!=0 for x in k)]
rows=[]
for xi in act:
    rows.append(np.array([math.cos(-2*math.pi*sum(a*b for a,b in zip(xi,states3[i]))/7) for i in Hidx]))
    rows.append(np.array([math.sin(-2*math.pi*sum(a*b for a,b in zip(xi,states3[i]))/7) for i in Hidx]))
R=np.vstack([np.array(rows),np.ones((1,len(Hidx)))])
rank=np.linalg.matrix_rank(R); nullity=len(Hidx)-rank
nullres={"support":"H (49)", "constraint_rows":int(R.shape[0]),"rank":int(rank),"nullity":int(nullity),"only_uniform_in_face":bool(nullity==0)}
print("H-support face rank",rank,"nullity",nullity)
# 2. n2 FISTA
states2=list(itertools.product(range(7),repeat=2)); Ac2=np.zeros((49,49),dtype=np.int8)
for i,x in enumerate(states2):
    for j,y in enumerate(states2):
        a=0; ok=True
        for u,v in zip(x,y):
            d=(u-v)%N
            if d in (1,6): a+=1
            elif d==0: pass
            else: ok=False; break
        if ok: Ac2[i,j]=a
def W2(s):
    W1=np.eye(7)+s*A; return np.kron(W1,W1)
def proj(v):
    u=np.sort(v)[::-1]; css=np.cumsum(u); ind=np.arange(1,len(v)+1)
    rho=np.nonzero(u-(css-1)/ind>0)[0][-1]
    return np.maximum(v-(css[rho]-1)/(rho+1),0)
def fista_n2(s,p0,iters=5000):
    W=W2(s); L=(1+2*s)**2; x=p0.copy(); y=x.copy(); t=1.0
    for it in range(iters):
        xn=proj(y-(2/L)*(W@y)); tn=.5*(1+math.sqrt(1+4*t*t))
        if np.dot(y-xn,xn-x)>0: tn=1.0; y=xn.copy()
        else: y=xn+((t-1)/tn)*(xn-x)
        x=xn; t=tn
    return x
def stats2(p,s,W):
    p=np.asarray(p,float); p/=p.sum(); m=float(p@W@p); H=-sum(float(v)*math.log(float(v)) for v in p if v>1e-300)
    q=(p[:,None]*p[None,:]*W)/m; qpos=q[q>1e-300]; Hq=-float(np.sum(qpos*np.log(qpos)))
    qx=float(np.sum(p*p))/m; norm=float(np.sum(p*p)); I=2*H-Hq; Delta=(H+math.log(m))/2; beta=Delta/(I/2) if I>0 else None
    L=-math.log(m)
    return {"m":m,"H":H,"L_n":L,"c_Delta":Delta,"gap17":H-(17/16)*L,"gap23":H-Hthr*2,
            "norm_sq":norm,"norm_margin":m**(17/16)-norm,"qx":qx,"qx_margin":m**(1/16)-qx,
            "lambda":float(p@(W*Ac2)@p)/m/2,"beta":beta,"support_size":int((p>1e-8).sum())}
with open(PH6/"u1_known_products.json") as f: d6=json.load(f)
p2u=np.array(d6["p2"])
rng=np.random.default_rng(20261223); rows2=[]
for s in [.5552,.556,.56,.57,.58,.59,.6]:
    W=W2(s); starts=[p2u,np.ones(49)/49]
    for _ in range(10): starts.append(rng.dirichlet(np.ones(49)*.5))
    best=(1e9,None)
    for p0 in starts:
        x=fista_n2(s,p0,iters=4000); mm=float(x@W@x)
        if mm<best[0]: best=(mm,x)
    st=stats2(best[1],s,W); st["s"]=s; rows2.append(st)
    print("n2 s=%.4f m=%.12f H=%.8f c=%.8f gap17=%.8f gap23=%.8f normMargin=%.8f qxMargin=%.8f beta=%.8f supp=%d"%(
        s,best[0],st["H"],st["c_Delta"],st["gap17"],st["gap23"],st["norm_margin"],st["qx_margin"],st["beta"],st["support_size"]),flush=True)
# 3. random convex mixtures of known u1 n=3 vertices (H, p1^3, p1xp2, uniform)
p1=np.array(d6["p1"]); p2=np.array(d6["p2"])
Hvec=np.zeros(343)
for i in Hidx: Hvec[i]=1/49
verts={"H":Hvec,"p1^3":np.kron(np.kron(p1,p1),p1),"p1xp2":np.kron(p1,p2),"uniform":np.ones(343)/343}
# dense W3 at u1
W1=np.eye(7)+u1*A; W3=np.kron(np.kron(W1,W1),W1)
# Ac3
Ac3=np.zeros((343,343),dtype=np.int8)
for i,x in enumerate(states3):
    for j,y in enumerate(states3):
        a=0; ok=True
        for u,v in zip(x,y):
            d=(u-v)%N
            if d in (1,6): a+=1
            elif d==0: pass
            else: ok=False; break
        if ok: Ac3[i,j]=a
def stats3(p):
    p=np.asarray(p,float); p/=p.sum(); m=float(p@W3@p); H=-sum(float(v)*math.log(float(v)) for v in p if v>1e-300)
    q=(p[:,None]*p[None,:]*W3)/m; qpos=q[q>1e-300]; Hq=-float(np.sum(qpos*np.log(qpos)))
    qx=float(np.sum(p*p))/m; norm=float(np.sum(p*p)); I=2*H-Hq; Delta=(H+math.log(m))/3; beta=Delta/(I/3)
    L=-math.log(m)
    return {"m":m,"H":H,"c_Delta":Delta,"gap17":H-(17/16)*L,"gap23":H-Hthr*3,"norm_sq":norm,"norm_margin":m**(17/16)-norm,"qx":qx,"qx_margin":m**(1/16)-qx,"beta":beta}
mixrows=[]
names=list(verts); V=np.array([verts[k] for k in names])
for t in range(300):
    w=rng.dirichlet(np.ones(len(names))); p=w@V; st=stats3(p); st["weights"]=[float(x) for x in w]; mixrows.append(st)
mins={"min_H":min(x["H"] for x in mixrows),"min_gap17":min(x["gap17"] for x in mixrows),"min_gap23":min(x["gap23"] for x in mixrows),
      "min_norm_margin":min(x["norm_margin"] for x in mixrows),"min_qx_margin":min(x["qx_margin"] for x in mixrows),"min_beta":min(x["beta"] for x in mixrows)}
print("u1 n3 random mixtures of H,p1^3,p1xp2,uniform:",mins)
res={"H_nullspace":nullres,"n2_fista":rows2,"u1_n3_mixtures":mixrows,"u1_n3_mixture_mins":mins,
     "note":"n2 FISTA numeric/lab; mixture entropy concave so no stricter H min than vertices but qx/norm checked; unique H-supported face point is uniform."}
with open(OUT/"targeted_checks.json","w") as f: f.write(json.dumps(res,indent=2)+"\n")
