#!/usr/bin/env python3
"""Phase 23 (c7-e-w3): P2 u1 face structure, LP vertices, R_J/B2 values, convexity tests."""
import json, math
from pathlib import Path
import numpy as np
from scipy.optimize import linprog

HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
CAMPAIGN=HERE.parents[5]
U1=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U1)
def mat(s):
    M=np.zeros((7,7))
    for i in range(7):
        M[i,i]=1; M[i,(i+1)%7]=s; M[i,(i-1)%7]=s
    return M
W=np.kron(mat(U1),mat(U1)); ones=np.ones((49,49))
R=W-ones/TH**2
# kernel basis
ev,evec=np.linalg.eigh(R); B=evec[:,np.abs(ev)<1e-8]
A1=mat(1)-np.eye(7); A=np.kron(A1,np.ones((7,7)))+np.kron(np.ones((7,7)),A1)

def evaluate(p):
    p=np.asarray(p,float); m=float(p@(W@p)); Ea=float(p@((A*W)@p))/m
    target=Ea*math.log(1/U1); EC=[]; Var=[]
    EC1=EC2=0.0; EC1sq=EC2sq=0.0
    for x in range(49):
        px=p[x]
        if px<=1e-16: continue
        K=(p*W[x,:]/m).reshape(7,7)
        q1=K.sum(axis=1); C1=float(np.sum(q1*q1)); EC1+=px*C1; EC1sq+=px*C1*C1
        C2=0.0
        for y1 in range(7):
            if q1[y1]>1e-300:
                qv=K[y1,:]/q1[y1]; c2=float(np.sum(qv*qv)); C2+=q1[y1]*c2; EC2sq+=px*q1[y1]*c2*c2
        EC2+=px*C2
    EC=np.array([EC1,EC2]); EC2m=np.array([EC1sq,EC2sq]); Var=EC2m-EC*EC
    RJ=float(-np.log(EC).sum()-target); z=1-EC; B2=float(np.sum(z+z*z/2)-target)
    return dict(R_J=RJ,B2=B2,EC=EC.tolist(),Var=Var.tolist(),target=target,Ea=Ea,m=m)

def is_vertex_support(p,tol=1e-9): return int(np.sum(p>tol))
p0=np.ones(49)/49
# fixed points
with open(CAMPAIGN/"runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json") as f: n2=json.load(f)
p2=np.array([r for r in n2 if abs(r["s"]-U1)<1e-12][0]["p"],float); p2/=p2.sum()
su=U1; den=5-su-su*su; a=1/den;b=(1-su)/den;c=(1+su-su*su)/den
p1=np.zeros(7); p1[[0,1,2,3,5]]=[a,b,b,a,c]; p1sq=np.kron(p1,p1)
fixed={"p2":p2,"p1sq":p1sq,"uniform":p0}
for nm,p in fixed.items():
    r=evaluate(p); r["support"]=is_vertex_support(p); print(nm,"support",r["support"],"RJ %.9f B2 %.9f EC %s target %.9f"%(r["R_J"],r["B2"],r["EC"],r["target"]))

# random LP vertices
rng=np.random.default_rng(20261221); verts=[]; stats=[]
oneB=B.sum(axis=0)
for it in range(100):
    g=rng.normal(size=49); obj=-(g@B)
    res=linprog(c=obj,A_ub=-B,b_ub=np.zeros(49),A_eq=oneB[None,:],b_eq=[1.0],bounds=[(None,None)]*B.shape[1],method="highs")
    if not res.success: continue
    p=B@res.x; p[np.abs(p)<1e-9]=0; p=np.maximum(p,0); p/=p.sum()
    if np.min(p)<-1e-12: continue
    r=evaluate(p); r["support"]=is_vertex_support(p); r["it"]=it
    verts.append(p); stats.append(r)
stats_sorted=sorted(stats,key=lambda z:z["R_J"])
print("random LP vertices:",len(stats),"min RJ %.9f at support %d; min B2 %.9f"%(stats_sorted[0]["R_J"],stats_sorted[0]["support"],min(s["B2"] for s in stats)))
for s in stats_sorted[:5]: print(" vertex it",s["it"],"support",s["support"],"RJ %.6f B2 %.6f"%(s["R_J"],s["B2"]))

# convexity/concavity along random segments among vertices + uniform + p2
seg=[]; convexlikeB2=0; concavelikeB2=0; convexlikeRJ=0; concavelikeRJ=0
for k in range(200):
    i,j=rng.integers(0,len(verts),size=2)
    if i==j: continue
    pa=verts[i]; pb=verts[j]
    rs=[evaluate((1-t)*pa+t*pb) for t in [0,.25,.5,.75,1]]
    mid=rs[2]; avg=(rs[0]["B2"]+rs[4]["B2"])/2
    d=mid["B2"]-avg
    if d< -1e-12: concavelikeB2+=1
    elif d>1e-12: convexlikeB2+=1
    avgr=(rs[0]["R_J"]+rs[4]["R_J"])/2; dr=mid["R_J"]-avgr
    if dr< -1e-12: concavelikeRJ+=1
    elif dr>1e-12: convexlikeRJ+=1
    seg.append(dict(B2_mid_minus_avg=d,RJ_mid_minus_avg=dr,B2_min=min(x["B2"] for x in rs),RJ_min=min(x["R_J"] for x in rs)))
print("segments: B2 mid<avg (convex-like)",concavelikeB2,"mid>avg (concave-like)",convexlikeB2,"RJ mid<avg (convex-like)",concavelikeRJ,"mid>avg (concave-like)",convexlikeRJ)
print("segment min RJ",min(s["RJ_min"] for s in seg),"min B2",min(s["B2_min"] for s in seg))

# targeted segments p2-uniform, p2-p1sq, p1sq-uniform
target_segs={}
for nm,(pa,pb) in {"p2-unif":(p2,p0),"p2-p1sq":(p2,p1sq),"p1sq-unif":(p1sq,p0)}.items():
    arr=[]
    for t in [0,.01,.1,.25,.5,.75,.9,.99,1]:
        r=evaluate((1-t)*pa+t*pb); arr.append(dict(t=t,R_J=r["R_J"],B2=r["B2"]))
    target_segs[nm]=arr
    print(nm,[(z["t"],round(z["R_J"],5),round(z["B2"],5)) for z in arr])

out=dict(fixed_values={k:evaluate(p) for k,p in fixed.items()},
         random_vertices=stats, convexity=dict(n_segments=len(seg),B2_convex_like=concavelikeB2,B2_concave_like=convexlikeB2,RJ_convex_like=concavelikeRJ,RJ_concave_like=convexlikeRJ,min_RJ=min(s["RJ_min"] for s in seg),min_B2=min(s["B2_min"] for s in seg),sample=seg[:10]),
         targeted_segments=target_segs)
with open(OUT/"01_P2_structure.json","w") as f: json.dump(out,f,indent=1)
