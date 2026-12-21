#!/usr/bin/env python3
"""Phase 24 (c7-e-w3): B1 rational formula, LP vertex sampling, concavity/linearity tests on P2."""
import json, math
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; CAMPAIGN=HERE.parents[5]
U1=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U1); LN=math.log(1/U1)
def mat(s):
    M=np.zeros((7,7))
    for i in range(7): M[i,i]=1; M[i,(i+1)%7]=s; M[i,(i-1)%7]=s
    return M
W1=mat(U1); W=np.kron(W1,W1); ones=np.ones((49,49)); R=W-ones/TH**2
ev,evec=np.linalg.eigh(R); B=evec[:,np.abs(ev)<1e-8]; oneB=B.sum(axis=0)
A1=mat(1)-np.eye(7); A=np.kron(A1,np.ones((7,7)))+np.kron(np.ones((7,7)),A1)

def evaluate(p):
    p=np.asarray(p,float); m=float(p@(W@p)); Ea=float(p@((A*W)@p))/m
    target=Ea*LN; EC=[0.0,0.0]
    for x in range(49):
        px=p[x]
        if px<=1e-16: continue
        K=(p*W[x,:]/m).reshape(7,7)
        q1=K.sum(axis=1); C1=float(np.sum(q1*q1)); EC[0]+=px*C1
        C2=0.0
        for y1 in range(7):
            if q1[y1]>1e-300:
                qv=K[y1,:]/q1[y1]; c2=float(np.sum(qv*qv)); C2+=q1[y1]*c2
        EC[1]+=px*C2
    EC1,EC2=EC; z=[1-EC1,1-EC2]
    B1=float(sum(z)-target); B2=float(sum(zz+zz*zz/2 for zz in z)-target)
    RJ=float(-math.log(EC1)-math.log(EC2)-target)
    return dict(B1=B1,B2=B2,R_J=RJ,EC=[EC1,EC2],target=target,Ea=Ea,m=m)

# verify fixed
with open(CAMPAIGN/"runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json") as f: n2=json.load(f)
p2=np.array([r for r in n2 if abs(r["s"]-U1)<1e-12][0]["p"],float); p2/=p2.sum()
su=U1; den=5-su-su*su; a=1/den;b=(1-su)/den;c=(1+su-su*su)/den
p1=np.zeros(7); p1[[0,1,2,3,5]]=[a,b,b,a,c]; p1sq=np.kron(p1,p1); p0=np.ones(49)/49
for nm,p in [("p2",p2),("p1sq",p1sq),("uniform",p0)]:
    r=evaluate(p); print(nm,"B1 %.9f B2 %.9f RJ %.9f EC %s target %.9f m %.9f"%(r["B1"],r["B2"],r["R_J"],r["EC"],r["target"],r["m"]))
# check membership Wp constant
print("max |W p2 - theta^-2|",float(np.max(np.abs(W@p2-1/TH**2))))

# random LP vertices
rng=np.random.default_rng(20261222); verts=[]; vstats=[]
for it in range(250):
    g=rng.normal(size=49); res=linprog(c=-(g@B),A_ub=-B,b_ub=np.zeros(49),A_eq=oneB[None,:],b_eq=[1.0],bounds=[(None,None)]*B.shape[1],method="highs")
    if not res.success: continue
    p=np.maximum(B@res.x,0); p[np.abs(p)<1e-10]=0
    if p.sum()<=0: continue
    p/=p.sum()
    if np.min(p)<0 or np.max(np.abs(W@p-1/TH**2))>1e-7: continue
    r=evaluate(p); r["support"]=int(np.sum(p>1e-9)); r["it"]=it
    verts.append(p); vstats.append(r)
vstats_sorted=sorted(vstats,key=lambda z:z["B1"])
print("vertices",len(vstats),"min B1 %.9f at support %d it %d; mean B1 %.6f; p2 B1 %.9f"%(vstats_sorted[0]["B1"],vstats_sorted[0]["support"],vstats_sorted[0]["it"],np.mean([s["B1"] for s in vstats]),evaluate(p2)["B1"]))
for s in vstats_sorted[:6]: print("  it",s["it"],"support",s["support"],"B1 %.6f B2 %.6f RJ %.6f target %.6f"%(s["B1"],s["B2"],s["R_J"],s["target"]))
# B1 along random segments: triangle second difference at t=.25,.5,.75 for concavity
cnt_conc_like=0; cnt_conv_like=0; mid_minus_avg=[]; tri=[]; linearity=[]
for k in range(200):
    i,j=rng.integers(0,len(verts),size=2)
    if i==j: continue
    pa,pb=verts[i],verts[j]
    r=[evaluate((1-t)*pa+t*pb) for t in [0,.25,.5,.75,1]]
    d=r[2]["B1"]-(r[0]["B1"]+r[4]["B1"])/2
    mid_minus_avg.append(d)
    if d>1e-12: cnt_conc_like+=1
    elif d< -1e-12: cnt_conv_like+=1
    # second differences at .25,.5,.75: if linear 0; concave: f(.5)-2f(.75)+f(1)<0 etc
    sd1=r[0]["B1"]-2*r[1]["B1"]+r[2]["B1"]
    sd2=r[1]["B1"]-2*r[2]["B1"]+r[3]["B1"]
    sd3=r[2]["B1"]-2*r[3]["B1"]+r[4]["B1"]
    tri.append((sd1,sd2,sd3))
    linearity.append(abs(sd1)+abs(sd2)+abs(sd3))
print("segments",len(mid_minus_avg),"concave-like",cnt_conc_like,"convex-like",cnt_conv_like,"min mid-avg",min(mid_minus_avg),"median",float(np.median(mid_minus_avg)))
print("second-difference mean",np.mean(np.array(tri),axis=0),"median abs curvature",float(np.median(linearity)))
# targeted segments with full values
target_segs={}
for nm,(pa,pb) in {"p2-unif":(p2,p0),"p2-p1sq":(p2,p1sq),"p1sq-unif":(p1sq,p0)}.items():
    arr=[]
    for t in [0,.01,.1,.25,.5,.75,.9,.99,1]:
        r=evaluate((1-t)*pa+t*pb); arr.append(dict(t=t,B1=r["B1"],B2=r["B2"],R_J=r["R_J"],target=r["target"]))
    target_segs[nm]=arr
    print(nm,[(z["t"],round(z["B1"],6),round(z["target"],6)) for z in arr])

# Check target linearity along segments? print target midpoint vs avg
lin_tar=[]
for nm,arr in target_segs.items():
    mid=arr[4]["target"]; avg=(arr[0]["target"]+arr[-1]["target"])/2; lin_tar.append((nm,mid-avg,mid,avg))
print("target midpoint-avg",lin_tar)

out=dict(fixed={nm:evaluate(p) for nm,p in [("p2",p2),("p1sq",p1sq),("uniform",p0)]},
         random_vertices=vstats_sorted,
         segments=dict(n=len(mid_minus_avg),B1_concave_like=cnt_conc_like,B1_convex_like=cnt_conv_like,min_mid_minus_avg=float(min(mid_minus_avg)),median_mid_minus_avg=float(np.median(mid_minus_avg)),mean_second_diff=[float(x) for x in np.mean(np.array(tri),axis=0)],median_abs_curvature=float(np.median(linearity))),
         targeted_segments=target_segs,
         target_mid_minus_avg=lin_tar,
         formula="w(a,y)=1_{a=y}+u 1_{y=a+-1}; P 7x7; m=theta^-2 on P2; r_b(y1)=(P W)_{y1,b}; EC1=m^-2 sum_{a,b,y1}P_ab w(a,y1)^2 r_b(y1)^2; EC2=m^-1 sum_{a,b,y1}P_ab w(a,y1) [sum_{y2}w(b,y2)^2 P_{y1,y2}^2]/r_b(y1) (sequential conditional on y1); Ea=m^-1 sum_{a,b,y1,y2}P_ab P_{y1,y2} w(a,y1) w(b,y2)(adj(a,y1)+adj(b,y2)); B1=2-EC1-EC2-Ea ln(1/u). On P2 W P W = theta^-2 J, m constant.")
with open(OUT/"01_B1_structure.json","w") as f: json.dump(out,f,indent=1)
