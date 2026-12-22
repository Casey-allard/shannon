#!/usr/bin/env python3
"""Phase-54: verify phi vs g candidate; LP optimize alpha,beta; evaluate crystals."""
import json,math,time
import numpy as np
from scipy.optimize import linprog
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
P32=HERE.parents[4]/"phase32/pod_e_entropy/members/c7-e-w4/outputs/envelope_all.json"
P48=HERE.parents[4]/"phase48/pod_s_spectral/w1_dense_simplex/outputs/summary.json"
def phi(C):
    if C>=1-1e-15: return 0.0
    if C<=1/7+1e-15: return math.log(7)
    best=1e9
    for m in range(2,8):
        if m*C<1-1e-12: continue
        for k in range(1,m):
            d2=(m*C-1)/(k*(m-k))
            if d2<-1e-12: continue
            d=math.sqrt(max(0,d2)); a=(1-k*d)/m; b=a+d
            if a<-1e-9 or b>1+1e-9: continue
            a=max(0,min(1,a)); b=max(0,min(1,b)); H=0
            if b>0: H-=k*b*math.log(b)
            if a>0: H-=(m-k)*a*math.log(a)
            best=min(best,H)
    return best
# grid constraints, denser near 0.5,0.6,1/7,1
xs=list(np.linspace(1/7,1,4001))
for base in [1/7,1/2,3/5,1/3,2/5,1.0]:
    for eps in [1e-7,1e-6,1e-5,1e-4,1e-3,1e-2,.02,.05]:
        for sg in [-1,1]:
            C=base+sg*eps
            if 1/7<=C<=1: xs.append(C)
xs=sorted(set(round(x,14) for x in xs)); phis=[phi(x) for x in xs]
# constraint alpha*(-ln C)+beta*(1-C) <= phi(C)
A=[[-math.log(C),(1-C)] for C in xs]; bvec=phis
# candidate
a0=-0.8025;b0=2.4934
marg=[phi(C)-(a0*(-math.log(C))+b0*(1-C)) for C in xs]; imin=min(range(len(xs)),key=lambda i:marg[i])
print("candidate min margin",marg[imin],"at C",xs[imin],"n_viol",sum(1 for z in marg if z<-1e-9),flush=True)
# LP1 max aggregate G over known available EC rows
d32=json.loads(P32.read_text()); rows=[]
for r in d32["rows"]:
    EC=np.array(r["EC"],float); Eneg=float(sum(r["EY"])); target=Eneg-r["R2"]; z=float(np.sum(1-EC)); rows.append({"label":r["label"],"n":r["n"],"EC":EC.tolist(),"Eneg":Eneg,"z":z,"target":target,"R2":r["R2"],"Rphi":r.get("R_phi",None)})
# add n9 C1 from Phase48
d48=json.loads(P48.read_text()); vc=d48["validation"]["C1"]["vertex"]; EC=np.array(vc["EC"],float); Eneg=vc["R2"]+vc["target"]; z=float(np.sum(1-EC)); rows.append({"label":"n9 C1 Rphi-min","n":9,"EC":EC.tolist(),"Eneg":Eneg,"z":z,"target":vc["target"],"R2":vc["R2"],"Rphi":vc["R_phi"]})
# LP aggregate G = sum(alpha Eneg + beta z - target)
c=[-sum(r["Eneg"] for r in rows),-sum(r["z"] for r in rows)]
res=linprog(c,A_ub=A,b_ub=bvec,bounds=[(None,None),(None,None)],method='highs')
print("LP aggregate",res.success,res.x,res.fun,res.message,flush=True)
ab_agg=list(res.x) if res.success else None
# minimax margin: variables alpha,beta,m; alpha*a_j+beta*b_j+m <= phi_j; maximize m => minimize -m
A2=[A[i]+[1.0] for i in range(len(xs))]; c2=[0,0,-1.0]
res2=linprog(c2,A_ub=A2,b_ub=bvec,bounds=[(None,None),(None,None),(None,None)],method='highs')
print("LP minimax",res2.success,res2.x,res2.fun,flush=True)
ab_mm=list(res2.x[:2]) if res2.success else None
# evaluate candidates on rows
def evalab(ab):
    a,b=ab; out=[]
    for r in rows:
        G=a*r["Eneg"]+b*r["z"]-r["target"]; rp=r["Rphi"]; out.append({"label":r["label"],"G":G,"Rphi":rp,"margin":(rp-G if rp is not None else None),"R2":r["R2"],"n":r["n"]})
    return out
allout={"candidate":{"alpha":a0,"beta":b0,"grid_min_margin":marg[imin],"at_C":xs[imin],"violations":sum(1 for z in marg if z<-1e-9),"rows":evalab([a0,b0])},"lp_aggregate":{"alpha":ab_agg[0] if ab_agg else None,"beta":ab_agg[1] if ab_agg else None,"rows":evalab(ab_agg) if ab_agg else []},"lp_minimax":{"alpha":ab_mm[0] if ab_mm else None,"beta":ab_mm[1] if ab_mm else None,"grid_min_margin":res2.x[2] if res2.success else None,"rows":evalab(ab_mm) if ab_mm else []}}
for k in ["candidate","lp_aggregate","lp_minimax"]:
    z=allout[k]; print("\n",k,z["alpha"],z["beta"])
    for r in z["rows"]: print("%-25s n%d G=%.8f Rphi=%s"%(r["label"],r["n"],r["G"],str(r["Rphi"])))
with open(OUT/"primal_bound.json","w") as f: f.write(json.dumps(allout,indent=2)+"\n")
