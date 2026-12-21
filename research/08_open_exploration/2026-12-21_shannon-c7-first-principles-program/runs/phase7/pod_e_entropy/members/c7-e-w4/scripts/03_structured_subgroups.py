#!/usr/bin/env python3
"""Phase-7 task 2/4: structured linear-code orthogonal complements K^perp at u1
and perturbations/mixtures around hyperplane H.  For K<=F7^n with every nonzero
codeword hitting {3,4}, p=uniform on K^perp lies in ker R_n (face; global
minimizer at u1, m=theta^-n).  We compute H/n, Delta, beta, RENYI etc.
Also mixtures (1-t)p_H + t q within the u1 face for several q and t.
"""
import json, math, itertools
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
RUNS=HERE.parents[4]; PH6=RUNS/"phase6"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
N=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1)
def stats_uniform_subgroup(n,v):
    states=[x for x in itertools.product(range(7),repeat=n) if sum(a*b for a,b in zip(v,x))%7==0]
    K=len(states); P=np.array(states,dtype=np.int16)
    aa=np.zeros((K,K),dtype=np.int8); ok=np.ones((K,K),dtype=bool)
    for c in range(n):
        diff=(P[:,None,c]-P[None,:,c])%7
        adj=(diff==1)|(diff==6); eq=(diff==0)
        ok &= (adj|eq); aa+=adj.astype(np.int8)
    # W only where ok; compute s^aa at u1
    # to save memory use formula sums over a
    s=u1; total=0.0; E=0.0; Hq=0.0
    # m = sum W / K^2
    Wsum=0.0
    counts={}
    for a in range(n+1):
        mask=ok&(aa==a); cnt=int(mask.sum()); counts[a]=cnt
        Wsum+=cnt*(s**a)
    m=Wsum/(K*K); K2=K*K
    for a,cnt in counts.items():
        if cnt==0: continue
        qi=(s**a)/(K2*m)          # q per ordered pair in class a
        q=cnt*qi                  # aggregated class weight
        Hq-=cnt*qi*math.log(qi); E+=a*q
    H=math.log(K)  # uniform on K elements
    qx=1.0/(K*m)
    I=2*H-Hq; Delta=(H+math.log(m))/n; beta=Delta/(I/n)
    return {"label":"K^perp n=%d v=%s"%(n,v),"n":n,"v":v,"K":K,"support_size":K,"m":m,"theta_minus_n":theta**(-n),
            "m_ratio_to_theta":m/theta**(-n),"H":H,"H_per_n":H/n,"Hq":Hq,"qx":qx,"E":E,"Lambda":E/n,
            "I":I,"I_over_n":I/n,"Delta":Delta,"beta":beta,"counts_a":counts}
def stats_dense(p,n,s=u1):
    p=np.asarray(p,float); Nn=7**n
    states=list(itertools.product(range(7),repeat=n))
    W=np.ones((Nn,Nn))
    # vectorized build W via pairs coordinate difference
    P=np.array(states,dtype=np.int16)
    ok=np.ones((Nn,Nn),bool); aa=np.zeros((Nn,Nn),np.int8)
    for c in range(n):
        diff=(P[:,None,c]-P[None,:,c])%7; adj=(diff==1)|(diff==6)
        ok&=(adj|(diff==0)); aa+=adj.astype(np.int8)
    W=np.where(ok,s**aa,0.0)
    m=float(p@W@p)
    H=-sum(float(x)*math.log(float(x)) for x in p if x>1e-300)
    q=(p[:,None]*p[None,:]*W)/m; qpos=q[q>1e-300]; Hq=-float(np.sum(qpos*np.log(qpos)))
    E=float(np.sum((aa*q).ravel())); Delta=(H+math.log(m))/n; I=2*H-Hq; beta=Delta/(I/n)
    return {"n":n,"m":m,"H":H,"H_per_n":H/n,"Hq":Hq,"E":E,"Lambda":E/n,"I":I,"I_over_n":I/n,"Delta":Delta,"beta":beta,"qx":float(np.sum(p*p))/m}
if __name__=="__main__":
    out={"u1":u1,"theta":theta,"subgroups":[],"mixtures":[]}
    for n,v in [(3,[1,2,3]),(4,[1,2,3,3]),(5,[1,2,3,3,3])]:
        r=stats_uniform_subgroup(n,v); out["subgroups"].append(r)
        print("n=%d K=%d m=%.12g theta^-n=%.12g mratio=%.12g H/n=%.8f Delta=%.8f beta=%.8f E=%.8f"%(
            n,r["K"],r["m"],r["theta_minus_n"],r["m_ratio_to_theta"],r["H_per_n"],r["Delta"],r["beta"],r["E"]),flush=True)
    # n=6 direct sum H x H from n=3 stats product
    r3=out["subgroups"][0]
    r6={"label":"direct sum H x H (n=6)","n":6,"v":[[1,2,3,0,0,0],[0,0,0,1,2,3]],"K":r3["K"]**2,
        "m":r3["m"]**2,"theta_minus_n":theta**(-6),"H":2*r3["H"],"H_per_n":r3["H_per_n"],
        "Hq":2*r3["Hq"],"qx":r3["qx"]**2,"E":2*r3["E"],"Lambda":r3["Lambda"],"I":2*r3["I"],
        "I_over_n":r3["I"]/3,"Delta":r3["Delta"],"beta":r3["beta"],"m_ratio_to_theta":(r3["m"]/theta**(-3))**2}
    out["subgroups"].append(r6)
    print("n=6 direct sum HxH H/n=%.8f Delta=%.8f beta=%.8f"%(r6["H_per_n"],r6["Delta"],r6["beta"]))
    # mixtures at u1 n=3 with known p1,p2
    with open(PH6/"u1_known_products.json") as f: d=json.load(f)
    p1=np.array(d["p1"]); p2=np.array(d["p2"])
    Hvec=np.zeros(343)
    for idx,x in enumerate(itertools.product(range(7),repeat=3)):
        if (x[0]+2*x[1]+3*x[2])%7==0: Hvec[idx]=1/49
    qs={"p1xp1xp1":np.kron(np.kron(p1,p1),p1),"p1xp2":np.kron(p1,p2),"uniform":np.ones(343)/343,"p2":None}
    # p2 is n=2 so not n=3; skip
    for qname,q in qs.items():
        if q is None: continue
        for t in [0.0,0.05,0.1,0.25,0.5,0.75,1.0]:
            p=(1-t)*Hvec+t*q; st=stats_dense(p,3); st["label"]="mix H with %s t=%.2f"%(qname,t); out["mixtures"].append(st)
    # print beta ranges of mixtures
    betas=[r["beta"] for r in out["mixtures"]]; deltas=[r["Delta"] for r in out["mixtures"]]; hpn=[r["H_per_n"] for r in out["mixtures"]]
    print("mixtures (H with p1^3,p1xp2,uniform) beta min=%.8f max=%.8f Delta min=%.8f H/n min=%.8f"%(min(betas),max(betas),min(deltas),min(hpn)))
    with open(OUT/"structured_subgroups.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
