#!/usr/bin/env python3
"""Phase5 Pod A G_p audit:
- verify log_7(theta)=.616298696... and DP bound B(p)=2^(p-1)(5+2^p) threshold p* where B=theta;
- retest partition pinching inequality ||E(M)||_p^p <= k^(1-p)||M||_p^p:
  naive float eigen/svd zeros raised to p<1 create false violations;
  with relative threshold 1e-9*norm on singular values, test random projections."""
import json, math
import numpy as np
TH=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
def B(p): return 2**(p-1)*(5+2**p)
lo,hi=0.0,1.0
for _ in range(200):
    mid=(lo+hi)/2
    if B(mid)<TH: lo=mid
    else: hi=mid
pstar=(lo+hi)/2
out={"theta":TH,"log7theta":math.log(TH,7),"pstar_from_B":pstar,"lead_pstar":0.12381820485186351,
     "B_at_pstar":B(pstar),"B_minus_theta":B(pstar)-TH,"B_formula":"2^(p-1)*(5+2^p)",
     "p_where_7p_eq_theta":math.log(TH,7)}
# pinching retest
rng=np.random.default_rng(20261221)
res={}
for p in [0.01,0.05,0.1,0.3,0.5,0.9,1.0]:
    best_tr=0.0; best_naive=0.0; ntr=800
    for t in range(ntr):
        N=int(rng.choice([3,4,5,6,8,10])); k=int(rng.integers(2,min(6,N)+1))
        Q,_=np.linalg.qr(rng.normal(size=(N,N))+1j*rng.normal(size=(N,N)))
        cuts=sorted(rng.choice(np.arange(1,N),size=k-1,replace=False).tolist())
        ranks=[]; prev=0
        for c in cuts+[N]: ranks.append(c-prev); prev=c
        P=[]; start=0
        for r in ranks:
            Qi=Q[:,start:start+r]; P.append(Qi@Qi.conj().T); start+=r
        typ=t%5
        if typ==0: M=rng.normal(size=(N,N))+1j*rng.normal(size=(N,N))
        elif typ==1: M=np.ones((N,N),dtype=complex)
        elif typ==2: M=np.diag(rng.normal(size=N)).astype(complex)
        elif typ==3: M=sum(P)
        else: M=rng.normal(size=(N,N))
        EM=sum(Pi@M@Pi for Pi in P)
        sM=np.linalg.svd(M,compute_uv=False); sE=np.linalg.svd(EM,compute_uv=False)
        rhs=k**(1-p)*np.sum(sM**p)
        rn=np.sum(sE**p)/rhs if rhs>0 else 0
        tM=sM.copy(); tE=sE.copy()
        tM[tM<1e-9*max(1.0,sM[0])]=0; tE[tE<1e-9*max(1.0,sE[0])]=0
        rt=np.sum(tE**p)/(k**(1-p)*np.sum(tM**p))
        best_naive=max(best_naive,rn); best_tr=max(best_tr,rt)
    res[str(p)]={"max_ratio_truncated":best_tr,"max_ratio_naive":best_naive,"n":ntr}
out["pinching_retest"]=res
print(json.dumps(out,indent=2))
