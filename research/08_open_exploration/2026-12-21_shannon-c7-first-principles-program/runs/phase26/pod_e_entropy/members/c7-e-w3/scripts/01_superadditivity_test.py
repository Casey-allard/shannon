#!/usr/bin/env python3
"""Phase 26 (c7-e-w3): test universal X-slice superadditivity R_J(p)>=sum_a w_a R_J(p_a) for arbitrary p."""
import json,math
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; CAMPAIGN=HERE.parents[5]
U1=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U1); LN=math.log(1/U1)
def mat(s):
    M=np.zeros((7,7))
    for i in range(7):M[i,i]=1;M[i,(i+1)%7]=s;M[i,(i-1)%7]=s
    return M
def tensorW(n,s=U1):
    W=np.array([[1.0]])
    for _ in range(n): W=np.kron(W,mat(s))
    return W
def adj(n):
    A1=mat(1)-np.eye(7); A=np.zeros((7**n,7**n))
    for ax in range(n):
        term=np.array([[1.0]])
        for j in range(n):term=np.kron(term,A1 if j==ax else np.ones((7,7)))
        A+=term
    return A
Wc={};Ac={}
def getWA(n):
    if n not in Wc: Wc[n]=tensorW(n); Ac[n]=adj(n)
    return Wc[n],Ac[n]
def evaluate(p,n):
    p=np.asarray(p,float); s=float(p.sum()); p=p/s
    W,A=getWA(n); m=float(p@(W@p));
    if m<=1e-300: return dict(R_J=0.0,EC=[1.0]*n,target=0.0,m=m,Ea=0.0)
    Ea=float(p@((A*W)@p))/m; target=Ea*LN; EC=[]; R2v=0.0
    for x in range(7**n):
        px=p[x]
        if px<=1e-16: continue
        K=(p*W[x,:]/m).reshape((7,)*n); masses=[]
        for i in range(n+1):
            axes=tuple(range(i,n)); mm=K.sum(axis=axes) if axes else K; masses.append(np.asarray(mm).reshape(7**i))
        for i in range(n):
            mi=masses[i]; mi1=masses[i+1].reshape(7**i,7); cmean=0.0
            for pre in range(7**i):
                if mi[pre]>1e-300:
                    qv=mi1[pre]/mi[pre]; c=float(np.sum(qv*qv)); cmean+=mi[pre]*c; R2v+=px*mi[pre]*(-math.log(c))
            if i<len(EC): EC[i]+=px*cmean
            else: EC.append(px*cmean)
    # EC initialized issue: if n>0 we appended? initialize correctly
    return dict(R_J=float(-np.sum(np.log(EC))-target),R2=float(R2v-target),EC=EC,target=target,m=m,Ea=Ea)

def evaluate2(p,n):
    p=np.asarray(p,float); p=p/p.sum(); W,A=getWA(n); m=float(p@(W@p)); Ea=float(p@((A*W)@p))/m; target=Ea*LN
    EC=np.zeros(n); R2v=0.0
    for x in range(7**n):
        px=p[x]
        if px<=1e-16: continue
        K=(p*W[x,:]/m).reshape((7,)*n); masses=[]
        for i in range(n+1):
            axes=tuple(range(i,n)); mm=K.sum(axis=axes) if axes else K; masses.append(np.asarray(mm).reshape(7**i))
        for i in range(n):
            mi=masses[i]; mi1=masses[i+1].reshape(7**i,7)
            for pre in range(7**i):
                if mi[pre]>1e-300:
                    qv=mi1[pre]/mi[pre]; c=float(np.sum(qv*qv)); EC[i]+=px*mi[pre]*c; R2v+=px*mi[pre]*(-math.log(c))
    return dict(R_J=float(-np.sum(np.log(EC))-target),R2=float(R2v-target),EC=EC.tolist(),target=target,m=m,Ea=Ea)

def slices_RJ(p,n):
    p=np.asarray(p,float); p=p/p.sum(); arr=p.reshape((7,)*n); out=[]
    for a in range(7):
        sub=arr[a] if n==1 else arr[a]
        w=float(np.sum(sub)); pp=np.asarray(sub).reshape(-1)/(w if w>1e-300 else 1.0)
        if w<=1e-300: out.append((w,0.0,None)); continue
        r=evaluate2(pp,n-1) if n>1 else dict(R_J=0.0,R2=0.0)
        out.append((w,r["R_J"],r))
    return out

rng=np.random.default_rng(20261223)
# n1 R_J >=0 arbitrary random tests
mins=[1e9,1e9]; neg=[0,0]
for n in [1,2]:
    for k in range(1000 if n==1 else 400):
        alpha=rng.choice([0.01,0.05,0.2,1.0,5.0])
        p=rng.dirichlet(np.ones(7**n)*alpha)
        r=evaluate2(p,n)
        if r["R_J"]<mins[n-1]: mins[n-1]=r["R_J"]; argmin=(n,k,p.copy(),r)
        if r["R_J"]<0: neg[n-1]+=1
    print("n",n,"min R_J random",mins[n-1],"neg",neg[n-1])
# n2 arbitrary superadditivity tests
vals=[]; negcount=0; worst=None; worstnegRJ=None
for k in range(400):
    alpha=rng.choice([0.01,0.05,0.2,1.0,5.0])
    p=rng.dirichlet(np.ones(49)*alpha)
    r=evaluate2(p,2); sr=slices_RJ(p,2); wm=sum(w*rr for w,rr,_ in sr); d=r["R_J"]-wm; vals.append(d)
    if d< -1e-9: negcount+=1; print("NEG n2",k,"alpha",alpha,"RJ",r["R_J"],"wm",wm,"d",d)
    if worst is None or d<worst[0]: worst=(d,p.copy(),r,sr,wm)
    if worstnegRJ is None or r["R_J"]<worstnegRJ[0]: worstnegRJ=(r["R_J"],p.copy(),r)
print("n2 random",len(vals),"neg",negcount,"min delta",min(vals),"median",float(np.median(vals)))
# sparse/atomic n2 tests: support 1..10 random
sp_vals=[]; worst_sp=None
for k in range(300):
    supp_size=int(rng.integers(1,12)); supp=rng.choice(49,supp_size,replace=False); p=np.zeros(49); w=rng.dirichlet(np.ones(supp_size)*rng.choice([0.05,0.5,2.0])); p[supp]=w
    r=evaluate2(p,2); sr=slices_RJ(p,2); wm=sum(ww*rr for ww,rr,_ in sr); d=r["R_J"]-wm; sp_vals.append(d)
    if worst_sp is None or d<worst_sp[0]: worst_sp=(d,p.copy(),r,sr,wm)
    if d< -1e-9: print("NEG sparse",k,"supp",supp_size,"RJ",r["R_J"],"wm",wm,"d",d)
print("sparse",len(sp_vals),"min delta",min(sp_vals),"neg",sum(1 for d in sp_vals if d< -1e-9))
# targeted: delta near uniform, point mass, line crystal etc
out=dict(n1_min_random=mins[0],n2_min_random=mins[1],random_delta=dict(n=len(vals),neg=negcount,min=float(min(vals)),median=float(np.median(vals)),max=float(max(vals))),sparse_delta=dict(n=len(sp_vals),min=float(min(sp_vals)),neg=int(sum(1 for d in sp_vals if d< -1e-9))),worst=dict(delta=float(worst[0]),p=worst[1].tolist(),RJ=worst[2]["R_J"],weighted=float(worst[4])),
         worst_sparse=dict(delta=float(worst_sp[0]),p=worst_sp[1].tolist(),RJ=worst_sp[2]["R_J"],weighted=float(worst_sp[4]),slices=[(float(w),float(rr)) for w,rr,_ in worst_sp[3]]),
         worst_negative_RJ=dict(R_J=float(worstnegRJ[0]),p=worstnegRJ[1].tolist(),R2=worstnegRJ[2]["R2"]))
with open(OUT/"01_superadditivity_test.json","w") as f: json.dump(out,f,indent=1)
