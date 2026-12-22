#!/usr/bin/env python3
"""Phase-39: greedy/repair random 21-column 7D hitting covers K<=F7^21;
evaluate R2/Rphi via MITM10+11 D-trie; direct baselines; numeric."""
import json,math,itertools,random,time
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
N=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1)
# points all nonzero F7^7
idx=np.arange(1,7**7,dtype=np.int64); P=np.zeros((len(idx),7),dtype=np.int8); t=idx.copy()
for j in range(7): P[:,j]=(t%7).astype(np.int8); t//=7
print("points",P.shape,flush=True)
rng=np.random.default_rng(20270601)
def build_cover(max_steps=6000,cand=400):
    C=rng.integers(0,7,size=(21,7),dtype=np.int8)
    for j in range(21):
        if not np.any(C[j]): C[j,rng.integers(0,7)]=1
    K=(P@C.T)%7; hit=((K==3)|(K==4)); cnt=hit.sum(axis=1)
    for it in range(max_steps):
        unc=int(np.sum(cnt==0))
        if unc==0: return C,{"steps":it,"uncovered":0}
        j=int(rng.integers(21))
        hitj=hit[:,j].astype(np.int16); other=cnt-hitj
        Uj=np.where(other==0)[0]
        if len(Uj)==0: continue
        oldcov=int(np.sum((cnt[Uj]==0)))
        Cs=rng.integers(0,7,size=(cand,7),dtype=np.int8)
        # ensure nonzero candidates
        Cs[np.all(Cs==0,axis=1),0]=1
        V=(P[Uj]@Cs.T)%7; cov=((V==3)|(V==4)).sum(axis=0); bi=int(np.argmax(cov))
        newcov=int(cov[bi])
        if newcov>=oldcov or rng.random()<0.15:
            C[j]=Cs[bi]; Knew=(P@C[j])%7; newhit=((Knew==3)|(Knew==4)); cnt=cnt-hitj+newhit.astype(np.int16); hit[:,j]=newhit
    return None,{"steps":max_steps,"uncovered":int(np.sum(cnt==0))}
def hitting_check(K):
    # K shape7x21; all nonzero combos; chunked
    bad=0
    for start in range(0,len(P),50000):
        X=P[start:start+50000]; V=(X@K)%7; bad+=int(np.sum(~np.any((V==3)|(V==4),axis=1)))
    return bad==0
# MITM D + evaluator (from Phase36 compact)
def enumd(k):
    T=np.array(list(itertools.product((0,1,6),repeat=k)),dtype=np.int16); w=np.sum((T==1)|(T==6),axis=1).astype(np.int16); return T,w
L9,wl9=enumd(9); REN,wr12=enumd(12)
def D_mitm(basis):
    B=np.array(basis,dtype=int)%7; sL=(L9@B[:,:9].T)%7; sR=(REN@B[:,9:].T)%7
    idxm={}
    for j in range(len(REN)):
        key=tuple(int(x) for x in ((-sR[j])%7)); idxm.setdefault(key,[]).append(j)
    outD=[]; outw=[]
    for i in range(len(L9)):
        key=tuple(int(x) for x in sL[i])
        for j in idxm.get(key,[]): outD.append(np.concatenate([L9[i],REN[j]])); outw.append(int(wl9[i]+wr12[j]))
    return np.array(outD,dtype=np.int16),np.array(outw,dtype=np.int16)
def phi(C):
    if C>=1: return 0.0
    if C<=1/7: return math.log(7)
    best=1e9
    for m in range(2,8):
        mu=1/m; V=C-1/m
        if V<-1e-14: continue
        for k in range(1,m):
            db=math.sqrt(max(0,V)*(m-k)/(k*m)); da=math.sqrt(max(0,V)*k/((m-k)*m)); b=mu+db; a=mu-da
            if a<-1e-9: continue
            a=max(1e-300,a); b=max(1e-300,b); ent=-k*b*math.log(b)-(m-k)*a*math.log(a); best=min(best,ent)
    return best
def eval_basis(basis,label):
    Df,wf=D_mitm(basis); Kp=7**(21-len(basis)); Wf=np.array([u1**int(w) for w in wf]); Z=float(Wf.sum()); E=float(np.sum(wf*Wf))/Z; target=E*math.log(1/u1)
    R2=0; Rp=0
    for i in range(21):
        groups={}
        for dd,w in zip(Df,Wf):
            pref=tuple(int(x) for x in dd[:i]); arr=groups.get(pref)
            if arr is None: arr=np.zeros(7); groups[pref]=arr
            arr[int(dd[i])]+=w
        er=0; erp=0
        for pref,mass in groups.items():
            mm=float(mass.sum()); q=mass/mm; C=float(np.sum(q*q)); p=mm/Z; er-=p*math.log(C); erp+=p*phi(round(C,15))
        R2+=er; Rp+=erp
    return {"label":label,"basis":[list(map(int,b)) for b in basis],"D_size":len(Df),"E":E,"target":target,"R2":R2-target,"R_phi":Rp-target,"hitting":True}
rows=[]; t0=time.time()
for k in range(2):
    C,info=build_cover(); K=C.T.astype(int)%7
    ok=hitting_check(K) if C is not None else False
    print("cover",k,"built",C is not None,info,"hit",ok,"t",round(time.time()-t0,1),flush=True)
    if C is not None and ok:
        r=eval_basis(K,"randcover%d"%k); rows.append(r); print("EVAL",r["label"],"D",r["D_size"],"R2",r["R2"],"Rphi",r["R_phi"],flush=True)
out={"rows":rows,"n_covers":len(rows),"elapsed":time.time()-t0,"min_R2":min(rows,key=lambda r:r["R2"]) if rows else None,"min_Rphi":min(rows,key=lambda r:r["R_phi"]) if rows else None,
     "negative_R2":[r["label"] for r in rows if r["R2"]<=0],"negative_Rphi":[r["label"] for r in rows if r["R_phi"]<=0],
     "below_n9_R2":[r["label"] for r in rows if r["R2"]<0.006290758767103943],"below_n9_Rphi":[r["label"] for r in rows if r["R_phi"]<0.429682791149131],
     "note":"greedy/repair random 21-column covers; MITM9+12 D-trie; numeric; non-exhaustive."}
with open(OUT/"general7d_cover.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print("DONE",[(r["label"],r["D_size"],r["R2"],r["R_phi"]) for r in rows])
