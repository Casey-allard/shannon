#!/usr/bin/env python3
"""Phase-30: n15 5D hitting K; MITM D-trie R2/Rphi; direct sums n6+n9,
n6+n6+line, n12best+line; shear search around direct-sum bases."""
import json, math, itertools, random, time, functools
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
N=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1)
@functools.lru_cache(maxsize=None)
def phi(C):
    if C>=1: return 0.0
    if C<=1/7: return math.log(7)
    best=1e9
    for m in range(1,8):
        mu=1.0/m; V=C-1.0/m
        if V<-1e-14: continue
        V=max(0.0,V)
        for k in range(1,m):
            db=math.sqrt(V*(m-k)/(k*m)); da=math.sqrt(V*k/((m-k)*m)); b=mu+db; a=mu-da
            if a<-1e-12: continue
            a=max(0.0,a); ent=-k*(b*math.log(b) if b>0 else 0.0)-(m-k)*(a*math.log(a) if a>0 else 0.0)
            if ent<best: best=ent
    return best
def enum_diffs(k):
    # all 3^k difference vectors in {0,1,6}; returns (3^k,k), weights
    T=np.array(list(itertools.product((0,1,6),repeat=k)),dtype=np.int16)
    w=np.sum((T==1)|(T==6),axis=1).astype(np.int16)
    return T,w
_ED={}
def get_diffs(k):
    if k not in _ED: _ED[k]=enum_diffs(k)
    return _ED[k]
def D_from_basis_mitm(basis,n):
    B=np.array(basis,dtype=int)%7; d=len(basis); a=n//2; b=n-a
    L,wl=get_diffs(a); R,wr=get_diffs(b)
    sL=(L@B[:,:a].T)%7; sR=(R@B[:,a:].T)%7
    # group right by syndrome tuple
    idx={}
    for j in range(len(R)):
        key=tuple(int(x) for x in ((-sR[j])%7))
        idx.setdefault(key,[]).append(j)
    outD=[]; outw=[]
    for i in range(len(L)):
        key=tuple(int(x) for x in sL[i])
        js=idx.get(key)
        if js:
            for j in js:
                outD.append(np.concatenate([L[i],R[j]])); outw.append(int(wl[i]+wr[j]))
    return np.array(outD,dtype=np.int16),np.array(outw,dtype=np.int16)
def hitting_basis(basis,n):
    b=np.array(basis,dtype=int)%7; dim=len(basis)
    pts=np.array(list(itertools.product(range(7),repeat=dim)),dtype=np.int16); pts=pts[np.any(pts!=0,axis=1)]
    K=(pts@b)%7; bad=int(np.sum(~np.any((K==3)|(K==4),axis=1)))
    return {"dim":dim,"nonzero_codewords":int(len(pts)),"fail_count":bad,"hits_34":bad==0}
def eval_basis(basis,n,label="",do_hit=True):
    Df,wf=D_from_basis_mitm(basis,n); Kp=7**(n-len(basis)); weights=np.array([u1**int(w) for w in wf])
    Z=float(weights.sum()); Z2=float(np.sum((u1*u1)**wf)); E=float(np.sum(wf*weights))/Z; m=Z/Kp
    Cfull=Z2/(Kp*Kp*m*m); target=E*math.log(1/u1); Rfull=-math.log(Cfull)-target
    ER2=0.0; ERp=0.0; EC=[]
    for i in range(n):
        groups={}
        for dd,w in zip(Df,weights):
            pref=tuple(int(x) for x in dd[:i]); arr=groups.get(pref)
            if arr is None: arr=np.zeros(7); groups[pref]=arr
            arr[int(dd[i])]+=w
        er=0.0; erp=0.0; ec=0.0
        for pref,mass in groups.items():
            mm=float(mass.sum()); q=mass/mm; C=float(np.sum(q*q)); prob=mm/Z
            er-=prob*math.log(C); erp+=prob*phi(round(C,15)); ec+=prob*C
        ER2+=er; ERp+=erp; EC.append(ec)
    out={"label":label,"n":n,"basis":[list(map(int,b)) for b in basis],"D_size":len(Df),"E":E,"m":m,"K_perp_size":Kp,
         "C_full":Cfull,"R_full":Rfull,"R2":ER2-target,"R_phi":ERp-target,"EC":EC,"target":target}
    if do_hit: out["hitting"]=hitting_basis(basis,n)
    return out
def direct_sum_basis(bs):
    n=sum(len(b[0]) for b in bs); rows=[]; off=0
    for b in bs:
        l=len(b[0])
        for r in b:
            row=[0]*n; row[off:off+l]=list(r); rows.append(row)
        off+=l
    return rows
K=[[1,1,2,4,6,4],[5,3,2,1,5,6]]; Ks=[[4,2,1,4,3,0],[4,3,1,1,0,2]]
L=[[1,2,3]]; n9=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
# n12 bases constructed
n12_KK=direct_sum_basis([K,K]); n12_KsKs=direct_sum_basis([Ks,Ks]); n12_K6Ks=direct_sum_basis([K,Ks]); n12_Kst2=direct_sum_basis([Ks,L,L])
bases={"K6+n9best":direct_sum_basis([K,n9]),"K*+n9best":direct_sum_basis([Ks,n9]),
       "K6+K6+line":direct_sum_basis([K,K,L]),"K*+K*+line":direct_sum_basis([Ks,Ks,L]),"K6+K*+line":direct_sum_basis([K,Ks,L]),
       "n12(K*+K*)+line":direct_sum_basis([Ks,Ks,L]),"n12(K*+2lines)+line":direct_sum_basis([Ks,L,L,L]),
       "n12(K6+K6)+line":direct_sum_basis([K,K,L]),"n12(K6+K*)+line":direct_sum_basis([K,Ks,L])}
rows=[]; t0=time.time()
for lab,b in bases.items():
    r=eval_basis(b,15,lab); rows.append(r); print(lab,"D",r["D_size"],"R2",r["R2"],"Rphi",r["R_phi"],"Rfull",r["R_full"],"hit",r["hitting"]["hits_34"],flush=True)
# shear search around bases
starts={k:bases[k] for k in ["K6+n9best","K*+n9best","K6+K6+line","K*+K*+line","n12(K*+2lines)+line"]}
rng=random.Random(20270103); tested={}; hits=0; t1=time.time()
for name,b0 in starts.items():
    B0=np.array(b0,dtype=int)%7
    for it in range(120):
        B=B0.copy(); nops=rng.randint(1,3)
        for _ in range(nops):
            j=rng.randrange(15); k=rng.randrange(15)
            if j==k: continue
            typ=rng.random()
            if typ<.75:
                c=rng.randrange(1,7); B[:,j]=(B[:,j]+c*B[:,k])%7
            elif typ<.88:
                c=rng.choice([1,6]); B[:,j]=(c*B[:,j])%7
            else: B[:,[j,k]]=B[:,[k,j]]
        if np.linalg.matrix_rank(B.astype(float))<5: continue
        hb=hitting_basis(B.tolist(),15)
        if not hb["hits_34"]: continue
        hits+=1
        M=B.copy(); r=0
        for c in range(15):
            pr=next((ii for ii in range(r,5) if M[ii,c]%7!=0),None)
            if pr is None: continue
            M[[r,pr]]=M[[pr,r]]; inv=pow(int(M[r,c]),-1,7); M[r]=(M[r]*inv)%7
            for ii in range(5):
                if ii!=r and M[ii,c]%7: M[ii]=(M[ii]-M[ii,c]*M[r])%7
            r+=1
            if r==5: break
        key=tuple(M.reshape(-1).tolist())
        if key in tested: continue
        tested[key]=1
        rr=eval_basis(B.tolist(),15,"%s_sh%d"%(name,it)); rr["source"]=name; rows.append(rr); 
        if len(tested)%25==0: print("shears evaluated",len(tested),"hits",hits,"cur min R2",min(x["R2"] for x in rows),"elapsed",round(time.time()-t1,1),flush=True)
out={"rows":rows,"n_shears":len(tested),"n_hits":hits,"elapsed":time.time()-t0,
     "min_R2":min(rows,key=lambda r:r["R2"]),"min_Rphi":min(rows,key=lambda r:r["R_phi"]),
     "negative_R2":[r["label"] for r in rows if r["R2"]<=0],"negative_Rphi":[r["label"] for r in rows if r["R_phi"]<=0],
     "note":"MITM D-trie numeric; direct sums + shear search; not exhaustive."}
with open(OUT/"hitting5d_n15.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
for r in sorted(rows,key=lambda r:r["R2"])[:8]: print("BEST R2",r["label"],r["R2"],r["R_phi"],r["R_full"],r["D_size"])
for r in sorted(rows,key=lambda r:r["R_phi"])[:5]: print("BEST Rphi",r["label"],r["R_phi"],r["R2"])
print("MIN R2",out["min_R2"]["label"],out["min_R2"]["R2"],"MIN Rphi",out["min_Rphi"]["label"],out["min_Rphi"]["R_phi"],"neg",out["negative_R2"],out["negative_Rphi"])
