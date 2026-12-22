#!/usr/bin/env python3
"""Phase-34: n18 6D hitting K MITM D-trie; direct sums, permutations and shears
around n9best pair; seek R2 below .006290758767 or R2/Rphi<=0. Numeric."""
import json, math, itertools, random, time
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
N=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1)
# vectorized phi grid
_CG=np.linspace(1/7,1,100001); _best=np.full_like(_CG,np.inf)
for _m in range(2,8):
    _V=_CG-1.0/_m; _ok=_V>=-1e-14
    for _k in range(1,_m):
        _db=np.sqrt(np.maximum(0,_V)*(_m-_k)/(_k*_m)); _da=np.sqrt(np.maximum(0,_V)*_k/((_m-_k)*_m)); _b=1.0/_m+_db; _a=1.0/_m-_da
        _good=_ok&(_a>=-1e-9); _a=np.clip(_a,1e-300,None); _b=np.clip(_b,1e-300,None)
        _ent=-_k*_b*np.log(_b)-(_m-_k)*_a*np.log(_a)
        _best=np.minimum(_best,np.where(_good,_ent,np.inf))
_PHIG=np.where(_CG>=1,0.0,np.where(_CG<=1/7+1e-15,np.log(7),_best))
def phi_arr(C): return np.interp(C,_CG,_PHIG,left=math.log(7),right=0.0)
def diffs9():
    T=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int16); w=np.sum((T==1)|(T==6),axis=1).astype(np.int16); return T,w
_DL=None
def getD9():
    global _DL
    if _DL is None: _DL=diffs9()
    return _DL
def D_mitm18(basis):
    B=np.array(basis,dtype=int)%7; d=len(basis); L,wl=getD9(); R,wr=getD9()
    sL=(L@B[:,:9].T)%7; sR=(R@B[:,9:].T)%7
    idx={}
    for j in range(len(R)):
        key=tuple(int(x) for x in ((-sR[j])%7)); idx.setdefault(key,[]).append(j)
    outD=[]; outw=[]
    for i in range(len(L)):
        key=tuple(int(x) for x in sL[i])
        for j in idx.get(key,[]):
            outD.append(np.concatenate([L[i],R[j]])); outw.append(int(wl[i]+wr[j]))
    return np.array(outD,dtype=np.int16),np.array(outw,dtype=np.int16)
def hitting_basis(basis,n):
    b=np.array(basis,dtype=int)%7; dim=len(basis); pts=np.array(list(itertools.product(range(7),repeat=dim)),dtype=np.int16); pts=pts[np.any(pts!=0,axis=1)]
    K=(pts@b)%7; bad=int(np.sum(~np.any((K==3)|(K==4),axis=1)))
    return {"dim":dim,"nonzero_codewords":int(len(pts)),"fail_count":bad,"hits_34":bad==0}
def eval_basis(basis,n,label,do_hit=False):
    Df,wf=D_mitm18(basis); Kp=7**(n-len(basis)); Wf=np.array([u1**int(w) for w in wf]); Z=float(Wf.sum()); Z2=float(np.sum((u1*u1)**wf)); E=float(np.sum(wf*Wf))/Z; m=Z/Kp
    Cfull=Z2/(Kp*Kp*m*m); target=E*math.log(1/u1); Rfull=-math.log(Cfull)-target
    R2=0.0; Rp=0.0; EC=[]
    for i in range(n):
        groups={}
        for dd,w in zip(Df,Wf):
            pref=tuple(int(x) for x in dd[:i]); arr=groups.get(pref)
            if arr is None: arr=np.zeros(7); groups[pref]=arr
            arr[int(dd[i])]+=w
        er=0.0; erp=0.0; ec=0.0
        for pref,mass in groups.items():
            mm=float(mass.sum()); q=mass/mm; C=float(np.sum(q*q)); prob=mm/Z
            er-=prob*math.log(C); ec+=prob*C
            # vectorized phi per group scalar via lookup
            erp+=prob*float(phi_arr(np.array([round(C,15)]))[0])
        R2+=er; Rp+=erp; EC.append(ec)
    out={"label":label,"n":n,"basis":[list(map(int,b)) for b in basis],"D_size":len(Df),"E":E,"m":m,"K_perp_size":Kp,"C_full":Cfull,"R_full":Rfull,"target":target,"R2":R2-target,"R_phi":Rp-target,"EC":EC}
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
K=[[1,1,2,4,6,4],[5,3,2,1,5,6]]; Ks=[[4,2,1,4,3,0],[4,3,1,1,0,2]]; L=[[1,2,3]]
n9best=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
bases=[("n9best+n9best",direct_sum_basis([n9best,n9best])),
       ("n6^3 KKK",direct_sum_basis([K,K,K])),("n6^3 K*K*K*",direct_sum_basis([Ks,Ks,Ks])),
       ("n6^3 KK*K*",direct_sum_basis([K,Ks,Ks])),
       ("n12(K*+K*)+K*",direct_sum_basis([Ks,Ks,Ks])),
       ("n15(K*+n9best)+line",direct_sum_basis([Ks,n9best,L])),
       ("n15(K6+n9best)+line",direct_sum_basis([K,n9best,L])),
       ("n9(K6+line)+n9(K*+line)",direct_sum_basis([direct_sum_basis([L,K]),direct_sum_basis([L,Ks])]))]
rows=[]; t0=time.time()
for lab,b in bases:
    r=eval_basis(b,18,lab,do_hit=True); rows.append(r); print(lab,"D",r["D_size"],"R2",r["R2"],"Rphi",r["R_phi"],"Rfull",r["R_full"],"hit",r["hitting"]["hits_34"],flush=True)
# permutations of n9best pair
base=direct_sum_basis([n9best,n9best]); rng=random.Random(20270401); seen=set(); perm_rows=[]
# structured interleavings
for typ in range(5):
    if typ==0: perm=list(range(18))
    elif typ==1: perm=[i//2+(i%2)*9 for i in range(18)] # interleave
    else: perm=list(range(18)); rng.shuffle(perm)
    B=np.array(base)[:,perm].tolist(); key=tuple(np.array(B).reshape(-1).tolist())
    if key in seen: continue
    seen.add(key); r=eval_basis(B,18,"perm%d"%typ,do_hit=False); perm_rows.append(r); rows.append(r)
for it in range(35):
    perm=list(range(18)); rng.shuffle(perm); B=np.array(base)[:,perm].tolist()
    key=tuple(np.array(B).reshape(-1).tolist())
    if key in seen: continue
    seen.add(key); r=eval_basis(B,18,"perm_r%d"%it); perm_rows.append(r); rows.append(r)
print("perms",len(perm_rows),"min R2",min(x["R2"] for x in perm_rows),"min Rphi",min(x["R_phi"] for x in perm_rows),"elapsed",round(time.time()-t0,1),flush=True)
# shears around n9best pair and n15+line
shears=[]; hits=0
for name,b0 in [("n9pair",base),("n15line",direct_sum_basis([Ks,n9best,L]))]:
    B0=np.array(b0,dtype=int)%7
    for it in range(120):
        B=B0.copy(); nops=rng.randint(1,3)
        for _ in range(nops):
            j=rng.randrange(18); k=rng.randrange(18)
            if j==k: continue
            typ=rng.random()
            if typ<.8:
                c=rng.randrange(1,7); B[:,j]=(B[:,j]+c*B[:,k])%7
            elif typ<.9: B[:,j]=(rng.choice([1,6])*B[:,j])%7
            else: B[:,[j,k]]=B[:,[k,j]]
        if np.linalg.matrix_rank(B.astype(float))<6: continue
        hb=hitting_basis(B.tolist(),18)
        if not hb["hits_34"]: continue
        hits+=1
        if len(shears)>=55: continue
        r=eval_basis(B.tolist(),18,"%s_shear%d"%(name,it)); r["source"]=name; shears.append(r); rows.append(r)
        if len(shears)%10==0: print("shears eval",len(shears),"hits",hits,"cur min R2",min(x["R2"] for x in rows),"cur min Rphi",min(x["R_phi"] for x in rows),"t",round(time.time()-t0,1),flush=True)
out={"rows":rows,"n_perms":len(perm_rows),"n_shears_eval":len(shears),"shear_hits":hits,"elapsed":time.time()-t0,
     "min_R2":min(rows,key=lambda r:r["R2"]),"min_Rphi":min(rows,key=lambda r:r["R_phi"]),
     "negative_R2":[r["label"] for r in rows if r["R2"]<=0],"negative_Rphi":[r["label"] for r in rows if r["R_phi"]<=0],
     "below_n9_R2":[r["label"] for r in rows if r["R2"]<0.006290758767103943],
     "note":"MITM D-trie numeric; direct sums+random permutations+shears; not exhaustive."}
with open(OUT/"hitting6d_n18.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
for r in sorted(rows,key=lambda r:r["R2"])[:8]: print("BEST R2",r["label"],r["R2"],r["R_phi"],r["D_size"])
for r in sorted(rows,key=lambda r:r["R_phi"])[:5]: print("BEST Rphi",r["label"],r["R_phi"],r["R2"])
print("MIN R2",out["min_R2"]["label"],out["min_R2"]["R2"],"MIN Rphi",out["min_Rphi"]["label"],out["min_Rphi"]["R_phi"],"neg",out["negative_R2"],out["negative_Rphi"],"below n9",out["below_n9_R2"])
