#!/usr/bin/env python3
"""Phase-29: n12 D-trie evaluator; verify direct sums; search 4D hitting K<=F7^12
via random 4-forms cover and shears of n6/n9 codes; R2/Rphi."""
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
# all 3^12 difference vectors in {0,1,6} (6=-1)
_DIFF=None; _WT=None
def all_diffs(n=12):
    global _DIFF,_WT
    if _DIFF is not None: return _DIFF,_WT
    K=3**n; D=np.zeros((K,n),dtype=np.int16); t=np.arange(K)
    for i in range(n): D[:,i]=(t%3).astype(np.int16); t//=3
    D=np.where(D==2,6,D).astype(np.int16); _DIFF=D; _WT=np.sum((D==1)|(D==6),axis=1).astype(np.int16); return _DIFF,_WT
def hitting_basis(basis,n):
    b=np.array(basis,dtype=int)%7; dim=len(basis)
    pts=np.array(list(itertools.product(range(7),repeat=dim)),dtype=np.int16); pts=pts[np.any(pts!=0,axis=1)]
    K=(pts@b)%7
    bad=int(np.sum(~np.any((K==3)|(K==4),axis=1)))
    return {"dim":dim,"nonzero_codewords":len(pts),"fail_count":bad,"hits_34":bad==0}
def D_from_basis(basis,n=12):
    B=np.array(basis,dtype=int)%7; D,wt=all_diffs(n)
    Z=(D[:,:n]@B.T)%7
    mask=np.all(Z==0,axis=1)
    Df=D[mask]; wf=wt[mask]
    return Df,wf
def eval_basis(basis,n,label=""):
    Df,wf=D_from_basis(basis,n); weights=np.array([u1**int(w) for w in wf])
    Z=float(weights.sum()); Z2=float(np.sum((u1*u1)**wf)); E=float(np.sum(wf*weights))/Z; Kp=7**(n-len(basis)); m=Z/Kp
    Cfull=Z2/(Kp*Kp*m*m); target=E*math.log(1/u1); Rfull=-math.log(Cfull)-target
    # prefix trie DP
    ER2=0.0; ERp=0.0; EC=[]
    for i in range(n):
        groups={}
        for d,w in zip(Df,weights):
            pref=tuple(int(x) for x in d[:i]); arr=groups.get(pref)
            if arr is None: arr=np.zeros(7); groups[pref]=arr
            arr[int(d[i])]+=w
        er=0.0; erp=0.0; ec=0.0
        for pref,mass in groups.items():
            mm=float(mass.sum()); q=mass/mm; C=float(np.sum(q*q)); prob=mm/Z
            er-=prob*math.log(C); erp+=prob*phi(round(C,15)); ec+=prob*C
        ER2+=er; ERp+=erp; EC.append(ec)
    return {"label":label,"n":n,"basis":[list(map(int,b)) for b in basis],"D_size":len(Df),"E":E,"m":m,"K_perp_size":Kp,
            "C_full":Cfull,"R_full":Rfull,"R2":ER2-target,"R_phi":ERp-target,"EC":EC,"target":target}
def basis_from_forms(forms):
    M=np.array(forms,dtype=int)%7
    return [list(M[:,j]%7) for j in range(4)]
# bases
K=[[1,1,2,4,6,4],[5,3,2,1,5,6]]; Ks=[[4,2,1,4,3,0],[4,3,1,1,0,2]]
def block(*bs):
    n=sum(len(b[0]) for b in bs); out=[]
    off=0
    for b in bs:
        for row in b:
            out.append(list(row)+[]) if False else None
    # build rows concatenated
    out=[]
    for i in range(sum(len(b) for b in bs)):
        row=[]
        off=0
        for b in bs:
            for r in b: pass
        break
    # simple: assume each block basis same dim? build rows: for each block, each row padded
    rows=[]
    totald=sum(len(b) for b in bs)
    for b in bs:
        d=len(b); l=len(b[0])
        for i in range(d):
            rows.append([0]*(totald-len(b)) if False else None)
    # easier explicit concatenate coordinate blocks for dims
    # here blocks are groups of coordinates; generate rows for each block parameter
    rows=[]
    param_idx=0
    for b in bs:
        for r in b:
            row=[0]*n
            # place r in coordinate segment offset
            # need offsets; compute below separately
            rows.append(row)
    return None
# construct block direct sum with coordinate segment offsets
def direct_sum_basis(bs):
    n=sum(len(b[0]) for b in bs); rows=[]
    # basis rows: each block's parameter row embedded in its coordinate segment
    for b in bs:
        l=len(b[0])
        for r in b:
            # need segment offset: recompute cumulative
            off=0
            for prev in bs:
                if prev is b: break
                off+=len(prev[0])
            row=[0]*n; row[off:off+l]=list(r); rows.append(row)
    return rows
# fix identity comparison issue: build offsets explicitly
def direct_sum_basis2(bs):
    n=sum(len(b[0]) for b in bs); rows=[]; off=0
    for b in bs:
        l=len(b[0])
        for r in b:
            row=[0]*n; row[off:off+l]=list(r); rows.append(row)
        off+=l
    return rows
rows_out=[]
for lab,bs in [("K6+K6",[K,K]),("K*+K*",[Ks,Ks]),("K6+K*",[K,Ks]),("K6+line+line",[K,[[1,2,3]],[[1,2,3]]]),("K*+line+line",[Ks,[[1,2,3]],[[1,2,3]]])]:
    b=direct_sum_basis2(bs); r=eval_basis(b,12,lab); r["hitting"]=hitting_basis(b,12); rows_out.append(r)
    print(lab,"D",r["D_size"],"R2",r["R2"],"Rphi",r["R_phi"],"Rfull",r["R_full"],"hit",r["hitting"]["hits_34"])
# n9 best shear rows (3x9) + line, verify hitting and direct sum eval
n9rows=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
r9=hitting_basis(n9rows,9); print("n9 shear hitting",r9)
b=direct_sum_basis2([n9rows,[[1,2,3]]]); r=eval_basis(b,12,"n9best+line"); r["hitting"]=hitting_basis(b,12); rows_out.append(r)
print("n9best+line D",r["D_size"],"R2",r["R2"],"Rphi",r["R_phi"],"hit",r["hitting"]["hits_34"])
# random 4D covering forms search
pts=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int16); pts=pts[np.any(pts!=0,axis=1)]; npts=len(pts)
forms=pts.copy(); nforms=len(forms)
vals=(pts@forms.T)%7
cov=(vals==3)|(vals==4)
# bitsets as ints from packed bytes
masks=[]
for j in range(nforms):
    masks.append(int.from_bytes(np.packbits(cov[:,j]).tobytes(),'little'))
full=(1<<npts)-1
rng=random.Random(20270101); found=[]; t0=time.time(); trials=0
for trial in range(60):
    trials+=1; unc=full; chosen=[]
    for step in range(12):
        best=None; bestscore=-1
        # sample candidates random subset plus all if small
        cand=list(range(nforms)); rng.shuffle(cand)
        for fi in cand[:300]:
            if fi in chosen: continue
            sc=(masks[fi]&unc).bit_count()
            if sc>bestscore:
                bestscore=sc; best=fi
        if best is None: break
        chosen.append(best); unc &= ~masks[best]
        if unc==0: break
    if unc!=0: continue
    fs=[list(map(int,forms[i])) for i in chosen]
    b=basis_from_forms(fs)
    # rank/hitting check
    if np.linalg.matrix_rank(np.array(fs,dtype=float))<4: continue
    if not hitting_basis(b,12)["hits_34"]: continue
    key=tuple(np.array(b,dtype=int).reshape(-1).tolist())
    # dedupe by K basis row space: use RREF basis
    B=np.array(b,dtype=int)%7; M=B.copy(); # rows are 4 basis vectors length12
    # row reduce to canonical
    r=0; piv=[]
    for c in range(12):
        pr=next((ii for ii in range(r,4) if M[ii,c]%7!=0),None)
        if pr is None: continue
        M[[r,pr]]=M[[pr,r]]; inv=pow(int(M[r,c]),-1,7); M[r]=(M[r]*inv)%7
        for ii in range(4):
            if ii!=r and M[ii,c]%7: M[ii]=(M[ii]-M[ii,c]*M[r])%7
        piv.append(c); r+=1
        if r==4: break
    key=tuple(M.reshape(-1).tolist())
    if any(k==key for k,_ in found): continue
    r=eval_basis(b,12,"rand4d_%d"%len(found)); r["hitting"]=hitting_basis(b,12); r["forms"]=fs; found.append((key,r)); rows_out.append(r)
    print("4D hit",len(found),"trial",trial,"D",r["D_size"],"R2",r["R2"],"Rphi",r["R_phi"],"Rfull",r["R_full"])
    if len(found)>=14: break
print("found",len(found),"trials",trials,"elapsed",time.time()-t0)
out={"rows":rows_out,"n_found":len(found),"trials":trials,"elapsed":time.time()-t0,
     "min_R2":min(rows_out,key=lambda r:r["R2"]),"min_Rphi":min(rows_out,key=lambda r:r["R_phi"]),
     "negative_R2":[r["label"] for r in rows_out if r["R2"]<=0],"negative_Rphi":[r["label"] for r in rows_out if r["R_phi"]<=0],
     "note":"D-trie numeric; direct sums + random 4-form covering search; not exhaustive; shear/twist additional not yet."}
with open(OUT/"hitting4d_n12.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print("MIN R2",out["min_R2"]["label"],out["min_R2"]["R2"],"MIN Rphi",out["min_Rphi"]["label"],out["min_Rphi"]["R_phi"],"neg",out["negative_R2"],out["negative_Rphi"])
