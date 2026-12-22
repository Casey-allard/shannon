#!/usr/bin/env python3
"""Phase-59: independent verification of Phase53 n21 baseline/symmetry samples;
audit completeness availability; no full117649 scan possible here."""
import json,math,itertools,random,time
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
RUNS=HERE.parents[4]; P53=RUNS/"phase53/pod_e_entropy/members/c7-e-w1/outputs/n21_shear_scan.json"
u1=1/(2*math.cos(math.pi/7)); LN=math.log(1/u1)
_CG=np.linspace(1/7,1,10001); _best=np.full_like(_CG,np.inf)
for _m in range(2,8):
    _V=_CG-1/_m; _ok=_V>=-1e-14
    for _k in range(1,_m):
        _db=np.sqrt(np.maximum(0,_V)*(_m-_k)/(_k*_m)); _da=np.sqrt(np.maximum(0,_V)*_k/((_m-_k)*_m)); _b=1/_m+_db; _a=1/_m-_da
        _good=_ok&(_a>=-1e-9); _a=np.clip(_a,1e-300,None); _b=np.clip(_b,1e-300,None); _best=np.minimum(_best,np.where(_good,-_k*_b*np.log(_b)-(_m-_k)*_a*np.log(_a),np.inf))
_PHIG=np.where(_CG>=1,0.0,np.where(_CG<=1/7+1e-15,math.log(7),_best))
def phi_arr(C): return np.interp(C,_CG,_PHIG,left=math.log(7),right=0.0)
def enumd(k):
    T=np.array(list(itertools.product((0,1,6),repeat=k)),dtype=np.int16); w=np.sum((T==1)|(T==6),axis=1).astype(np.int16); return T,w
L10,wl=enumd(10); R11,wr=enumd(11)
def D_mitm(K):
    K=np.array(K,dtype=int)%7; sL=(L10@K[:,:10].T)%7; sR=(R11@K[:,10:].T)%7; idx={}
    for j in range(len(R11)):
        key=tuple(int(x) for x in ((-sR[j])%7)); idx.setdefault(key,[]).append(j)
    outD=[]; outw=[]
    for i in range(len(L10)):
        key=tuple(int(x) for x in sL[i])
        for j in idx.get(key,[]): outD.append(np.concatenate([L10[i],R11[j]])); outw.append(int(wl[i]+wr[j]))
    return np.array(outD,dtype=np.int16),np.array(outw,dtype=np.int16)
def evalK(K,label):
    Df,wf=D_mitm(K); n=21; Kp=7**(21-len(K)); Wf=np.array([u1**int(w) for w in wf]); Z=float(Wf.sum()); Z2=float(np.sum((u1*u1)**wf)); E=float(np.sum(wf*Wf))/Z; Cfull=Z2/(Z*Z); target=E*LN; R2=0; Rp=0; EC=[]
    for i in range(n):
        groups={}
        for dd,w in zip(Df,Wf):
            pref=tuple(int(x) for x in dd[:i]); arr=groups.get(pref)
            if arr is None: arr=np.zeros(7); groups[pref]=arr
            arr[int(dd[i])]+=w
        er=0; erp=0; ec=0
        for pref,mass in groups.items():
            mm=float(mass.sum()); q=mass/mm; C=float(np.sum(q*q)); p=mm/Z; er-=p*math.log(C); erp+=p*float(phi_arr(np.array([round(C,15)]))[0]); ec+=p*C
        R2+=er; Rp+=erp; EC.append(ec)
    return {"label":label,"D":len(Df),"E":E,"C_full":Cfull,"target":target,"R2":R2-target,"R_phi":Rp-target,"R_J":sum(-math.log(x) for x in EC)-target,"R_full":-math.log(Cfull)-target}
C1=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]
def ds(bs):
    n=sum(len(b[0]) for b in bs); rows=[]; off=0
    for b in bs:
        l=len(b[0])
        for r in b:
            row=[0]*n; row[off:off+l]=list(r); rows.append(row)
        off+=l
    return rows
K18=np.array(ds([C1,C1]),dtype=int)%7; w=np.array([5,5,2],dtype=int); L=np.array([1,2,3],dtype=int)
def build(s):
    s=np.array(s,dtype=int)%7; K=np.zeros((7,21),dtype=int); K[:6,:18]=K18; K[:6,18:]=(np.outer(s,w))%7; K[6,18:]=L; return K%7
p53=json.load(open(P53)); t0=time.time(); checks=[]
# s0 and two symmetry pairs
samples=[[0,0,0,0,0,0],[0,0,0,0,0,1],[0,0,0,0,0,6],[1,2,3,4,5,6],[6,5,4,3,2,1]]
for s in samples:
    r=evalK(build(s),"s"+str(s)); r["s"]=s; checks.append(r); print(r["label"],"D",r["D"],"R2",r["R2"],"Rphi",r["R_phi"],"t",round(time.time()-t0,1),flush=True)
ref={tuple(x["s"]):x for x in p53["symmetry_samples"]}
# compare
comp=[]
for r in checks:
    s=r["s"]
    if s==[0,0,0,0,0,0]: comp.append({"s":s,"ours":r,"ref":p53["K21_s0_product_trie21"],"match":abs(r["R_phi"]-p53["K21_s0_product_trie21"]["R_phi"])<1e-4})
    else:
        # match absolute s or -s in ref
        def neg(t): return [(-x)%7 for x in t]
        key=None
        for rr in p53["symmetry_samples"]:
            if rr["s"]==s or rr["s"]==neg(s): key=rr; break
        comp.append({"s":s,"ours":r,"ref":key,"match":key is not None and abs(r["R_phi"]-key["Rphi_s"])<1e-4})
out={"phase53_partial":{"status":p53["status"],"rows_returned":p53["partial_scan"]["rows_returned_before_kill"],"canonical_count":58825,"coverage":p53["partial_scan"]["coverage_canonical"]},
     "full_outputs_present_in_w1_w2":False,
     "checks":checks,"comparisons":comp,
     "max_abs_diff_vs_ref":max(abs(c["ours"]["R_phi"]-c["ref"]["Rphi_s"]) for c in comp if c["ref"] is not None),
     "all_match":all(c["match"] for c in comp),
     "elapsed":time.time()-t0,"note":"Independent recompute MITM n21 of s0+4 symmetry samples; full58825/117649 outputs not present in Phase59 w1/w2 dirs at audit time; cannot verify full coverage/hashes/minima."}
with open(OUT/"audit_n21.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print("allmatch",out["all_match"],"maxdiff",out["max_abs_diff_vs_ref"])
