#!/usr/bin/env python3
"""Phase59 w2: COMPLETE independent full Base1 n21 F7^6 shear scan (58825 canonical, 117649 full via s~-s).
Checkpoint/resume; exact optimized numpy prefix DP."""
import os
os.environ.setdefault('OMP_NUM_THREADS','1'); os.environ.setdefault('OPENBLAS_NUM_THREADS','1'); os.environ.setdefault('MKL_NUM_THREADS','1')
import sys,json,math,time,itertools,multiprocessing as mp
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
u=1/(2*math.cos(math.pi/7)); ln1u=math.log(1/u)
K9=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]
K18=[list(r)+[0]*9 for r in K9]+[[0]*9+list(r) for r in K9]
L=[1,2,3]; V=[1,1,6]; w=[5,5,2]
_G=None; _WG=None; _cache={}
def init_worker():
    global _G,_WG,_cache
    D9=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int16)
    W9=np.array([u**int(np.sum(r!=0)) for r in D9])
    syn=(D9.astype(np.int32)@np.array(K9).T)%7
    code=syn[:,0]*49+syn[:,1]*7+syn[:,2]
    idx=np.argsort(code,kind='stable'); ss=code[idx]; bounds=np.searchsorted(ss,np.arange(345))
    _G=[D9[idx[bounds[a]:bounds[a+1]]] for a in range(343)]
    _WG=[W9[idx[bounds[a]:bounds[a+1]]] for a in range(343)]
    _cache={}
def build(s):
    sa=s[0]*49+s[1]*7+s[2]; sb=s[3]*49+s[4]*7+s[5]
    neg=tuple((-x)%7 for x in s); san=neg[0]*49+neg[1]*7+neg[2]; sbn=neg[3]*49+neg[4]*7+neg[5]
    parts=[]; zeros=np.zeros((1,3),dtype=np.int16); vv=np.array([V],dtype=np.int16); mvv=np.array([[-x%7 for x in V]],dtype=np.int16)
    for aa,bb,last,mul in [(0,0,zeros,1.0),(san,sbn,vv,u**3),(sa,sb,mvv,u**3)]:
        A=_G[aa]; B=_G[bb]; WA=_WG[aa]; WB=_WG[bb]; na=len(A); nb=len(B)
        d18=np.hstack([np.repeat(A,nb,axis=0),np.tile(B,(na,1))])
        dl=np.tile(last,(na*nb,1)); Wt=np.repeat(WA,nb)*np.tile(WB,na)*mul
        parts.append((np.hstack([d18,dl]),Wt))
    return np.vstack([x[0] for x in parts]),np.concatenate([x[1] for x in parts])
def phc(c):
    key=round(float(c),12); z=_cache.get(key)
    if z is None:
        C=float(c)
        if C<=1/7+1e-14: z=math.log(7)
        elif C>=1-1e-14: z=0.0
        else:
            best=float('inf')
            for m in range(2,8):
                if m*C<1-1e-12: continue
                for k in range(1,m):
                    d2=(m*C-1)/(k*(m-k))
                    if d2<-1e-12: continue
                    d=math.sqrt(max(0,d2)); a=(1-k*d)/m; b=a+d
                    if a<-1e-12 or b>1+1e-12: continue
                    a=max(a,0); b=min(b,1); H=0
                    if b>0: H-=k*b*math.log(b)
                    if a>0: H-=(m-k)*a*math.log(a)
                    if H<best: best=H
            z=best
        _cache[key]=z
    return z
def stats(D,W,n):
    ww=np.asarray(W,float); z=float(ww.sum()); q=ww/z
    code=np.zeros(len(q),dtype=np.int64); EC=[]; Eneg=[]; Ephi=[]
    for i in range(n):
        digit=D[:,i].astype(np.int64); pair=code*7+digit
        upair,invpair=np.unique(pair,return_inverse=True)
        masspair=np.bincount(invpair,weights=q)
        ucode=upair//7; upref,invp=np.unique(ucode,return_inverse=True)
        mass=np.bincount(invp,weights=masspair)
        sum2=np.bincount(invp,weights=masspair*masspair,minlength=len(upref))
        Csum=np.clip(sum2/(mass*mass),1/7,1.0)
        uc,ic=np.unique(Csum,return_inverse=True)
        pv=np.array([phc(float(c)) for c in uc]); phs=pv[ic]
        Ephi.append(float(np.sum(mass*phs))); Eneg.append(float(np.sum(mass*(-np.log(Csum))))); EC.append(float(np.sum(mass*Csum)))
        code=pair
    Ea=float(np.sum(q*np.sum(D!=0,axis=1))); target=Ea*ln1u; Cfull=float(np.sum(q*q)); EC=np.array(EC)
    return dict(Z=z,Ea=Ea,target=target,C_full=Cfull,R_J=float(-np.sum(np.log(EC))-target),R2=float(np.sum(Eneg)-target),R_phi=float(np.sum(Ephi)-target),R_full=float(-math.log(Cfull)-target))
def canon(s):
    n=tuple((-x)%7 for x in s)
    if s==(0,0,0,0,0,0): return True
    if s==n: return False
    return s<n
def worker(chunk):
    out=[]
    for s in chunk:
        D,W=build(s); r=stats(D,W,21)
        out.append([int(s[0]),int(s[1]),int(s[2]),int(s[3]),int(s[4]),int(s[5]),int(len(D)),float(r['R2']),float(r['R_phi']),float(r['R_J']),float(r['R_full'])])
    return out
def main():
    t0=time.time()
    allcanon=[s for s in itertools.product(range(7),repeat=6) if canon(s)]
    print("canonical",len(allcanon),"time",round(time.time()-t0,2),flush=True)
    ckpt=OUT/"checkpoint_rows.json"
    rows=[]; done=set()
    if ckpt.exists():
        try:
            old=json.loads(ckpt.read_text()); rows=old.get("rows",[]); done={tuple(r[:6]) for r in rows}; print("resume rows",len(rows),flush=True)
        except Exception as e: print("checkpoint load failed",e,flush=True); rows=[]; done=set()
    chunks=[allcanon[i:i+250] for i in range(0,len(allcanon),250)]
    pending=[c for c in chunks if not all(tuple(s) in done for s in c)]
    print("chunks total",len(chunks),"pending",len(pending),flush=True)
    ncpu=8; ts=time.time(); processed=0
    with mp.Pool(ncpu,initializer=init_worker) as pool:
        for ci,res in enumerate(pool.imap_unordered(worker,pending)):
            rows.extend(res); processed+=len(res)
            if (ci+1)%4==0 or ci==len(pending)-1:
                rows.sort(key=lambda x:x[:6]); ckpt.write_text(json.dumps({"rows":rows}))
                rp=[r[8] for r in rows]; print("progress chunks",ci+1,"/",len(pending),"rows",len(rows),"time",round(time.time()-ts,1),"bestRphi",min(rp),"bestR2",min(r[7] for r in rows),flush=True)
    rows.sort(key=lambda x:x[:6]); arr=np.array(rows,float); d=arr[:,6]; rp=arr[:,8]; r2v=arr[:,7]
    s0=next(r for r in rows if r[:6]==[0,0,0,0,0,0])
    best=[r for r in rows if r[8]==rp.min()][0]; best2=[r for r in rows if r[7]==r2v.min()][0]
    bins=[0.85,0.9,1.0,1.1,1.2,1.3,1.5,2.0,3.0,10.0]; hist,_=np.histogram(rp,bins=bins)
    out={"construction":"Base1 K18=n9C1^2 D1681; K21 rows=(K18_i|s_i w)i1..6 +(0^18|L), w=(5,5,2); s in F7^6 (117649); s~-s symmetry ->58825 canonical; D21 via K9 cube9 syndrome groups","K9":K9,"K18":K18,"w":w,"L":L,"canonical_count":len(rows),"full_shears":117649,"rows_columns":["s0","s1","s2","s3","s4","s5","D","R2","R_phi","R_J","R_full"],"baseline_s0":{"s":[0,0,0,0,0,0],"D":s0[6],"R2":s0[7],"R_phi":s0[8],"R_J":s0[9],"R_full":s0[10]},"D_min":int(d.min()),"D_max":int(d.max()),"D_distinct":int(len(set(d.tolist()))),"Rphi_min":float(rp.min()),"Rphi_max":float(rp.max()),"R2_min":float(r2v.min()),"R2_max":float(r2v.max()),"best_Rphi":{"row":best},"best_R2":{"row":best2},"below_n18_record_count":int((rp<0.859365582298).sum()),"below_n9_count":int((rp<0.429682791149).sum()),"Rphi_le0_count":int((rp<=0).sum()),"R2_le0_count":int((r2v<=0).sum()),"hist_bins":bins,"hist_counts":hist.tolist(),"scan_seconds":round(time.time()-ts,2),"total_seconds":round(time.time()-t0,2),"rows":rows}
    (OUT/"01_full_base1_scan.json").write_text(json.dumps(out))
    print("FINAL rows",len(rows),"wall",out["total_seconds"],"D",out["D_min"],out["D_max"],"Rphi",out["Rphi_min"],out["Rphi_max"],"R2",out["R2_min"],out["R2_max"],"bestRphi",best,"below_n18",out["below_n18_record_count"],"below_n9",out["below_n9_count"],"Rphi_le0",out["Rphi_le0_count"],"base0",out["baseline_s0"],flush=True)
if __name__=='__main__': main()
