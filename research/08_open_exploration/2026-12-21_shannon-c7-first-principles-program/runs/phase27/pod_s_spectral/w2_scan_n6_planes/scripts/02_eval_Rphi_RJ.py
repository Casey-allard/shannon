#!/usr/bin/env python3
r"""Evaluate R_phi,R_J,R2,R_full for uniform K^perp of each hitting-plane orbit (n6,u1).
Uses fast sparse evaluator (neighbour enumeration <=729) with phi(C)."""
import itertools,json,math,sys,time
from pathlib import Path
import numpy as np
P=7; U1=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U1); LN=math.log(1/U1); C0=0.40488174868787347
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
# phi cache from phase16 sparse6 (pure entropy min)
import functools
@functools.lru_cache(maxsize=None)
def phi_round(Cr):
    C=min(1.0,max(1.0/7.0,float(Cr))); best=float('inf')
    for m in range(1,8):
        if abs(C-1.0/m)<1e-12: best=min(best,math.log(m))
        if m==1: continue
        for k in range(1,m):
            pp=k/m; var=C/m-1.0/(m*m)
            if var<-1e-14: continue
            var=max(0.0,var); d=math.sqrt(var/(pp*(1.0-pp))); b=1.0/m+(1.0-pp)*d; a=1.0/m-pp*d
            if a<-1e-12 or b<-1e-12: continue
            a=max(a,0.0); b=max(b,0.0); H=-(k*b*math.log(b) if b>0 else 0.0)
            if a>0: H-=((m-k)*a*math.log(a))
            best=min(best,H)
    return best
def phi(C): return phi_round(round(float(C),11))
# neighbor arrays
POW=np.array([7**5,7**4,7**3,7**2,7,1],dtype=int)
_D=np.array(list(itertools.product([-1,0,1],repeat=6)),dtype=int); NNZ=np.sum(_D!=0,axis=1); Wts=U1**NNZ
def support_from_rows(v1,v2):
    sup=[]
    # loop first3/last3 maybe simple
    for idx in range(7**6):
        ds=[(idx//POW[j])%7 for j in range(6)]
        if sum(v1[i]*ds[i] for i in range(6))%P==0 and sum(v2[i]*ds[i] for i in range(6))%P==0: sup.append(idx)
    return np.array(sup,dtype=int)
def eval_full(p,support,chunk=384):
    p=np.asarray(p,float); EC=np.zeros(6); Eneg=np.zeros(6); Ephi=np.zeros(6); Eadj=np.zeros(6); Cfull=0.0; totalw=0.0
    divs=[7**(6-i) for i in range(6)]; digs=[7**(5-i) for i in range(6)]
    for c0 in range(0,len(support),chunk):
        xs=support[c0:c0+chunk]; px=p[xs]
        xdig=((xs[:,None]//POW[None,:])%7)
        ydig=(xdig[:,None,:]+_D[None,:,:])%7; ys=ydig@POW
        for row in range(len(xs)):
            x=int(xs[row]); pr=float(px[row])
            if pr<=1e-15: continue
            yv=ys[row]; vals=p[yv]*Wts; mask=vals>1e-16
            if not np.any(mask): continue
            yvv=yv[mask]; w=vals[mask]; Z=float(w.sum()); q=w/Z; totalw+=pr*Z; Cfull+=pr*float(np.dot(q,q))
            dsx=[(x//POW[j])%7 for j in range(6)]
            for i in range(6):
                precode=yvv//divs[i]; digit=(yvv//digs[i])%7
                gm=np.bincount(precode,weights=q); nz=np.flatnonzero(gm>1e-16)
                if len(nz)==0: continue
                pos=np.searchsorted(nz,precode); sym=np.zeros((len(nz),7)); np.add.at(sym,(pos,digit),q)
                dist=sym/gm[nz,None]; C=np.sum(dist*dist,axis=1); mass=gm[nz]; ww=pr*mass
                phis=np.array([phi(c) for c in C])
                EC[i]+=float(np.sum(ww*C)); Eneg[i]+=float(np.sum(ww*(-np.log(C)))); Ephi[i]+=float(np.sum(ww*phis)); Eadj[i]+=float(np.sum(ww*(1.0-dist[:,dsx[i]])))
    target=float(np.sum(Eadj))*LN; Rfull=-math.log(Cfull)-target
    return {'EC':EC.tolist(),'Eneg':Eneg.tolist(),'Ephi':Ephi.tolist(),'Eadj':Eadj.tolist(),'C_full':Cfull,'target':target,'R_full':Rfull,'R_J':float(np.sum(-np.log(EC))-target),'R2':float(np.sum(Eneg)-target),'R_phi':float(np.sum(Ephi)-target),'sum_pW':totalw}
d=json.load(open(OUT/'01_plane_orbits.json')); out={'orbits':[]}
for k,rec in enumerate(d['orbits']):
    rows=rec['rep_rows']; v1=[r[0] for r in rows]; v2=[r[1] for r in rows]; sup=support_from_rows(v1,v2)
    p=np.zeros(7**6); p[sup]=1.0/len(sup)
    t=time.time(); r=eval_full(p,sup); r['rep_rows']=rows; r['support']=int(len(sup)); r['seconds']=round(time.time()-t,1)
    out['orbits'].append(r); print(k,rows,'supp',len(sup),'R_J',r['R_J'],'R2',r['R2'],'Rphi',r['R_phi'],'Rfull',r['R_full'],'sec',r['seconds'],flush=True)
    with open(OUT/'02_plane_RJR2Rphi.json','w') as f: json.dump(out,f,indent=2)
print('DONE',flush=True)
