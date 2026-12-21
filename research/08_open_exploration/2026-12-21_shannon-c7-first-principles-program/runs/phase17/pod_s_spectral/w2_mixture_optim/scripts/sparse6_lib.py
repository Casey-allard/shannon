#!/usr/bin/env python3
"""Exact sequential R_phi/R2 at u1 for sparse p on Z7^6 by enumerating each x's
strong-product neighborhood (<=3^6=729 y with W_xy>0)."""
import itertools, math, functools
import numpy as np
U1=1.0/(2.0*math.cos(math.pi/7.0)); TH=7.0/(1.0+2.0*U1)
P=7
# deltas and count nonzero
_delta=list(itertools.product([-1,0,1],repeat=6))
D=np.array(_delta,dtype=int); NNZ=np.sum(D!=0,axis=1)
Wts=U1**NNZ
# positions powers for adding delta to index base7; compute digits of x and new index
POW=np.array([7**5,7**4,7**3,7**2,7,1],dtype=int)
# neighbor index offset for each delta: sum d_j*pow_j (can be negative); mod handled via digit wrap
OFF=D@POW
@functools.lru_cache(maxsize=None)
def phi_round(Cr): return _phi(Cr)
def _phi(C):
    C=min(1.0,max(1.0/7.0,float(C))); best=float('inf')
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
def phi(C): return phi_round(round(float(C),12))
def digits6(x): return [(x//POW[j])%7 for j in range(6)]
def neighbors(x):
    """return y indices array for deltas; indices mod7."""
    ds=digits6(x); ys=[]
    for dd in D:
        yy=[(ds[j]+int(dd[j]))%7 for j in range(6)]
        ys.append(sum(yy[j]*int(POW[j]) for j in range(6)))
    return np.array(ys,dtype=int)
def sequential6_sparse(p, support=None, verbose=False):
    p=np.asarray(p,dtype=float)
    if support is None: support=np.flatnonzero(p>1e-14)
    support=np.asarray(support,dtype=int)
    Ephi=[0.0]*6; Eneg=[0.0]*6; EH=[0.0]*6; Eadj=[0.0]*6; Ediag=[0.0]*6; EC=[0.0]*6; Cmin=[9.0]*6; Cmax=[0.0]*6; total_w=0.0; masscheck=0.0
    pow_div=[7**(6-i) for i in range(7)]
    for x in support:
        px=float(p[x])
        if px<=1e-15: continue
        ys=neighbors(int(x)); vals=p[ys]*Wts
        mask=vals>1e-16
        if not np.any(mask): continue
        yv=ys[mask]; w=vals[mask]; Z=float(w.sum()); q=w/Z
        total_w+=px*Z
        dsx=digits6(int(x))
        for i in range(6):
            div=7**(6-i)       # prefix length i grouping: prefix = y // div
            precode=yv//div
            # digit at level i: (y // 7^{5-i}) %7
            digit=(yv//(7**(5-i)))%7
            gm=np.bincount(precode,weights=q)
            # symbol mass by (prefix,digit)
            keys=precode*7+digit
            sm=np.bincount(keys,weights=q)
            # recover per-prefix symbol masses: iterate nonzero prefixes
            nzpref=np.flatnonzero(gm>1e-16)
            if len(nzpref)==0: continue
            # build conditional for each prefix present; use np.add.at into array len(nzpref)*7
            # map prefix -> position via searchsorted
            pos=np.searchsorted(nzpref,precode)
            symarr=np.zeros((len(nzpref),7)); np.add.at(symarr,(pos,digit),q)
            dist=symarr/gm[nzpref,None]
            C=np.sum(dist*dist,axis=1)
            m=gm[nzpref]
            Hq=-np.sum(np.where(dist>0,dist*np.log(np.where(dist>0,dist,1.0)),0.0),axis=1)
            phis=np.array([phi(c) for c in C])
            ww=px*m
            Ephi[i]+=float(np.sum(ww*phis)); Eneg[i]+=float(np.sum(ww*(-np.log(C))))
            EH[i]+=float(np.sum(ww*Hq)); EC[i]+=float(np.sum(ww*C))
            diag=dist[:,dsx[i]]
            Ediag[i]+=float(np.sum(ww*diag)); Eadj[i]+=float(np.sum(ww*(1.0-diag)))
            Cmin[i]=min(Cmin[i],float(C.min())); Cmax[i]=max(Cmax[i],float(C.max()))
    rows=[dict(i=i,E_H=EH[i],E_C=EC[i],E_phi=Ephi[i],E_neglnC=Eneg[i],E_diag=Ediag[i],E_adj=Eadj[i],C_min=Cmin[i],C_max=Cmax[i]) for i in range(6)]
    target=sum(Eadj)*math.log(1.0/U1); Ephisum=sum(Ephi); Enegsum=sum(Eneg)
    return {'rows':rows,'target':target,'Ephi':Ephisum,'Eneg':Enegsum,'EH':sum(EH),'Rphi':Ephisum-target,'R2':Enegsum-target,'c':(Ephisum-target)/6,'c2':(Enegsum-target)/6,'m':total_w,'support_size':len(support)}
