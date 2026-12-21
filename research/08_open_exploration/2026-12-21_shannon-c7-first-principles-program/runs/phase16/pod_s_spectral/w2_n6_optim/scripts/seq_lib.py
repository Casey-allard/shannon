#!/usr/bin/env python3
"""Sequential conditional rows for n=3 (and helpers) at s=u1."""
import math, functools
import numpy as np
U1=1.0/(2.0*math.cos(math.pi/7.0)); TH=7.0/(1.0+2.0*U1)
def entropy(d):
    d=np.asarray(d,dtype=float); nz=d[d>1e-300]
    return float(-np.sum(nz*np.log(nz))) if len(nz) else 0.0
@functools.lru_cache(maxsize=None)
def _phi_round(Cr):
    C=min(1.0,max(1.0/7.0,Cr)); best=float('inf')
    for m in range(1,8):
        if abs(C-1.0/m)<1e-12: best=min(best,math.log(m))
        if m==1: continue
        for k in range(1,m):
            p=k/m; var=C/m-1.0/(m*m)
            if var<-1e-14: continue
            var=max(0.0,var); d=math.sqrt(var/(p*(1.0-p)))
            b=1.0/m+(1.0-p)*d; a=1.0/m-p*d
            if a<-1e-12 or b<-1e-12: continue
            a=max(a,0.0); b=max(b,0.0)
            H=-(k*b*math.log(b) if b>0 else 0.0)
            if a>0: H-=((m-k)*a*math.log(a))
            best=min(best,H)
    return best
def phi7(C):
    C=min(1.0,max(1.0/7.0,float(C)))
    return _phi_round(round(C,12))
def W3():
    M=np.zeros((7,7))
    for i in range(7): M[i,i]=1.0; M[i,(i+1)%7]=U1; M[i,(i-1)%7]=U1
    return np.kron(np.kron(M,M),M)
_W3=None
def sequential3(p):
    global _W3
    if _W3 is None: _W3=W3()
    W=_W3; p=np.asarray(p,dtype=float); m=float(p@(W@p))
    Qmat=(p[:,None]*p[None,:]*W)/m
    rows=[]
    for i in range(3):
        pref_count=7**i; seg_len=7**(3-i); future_len=7**(3-i-1)
        eH=eC=ephi=eneg=ediag=eadj=0.0; Cmin=9.0; Cmax=0.0
        for xi in range(343):
            px=p[xi]
            if px<=1e-15: continue
            row=Qmat[xi,:]
            xd=[xi//49,(xi//7)%7,xi%7]
            for pref in range(pref_count):
                sl=row[pref*seg_len:(pref+1)*seg_len]
                Ppref=float(np.sum(sl))
                if Ppref<=1e-15: continue
                mass=sl.reshape(7,future_len).sum(axis=1); dist=mass/Ppref
                Hq=entropy(dist); C=float(np.sum(dist*dist))
                w=Ppref; eH+=w*Hq; eC+=w*C; ephi+=w*phi7(C); eneg+=w*(-math.log(C))
                diag=float(dist[xd[i]]); ediag+=w*diag; eadj+=w*(1.0-diag)
                Cmin=min(Cmin,C); Cmax=max(Cmax,C)
        rows.append(dict(i=i,E_H=eH,E_C=eC,E_phi=ephi,E_neglnC=eneg,E_diag=ediag,E_adj=eadj,C_min=Cmin,C_max=Cmax))
    target=sum(r['E_adj'] for r in rows)*math.log(1.0/U1)
    return dict(rows=rows,m=m,target=target,Ephi=sum(r['E_phi'] for r in rows),Eneg=sum(r['E_neglnC'] for r in rows),EH=sum(r['E_H'] for r in rows))
def summarize(p):
    r=sequential3(p); r['Rphi']=r['Ephi']-r['target']; r['R2']=r['Eneg']-r['target']; r['c']=r['Rphi']/3; r['c2']=r['R2']/3; return r
