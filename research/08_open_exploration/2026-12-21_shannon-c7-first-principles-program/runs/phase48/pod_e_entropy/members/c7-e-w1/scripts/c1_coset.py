#!/usr/bin/env python3
"""Exact H-periodic 343-coset evaluator for C1 n9 Rphi-best plane (derived from Phase31 quotient_trie).
p_q(x)=q(Kx)/|H|, q in Delta_343 (K: F7^9 -> F7^3). D9={0,+-1}^9; weights W=u^wt;
for x in coset t, conditional offsets weights q(t+Kd) W_d/Z, Z=Wsum_s constant=2.4159773526 (verified).
R2/Rphi/RJ/Rfull/H-L computed by exact trie DP per active t averaged with q[t]."""
import itertools, math, time, sys, os
import numpy as np
from collections import Counter
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from phi_collision import phi
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln1u=math.log(1/u)
K=np.array([[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
by_s=[[] for _ in range(343)]; Wsum=np.zeros(343); cnt=np.zeros(343,dtype=int); D0=[]
for off in itertools.product((0,1,-1),repeat=9):
    vec=np.array(off,dtype=np.int64)%7; s=(K@vec)%7; code=int(s[0]*49+s[1]*7+s[2]); wt=sum(1 for x in off if x!=0); w=u**wt
    by_s[code].append((off,float(w))); Wsum[code]+=w; cnt[code]+=1
    if code==0: D0.append((off,float(w)))
Z0=float(Wsum.mean())
def shift_q(q,t):
    # qt[s]=q[t+s] mod7 coordinatewise
    t0=t//49; t1=(t//7)%7; t2=t%7
    qt=np.zeros(343)
    for s in range(343):
        s0=s//49; s1=(s//7)%7; s2=s%7
        qt[((t0+s0)%7)*49+((t1+s1)%7)*7+((t2+s2)%7)]=q[s]
    return qt
def eval_cond(qt):
    Z=float((qt*Wsum).sum()); items=[]
    for s,val in enumerate(qt):
        if val>1e-18:
            for off,w in by_s[s]: items.append((off,w*float(val)))
    n=9; EC=np.zeros(n); EL=np.zeros(n); EH=np.zeros(n); EP=np.zeros(n)
    def rec(its,depth,den):
        groups={}
        for d,w in its:
            z=d[depth]; groups[z]=groups.get(z,0.0)+w
        mass=den/Z; qz={z:v/den for z,v in groups.items()}
        C=sum(v*v for v in qz.values()); H=-sum(v*math.log(v) for v in qz.values() if v>0); ph=phi(C)
        EC[depth]+=mass*C; EL[depth]+=mass*(-math.log(C)); EH[depth]+=mass*H; EP[depth]+=mass*ph
        if depth==n-1:return
        for z,v in groups.items():
            rec([(d,w) for d,w in its if d[depth]==z],depth+1,v)
    rec(items,0,Z)
    Ea=sum(w*sum(1 for x in d if x!=0) for d,w in items)/Z
    target=Ea*ln1u; Cfull=sum((w/Z)**2 for d,w in items)
    return dict(Z=float(Z),Ea=float(Ea),target=float(target),C_full=float(Cfull),EC=EC.tolist(),EL=EL.tolist(),EH=EH.tolist(),Ephi=EP.tolist(),
                R_J=float(np.sum(-np.log(EC))-target),R2=float(EL.sum()-target),R_phi=float(EP.sum()-target),R_full=float(-math.log(Cfull)-target),HminusL=float(EH.sum()-target))
def eval_q(q):
    q=np.asarray(q,float); t0=time.time()
    active=[t for t in range(343) if q[t]>1e-16]
    ECg=np.zeros(9); ELg=np.zeros(9); EHg=np.zeros(9); EPg=np.zeros(9); targetg=0.0; Cfg=0.0; Eag=0.0
    for t in active:
        r=eval_cond(shift_q(q,t)); w=float(q[t])
        ECg+=w*np.array(r['EC']); ELg+=w*np.array(r['EL']); EHg+=w*np.array(r['EH']); EPg+=w*np.array(r['Ephi']); targetg+=w*r['target']; Cfg+=w*r['C_full']; Eag+=w*r['Ea']
    return dict(n=9,active=len(active),Z=Z0,Ea=float(Eag),target=float(targetg),C_full=float(Cfg),EC=ECg.tolist(),EL=ELg.tolist(),EH=EHg.tolist(),Ephi=EPg.tolist(),
                R_J=float(np.sum(-np.log(ECg))-targetg),R2=float(ELg.sum()-targetg),R_phi=float(EPg.sum()-targetg),R_full=float(-math.log(Cfg)-targetg),HminusL=float(EHg.sum()-targetg),wall=round(time.time()-t0,4))
def baseline():
    q=np.zeros(343); q[0]=1.0; return eval_q(q)
if __name__=='__main__':
    import json
    b=baseline(); print('BASELINE q=delta0', {k:b[k] for k in ['R2','R_phi','R_J','R_full','HminusL','Ea','target','C_full','D_size' if False else 'active','wall']},flush=True)
    qu=np.ones(343)/343; t=time.time(); ru=eval_q(qu); print('UNIFORM q wall',round(time.time()-t,2),'R2',ru['R2'],'Rphi',ru['R_phi'],flush=True)
