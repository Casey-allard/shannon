#!/usr/bin/env python3
r"""Fast exact sparse n=6 evaluator for E C_i, C_full, R_J, R_full at u1.
Enumerates each x's <=3^6=729 strong-product neighbours (W_xy>0); vectorizes
neighbour generation in chunks. For p in P6, Wp=m=theta^-6 and q_x(y)=p_y W_xy/m.
"""
import itertools, math
import numpy as np
U1=1.0/(2.0*math.cos(math.pi/7.0)); TH=7.0/(1.0+2.0*U1)
P=7; POW=np.array([7**5,7**4,7**3,7**2,7,1],dtype=int)
_D=list(itertools.product([-1,0,1],repeat=6)); D=np.array(_D,dtype=int); NNZ=np.sum(D!=0,axis=1); Wts=U1**NNZ

def fast_ec(p,support=None,chunk=384):
    p=np.asarray(p,dtype=float)
    if support is None: support=np.flatnonzero(p>1e-14)
    support=np.asarray(support,dtype=int)
    EC=np.zeros(6); Eadj=np.zeros(6); Eneg=np.zeros(6); C_full=0.0; totalw=0.0; mxtotal=0.0
    divs=[7**(6-i) for i in range(6)]; digs=[7**(5-i) for i in range(6)]
    for c0 in range(0,len(support),chunk):
        xs=support[c0:c0+chunk]; px=p[xs]
        xdig=((xs[:,None]//POW[None,:])%7)                    # (C,6)
        ydig=(xdig[:,None,:]+D[None,:,:])%7                   # (C,729,6)
        ys=ydig@POW                                            # (C,729)
        for row in range(len(xs)):
            x=int(xs[row]); pr=float(px[row])
            if pr<=1e-15: continue
            yv=ys[row]; vals=p[yv]*Wts; mask=vals>1e-16
            if not np.any(mask): continue
            yvv=yv[mask]; w=vals[mask]; Z=float(w.sum()); q=w/Z; totalw+=pr*Z
            Cx=float(np.dot(q,q)); C_full+=pr*Cx
            dsx=[(x//POW[j])%7 for j in range(6)]
            for i in range(6):
                div=divs[i]; dg=digs[i]
                precode=yvv//div; digit=(yvv//dg)%7
                gm=np.bincount(precode,weights=q)
                nz=np.flatnonzero(gm>1e-16)
                if len(nz)==0: continue
                pos=np.searchsorted(nz,precode)
                symarr=np.zeros((len(nz),7)); np.add.at(symarr,(pos,digit),q)
                dist=symarr/gm[nz,None]; C=np.sum(dist*dist,axis=1); mass=gm[nz]; ww=pr*mass
                EC[i]+=float(np.sum(ww*C)); Eneg[i]+=float(np.sum(ww*(-np.log(C))))
                diag=dist[:,dsx[i]]; Eadj[i]+=float(np.sum(ww*(1.0-diag)))
    target=float(np.sum(Eadj))*math.log(1.0/U1)
    return {'E_C':EC.tolist(),'E_neglnC':Eneg.tolist(),'E_adj':Eadj.tolist(),'C_full':C_full,
            'target':target,'R_J':float(np.sum(-np.log(EC))-target),
            'R_full':float(-math.log(C_full)-target),'R2':float(np.sum(Eneg)-target),
            'sum_weights_m':totalw,'support_size':len(support)}
