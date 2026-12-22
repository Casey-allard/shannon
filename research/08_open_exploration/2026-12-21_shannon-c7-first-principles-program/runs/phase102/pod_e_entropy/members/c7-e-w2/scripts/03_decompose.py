#!/usr/bin/env python3
"""p102-w2: verify W30 = (tau,phi) decomposition and inspect best coordinate e22."""
import json
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
P100=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase100/pod_e_entropy/members/c7-e-w2/outputs')
P100W1=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase100/pod_e_entropy/members/c7-e-w1/outputs')
INV7={1:1,2:4,3:5,4:2,5:3,6:6}
def rref(M):
    A=np.array(M,dtype=np.int64)%7; m,n=A.shape; r=0; piv=[]
    for c in range(n):
        idx=np.flatnonzero(A[r:,c])
        if not len(idx): continue
        pr=r+int(idx[0]); A[[r,pr]]=A[[pr,r]]
        A[r]=(A[r]*INV7[int(A[r,c])])%7
        rows=np.flatnonzero(A[:,c]); rows=rows[rows!=r]
        if len(rows): A[rows]=(A[rows]-A[rows,c,None]*A[r][None,:])%7
        piv.append(int(c)); r+=1
        if r==m: break
    return A[:r],piv
def solve(M,b):
    M=np.array(M,dtype=np.int64)%7; b=np.array(b,dtype=np.int64)%7
    A=np.hstack([M,b.reshape(-1,1)]); R,piv=rref(A); n=M.shape[1]
    for i in range(len(R)):
        if np.all(R[i,:n]==0) and R[i,n]!=0: return None
    out=np.zeros(n,dtype=np.int64)
    for i,c in enumerate(piv):
        if c<n: out[c]=R[i,n]
    return out
d=np.load(P100/'D_n30new.npz'); D30=d['D'].astype(np.int64)%7; wt30=d['wt'].astype(np.int64); K30=d['K'].astype(np.int64)%7
d21=np.load(P100/'D_n21.npz'); D21=d21['D'].astype(np.int64)%7; wt21=d21['wt'].astype(np.int64); K21=d21['K'].astype(np.int64)%7
TS=d21['tstar'].astype(np.int64)
# pick v in D21p = Xp minimum weight (so v in Xproj and K21 v = t*)
Xall_=D30[:,9:]; Yall_=D30[:,:9]
Xp_=np.unique(Xall_[Yall_[:,5]==1],axis=0)
wts=(Xp_%7!=0).sum(axis=1); imin=int(np.argmin(wts)); v=Xp_[imin]%7
print('v from D21p min weight',v,'wt',int((v!=0).sum()),'Kv==t*',np.all((K21@v)%7==TS))
Y=D30[:,:9]; X=D30[:,9:]
# assert x_tilde = x - y5 v in W21 (use basis of D21)
Rd21,piv21=rref(D21); 
# membership test via rref of [D21 basis; v]? We know x_tilde should be in W21. Build coordinate chart: rref(D21) pivot columns.
B21=Rd21  # 13x21
# function express in basis: solve coeff c: c @ B21 = x
# use pivots: columns piv21 form identity in B21 (since rref). So x in span iff x = x[piv] @ B21? Check B21[:,piv] = I, then coeff=x[piv], predicted = coeff@B21.
def in_span(x):
    pred=(x[...,piv21]@B21)%7
    return np.all(pred==x%7,axis=-1)
y5=Y[:,5]
Xt=(X - (y5%7)[:,None]*v[None,:])%7
print('all x_tilde in W21?',bool(np.all(in_span(Xt))))
# map x_tilde to phi coefficients (13 dims): coeff = x_tilde[piv21]
# class labels per row
cs=np.where(y5==0,0,np.where(y5==1,1,-1))
for c in [-1,0,1]:
    ids=np.flatnonzero(cs==c)
    print('class',c,'rows',len(ids),'unique x',len(np.unique(Xt[ids],axis=0)))
# D9 list and wt
D9=np.unique(Y,axis=0)
def wtr(r): return int((r%7!=0).sum())
# check weights: wt30 == wt(y)+wt(x)?
wty=np.array([wtr(y) for y in Y]); wtx=np.array([wtr(x) for x in X])
print('wt30 == wty+wtx?',np.array_equal(wt30,wty+wtx))
# exact Z
u=0.554958132087371191422194871006410481067288862470910089376025968205157535942905361850837894783854087302506
# compute Z from pair reps: rows D30 include pairs; better reconstruct pair list by wt hist
vals,cnts=np.unique(wt30,return_counts=True)
Z=1.0+sum(int(c)*u**int(w) for w,c in zip(vals,cnts) if w>0)
print('Z',repr(Z),'1/Z',1/Z,'p*=',0.526047541800843515323827385989659804076866996857)
# Per class mass
for c in [-1,0,1]:
    ids=np.flatnonzero(cs==c); mass=sum(u**int(w) for w in wt30[ids])
    print('class',c,'raw sum u^wt (all rows incl pairs)',repr(mass),'frac',mass/Z)
# phi=coordinate physical j=22 -> x index13, on x_tilde basis coefficient values: x_13 =? express x_13 in terms of x_tilde coords
# For each class c, x = x_tilde + c v ; physical x index13 = x_tilde_13 + c*v[13]; x_tilde_13 = coeff @ B21[:,13]
j=22; xi=j-9
coef_col=B21[:,xi]  # x_tilde_13 = coef . coeff
print('B21 col for x index',xi,':',coef_col)
def eval_phi(phi_coef, xcoefs):
    return (xcoefs@phi_coef)%7
# distribution for phi = coordinate j: on x_tilde value = (X @ e_j?) Actually physical e_j values x_13; x_tilde_13 = x_13 - c*v_13 where c=y5.
# Let phi_coef such that phi(x_tilde)= x_tilde_13 -> coef_col
phi=coef_col
for c in [-1,0,1]:
    ids=np.flatnonzero(cs==c)
    vals=((Xt[ids][:,piv21])@phi)%7
    # q_c(t)=sum u^{wt30} over rows with phi value t; per class raw
    N=np.array([sum(u**int(w) for w,val in zip(wt30[ids],vals) if val==t) for t in range(7)])
    print('class',c,'N (coords 0..6)',np.round(N,8), 'sum*?',N.sum())
# Now tau(y) for physical e22: ell= x_13 = x_tilde_13 + c*v_13 = phi(x~)+ y5*v_13 -> tau(y)=v13*y5
print('v13',v[13],'tau(y)=v13*y5')
# evaluate P1 directly for physical e22
vals=(X[:,13])%7
P1=sum(u**int(w) for w,val in zip(wt30,vals) if val in (1,6))/Z
print('P1 physical e22 direct',repr(P1))
# Also coordinate max over all 30 physical coords
for j in range(30):
    vals=(D30[:,j])%7
    P=sum(u**int(w) for w,val in zip(wt30,vals) if val in (1,6))/Z
    print('coord',j,'P1',repr(P))
