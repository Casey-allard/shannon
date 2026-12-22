#!/usr/bin/env python3
"""p99-w2: actual structured n63 coset spectrum/min for the correct DP realization.
DP op F2[A=n21](B=n42,k=13) means new pmax coordinate 21+13=34 in A block;
the U nonzero column is B's pmax coordinate j=34 (x-block coordinate k=13).
We compute R63 for BOTH j=13 (z-block) and j=34 (x-block), full coset space structure.
"""
import json, time, sys
from pathlib import Path
import numpy as np

sdir=Path(__file__).resolve().parent
W=sdir.parent; OUT=W/'outputs'
runs=sdir.parents[4]
P95W1=runs/'phase95'/'pod_e_entropy'/'members'/'c7-e-w1'
sys.path.insert(0,str(P95W1/'scripts'))
import lib95 as M
import lib94_copy as L
Uf=float(M.U)
R=np.load(P95W1/'outputs'/'spectrum_n21_Rphi.npy').astype(np.float64)
Pall=np.load(OUT/'n21_Pall.npy'); Z=Pall.ravel()
W10=np.load(OUT/'n21_W10.npy').reshape(3,-1)
W13=np.load(OUT/'n21_W13.npy').reshape(3,-1)
tstar=np.array([0,0,3,0,0,6,0],dtype=np.int64)
def code(vec):
    out=0
    for i in range(7): out += int(vec[i]%7)*(7**i)
    return out
scodes=np.array([code((c*tstar)%7) for c in range(7)],dtype=np.int64)
Rs=np.array([R[c] for c in scodes])
# n21 marginals at scalar cosets c t* for coord13 (from W13 arrays)
q13_scalar=np.zeros((7,3)) # [c, v index 0=0,1=+1,2=-1]
for c in range(7):
    idx=int(scodes[c])
    q13_scalar[c]=[W13[0,idx]/Z[idx],W13[1,idx]/Z[idx],W13[2,idx]/Z[idx]]
print('q13 scalar table:\n',q13_scalar)
print('check sums',q13_scalar.sum(axis=1))
# A_w(t) = P_t(y10=w) arrays
A=np.stack([W10[0]/Z,W10[1]/Z,W10[2]/Z],axis=1) # (N,3) order 0,+1,-1
# For s=a t*, H_t(s) = sum_w A_w(t) Rs[(a+w)%7]
# s candidates a in -2..2; w map: index w=0->0, w=+1->+1, w=-1->-1
wvals=[0,1,-1]
slist=list(range(-2,3))
H=np.zeros((len(Z),len(slist)))
# B_v(s,t) for x-block coord13: sum_w A_w(t)*q13_scalar[(a+w)%7, v]
B=np.zeros((len(Z),len(slist),3))
for ia,a in enumerate(slist):
    for iw,w in enumerate(wvals):
        H[:,ia]+=A[:,iw]*Rs[(a+w)%7]
        B[:,ia,:]+=A[:,iw,None]*q13_scalar[(a+w)%7,:]
# M(s,t)=min_b sum_v B_v Rs[(b+v)%7], v in {0,+1,-1}
def Mmin(B):
    # B shape (N,5,3), order v=0,+1,-1
    N=B.shape[0]
    out=np.full((N,B.shape[1]),np.inf); arg=np.zeros((N,B.shape[1]),dtype=np.int8)
    for b in range(-2,3):
        val=B[:,:,0]*Rs[b%7]+B[:,:,1]*Rs[(b+1)%7]+B[:,:,2]*Rs[(b-1)%7]
        m=val<out
        out=np.where(m,val,out); arg=np.where(m,b,arg)
    return out,arg
M,argM=Mmin(B)
cand=R[:,None]+H+M
flat=cand.ravel(); imin=int(np.argmin(flat))
tmin,imin_s=divmod(imin,len(slist))
R0_63=float(cand[0,2]) # t=0, s=0 is a=0 index 2
print('R63(0,(0,0)) xblock =',repr(R0_63))
print('DP record expected 2.8400864301790019')
print('R63_min xblock =',repr(float(flat[imin])),'delta=',repr(R0_63-float(flat[imin])),'tcode',tmin,'a_s',slist[imin_s])
print('min check at t0 s0 a=0: R',R[0],'H',H[0,2],'M',M[0,2],'sum',cand[0,2])
# near minimizers
near=np.flatnonzero(flat<=flat.min()+1e-9)
print('n near',len(near))
def dec(idx):
    v=[]
    for i in range(7): v.append(int(idx%7)); idx//=7
    return v
for idx in near[:20]:
    t_,s_=divmod(int(idx),len(slist))
    print('  t',dec(t_),'s_a',slist[s_],'val',repr(float(flat[idx])))
# report for each t minimizer values at s=0 for t in special cosets, plus constraint
# compute R63 values at t=0 over s candidates and minimizer x
print('t=0 cand row:', [repr(float(x)) for x in cand[0]])
print('t=0 a_s chosen',slist[int(np.argmin(cand[0]))], 'argM',argM[0,int(np.argmin(cand[0]))])
# Compute R63 for z-block j=13 too from prior arrays for comparison
# (already in 02 output; recompute quick)
F10=np.zeros((len(Z),5)); F13=np.zeros((len(Z),5))
for ia,a in enumerate(slist):
    for iw,w in enumerate(wvals):
        F10[:,ia]+=A[:,iw]*Rs[(a+w)%7]
        F13[:,ia]+=A[:,iw]*Rs[(a+w)%7]
# NOTE F10 formula is H (for s = a t*), same as H. For z-block j=13, M uses B=A directly (coord13 marginal of coset t)
# recompute M13 using A order as B
M10,_=Mmin(A[:,None,:]); M13,_=Mmin(A[:,None,:])
M10=M10[:,0]; M13=M13[:,0]
cand_z=R[:,None]+H+M13[:,None]
flat_z=cand_z.ravel(); iz=int(np.argmin(flat_z)); tz,sz=divmod(iz,5)
print('z-block j=13: R63(0)=',repr(float(cand_z[0,2])),'min=',repr(float(flat_z[iz])),'delta=',repr(float(cand_z[0,2]-flat_z[iz])),'t',tz,'s_a',slist[sz])
# Save
res=dict(R63_0_xblock=R0_63,R63_min_xblock=float(flat[imin]),tmin_code=int(tmin),tmin_vec=dec(tmin),
         s_a_min=slist[imin_s],delta_xblock=R0_63-float(flat[imin]),
         R63_0_zblock=float(cand_z[0,2]),R63_min_zblock=float(flat_z[iz]),
         delta_zblock=float(cand_z[0,2]-flat_z[iz]),
         near=[dict(tcode=int(x//5),s_a=slist[x%5],val=float(flat[x])) for x in near[:50]],
         q13_scalar=q13_scalar.tolist())
(OUT/'03_n63_xblock.json').write_text(json.dumps(res,indent=1))
