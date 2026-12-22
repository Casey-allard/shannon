#!/usr/bin/env python3
"""p102-w3 F2-reduced rigorous BnB data for B=n24new.
W24 = W21 (+) <(r,x0)>. Every ell on W24 determined by (t in F7^13 on flag basis of W21, sigma in F7).
Rows: D21 pairs: residue lam.t, wt=w.  Coset pairs (r,x), x in C_+: residue sigma+lam_w.t, wt=3+wt(x).
Output rows by depth in coordinate order [sigma,t0..t12] for bnb_bad.cpp."""
import json, sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
R=HERE.parents[4]; P100=R/'phase100/pod_e_entropy/members/c7-e-w1/outputs'; P101=R/'phase101/pod_e_entropy/members/c7-e-w1/outputs'
INV7=np.array([0,1,4,5,2,3,6],dtype=np.int64)
def inv_mat(B):
    d=B.shape[0]; A=np.hstack([B%7,np.eye(d,dtype=np.int64)])
    for c in range(d):
        nz=np.flatnonzero(A[c:,c]); pr=c+int(nz[0])
        if pr!=c: A[[c,pr]]=A[[pr,c]]
        A[c]=(A[c]*INV7[int(A[c,c])])%7
        for i in range(d):
            if i!=c and A[i,c]: A[i]=(A[i]-A[i,c]*A[c])%7
    return A[:,d:]
d=13
f=np.load(P101/'pairs_n21.npz'); z=f['z'].astype(np.int64)%7; wtp=f['wt']; Np=int(f['N'])
L=np.array(json.loads((P101/'03_L.json').read_text())['n21']['L'],dtype=np.int64)%7
# w1 flag basis greedy from z
basis=[]; bidx=[]
for i in range(Np):
    v=z[i].copy()
    for b in basis:
        pc=int(np.flatnonzero(b)[0])
        if v[pc]: v=(v-int(v[pc])*b)%7
    nz=np.flatnonzero(v)
    if len(nz):
        pc=int(nz[0]); basis.append(v*int(INV7[int(v[pc])])%7); bidx.append(i)
        if len(basis)==d: break
assert len(basis)==d
B=np.array(basis)%7; Binv=inv_mat(B)
lamD=(z@Binv)%7
Lf=(B@L)%7
Yamb=(z@L)%7
assert np.all((lamD@Lf)%7==Yamb), "lam/Lf mismatch"
# coset
D24=np.load(P100/'D_n24new.npy').astype(np.int64); wt24=np.load(P100/'wt_n24new.npy').astype(np.int64)
D21=np.load(P100/'D_n21.npy').astype(np.int64); wt21=np.load(P100/'wt_n21.npy').astype(np.int64)
Y3=D24[:,:3]; X=D24[:,3:]; rvec=np.array([1,1,-1])
rp=np.all(Y3==rvec,axis=1)
Xc=X[rp]; wc=(wt24[rp]-3).astype(np.int64)
assert np.array_equal(wc,np.abs(Xc).sum(1)), "coset wt"
# choose x0
x0=Xc[0].copy()
# pivot columns of Lf for solving lam @ Lf = w
A=Lf.T.copy() # 21 x 13
# rref to get column pivots of Lf (i.e. pivot rows of A)
M=Lf.copy(); piv=[]; rr=0
for c in range(21):
    idx=np.flatnonzero(M[rr:,c])
    if not len(idx): continue
    pr=rr+int(idx[0]); M[[rr,pr]]=M[[pr,rr]]
    M[rr]=(M[rr]*INV7[int(M[rr,c])])%7
    rows=np.flatnonzero(M[rr+1:,c])+rr+1
    if len(rows): M[rows]=(M[rows]-M[rows,c,None]*M[rr][None,:])%7
    piv.append(int(c)); rr+=1
    if rr==d: break
assert len(piv)==d
Lsub=Lf[:,piv]  # 13x13
Linv=inv_mat(Lsub)
W=(Xc-x0)%7
# check W in W21: coords from Lf
lamC=(W[:,piv]@Linv)%7
assert np.all((lamC@Lf)%7==W), "coset coord mismatch"
# check lamC nonzero? fine
# weights
Z24=float(sum(float(f['u'])**int(w) for w in wt24))
u=float(f['u']); Z21=float(sum(u**int(w) for w in wt21))
Z24b=Z21+2*u**3*sum(u**int(w) for w in wc)
assert abs(Z24-Z24b)<1e-9, (Z24,Z24b)
pstar=0.526047541800843515323827385989659804076866996857
theta=(1.0-1.0/Z24)-pstar
# extended rows: depth k=1..14 ; prefix length k over coords [sigma,t0..t12]
rowsAt={k:[] for k in range(1,15)}
def addrow(ext,wt):
    # ext length14: [sig, lam0..lam12]
    nz=np.flatnonzero(ext)
    k=int(nz.max())+1 if len(nz) else 0
    assert k>=1
    rowsAt[k].append((ext[:k].tolist(),int(wt)))
for i in range(Np):
    ext=np.zeros(14,dtype=np.int64); ext[1:]=lamD[i]
    addrow(ext,wtp[i])
for i in range(len(Xc)):
    ext=np.zeros(14,dtype=np.int64); ext[0]=1; ext[1:]=lamC[i]
    addrow(ext,3+wc[i])
allrows=[r for k in range(1,15) for r in rowsAt[k]]
assert len(allrows)==Np+len(Xc)==11377, len(allrows)
with open(OUT/'bib_n24f2.txt','w') as fh:
    fh.write(f"n24f2 14 {len(allrows)} 0\n")
    fh.write("\n")  # bidx empty
    fh.write(" ".join(str(len(rowsAt[k])) for k in range(1,15))+"\n")
    for k in range(1,15):
        for lam,w in rowsAt[k]:
            fh.write(" ".join(str(x) for x in lam)+" "+str(w)+"\n")
meta=dict(name='n24new',d=14,N=len(allrows),theta=repr(theta),pstar=pstar,u=repr(u),Z24=repr(Z24),
          Np_D21=Np,Nc_coset=int(len(Xc)),x0=x0.tolist(),depth_counts=[len(rowsAt[k]) for k in range(1,15)],
          sum_q=float(sum(2*u**int(w) for _,w in allrows)/Z24),qsum=1-1/Z24)
(OUT/'bib_n24f2_meta.json').write_text(json.dumps(meta,indent=1))
print('depth counts',meta['depth_counts'],'theta',theta,'qsum',meta['sum_q'],meta['qsum'])
# check best candidate a=e0+e13
a=np.zeros(24,dtype=np.int64); a[0]=1; a[13]=1
vals=(D24@a)%7; p1=sum(float(u)**int(w) for w,v in zip(wt24,vals) if v in(1,6))/Z24
s=a[:3]; m=a[3:]; sig=int(round((s@rvec)%7)); tvec=(m@Lf.T)%7 if False else (Lf@m)%7
sigp=(sig+int(m@x0))%7
print('best candidate direct p1',p1,'sigp',sigp,'tvec',tvec.tolist())
# evaluate via rows
res=0.0
for lam,w in allrows:
    ext=np.zeros(14,dtype=np.int64); ext[0]=sigp; ext[1:]=tvec
    v=sum(int(lam[j])*int(ext[j]) for j in range(len(lam)))%7
    if v in (1,6): res+=2*u**int(w)/Z24
print('rows eval p1',res,'diff',res-p1)
meta['best_candidate']=dict(a_e0_e13_direct=p1,rows_eval=res,sigma_prime=int(sigp),tvec=[int(x) for x in tvec])
(OUT/'bib_n24f2_meta.json').write_text(json.dumps(meta,indent=1))
