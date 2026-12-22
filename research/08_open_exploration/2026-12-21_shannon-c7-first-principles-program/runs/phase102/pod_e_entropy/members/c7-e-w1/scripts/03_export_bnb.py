#!/usr/bin/env python3
"""p102-w1: export n24new affine rows (D21 pairs + coset rows) in a greedy
low-weight flag basis of W21* for branch-and-bound over t in F7^13 (b fixed)."""
import json, numpy as np, math
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
f=np.load(OUT/'affine_tables.npz')
C0=f['C0'].astype(np.int64); Cp=f['Cp'].astype(np.int64); wt0=f['wt0']; wtc=f['wtc']
u=1/(2*math.cos(math.pi/7)); Z21=float(np.sum(u**wt0.astype(float)))
INV7=np.array([0,1,4,5,2,3,6],dtype=np.int64)
# candidates: (weight, kind, vector)
# D21 pairs: use canonical rep of each +- pair; weight q_pair=2u^w/Z21
seen=set(); cands=[]
for i in range(len(C0)):
    v=tuple(C0[i].tolist())
    if all(x==0 for x in v): continue
    nv=tuple(int((-x)%7) for x in v)
    key=min(v,nv)
    if key in seen: continue
    seen.add(key)
    cands.append((2*u**int(wt0[i])/Z21,'D21',i,v))
# coset rows: effective weight qc_eff=2u^3*u^w/Z21; vector Cp[i]; offset b
# Note: coset pair (r,x)+(-r,-x) is one pair; our Sc sums over Xp rows each once.
for i in range(len(Cp)):
    v=tuple(Cp[i].tolist())
    if all(x==0 for x in v): continue
    cands.append((2*u**3*u**int(wtc[i])/Z21,'C',i,v))
cands.sort(key=lambda x:(-x[0],x[1],x[2]))
basis=[]; sel=[]
for w,kind,i,v in cands:
    if len(basis)==13: break
    # test independence over F7
    A=np.array(basis+[list(v)],dtype=np.int64)%7
    r=0
    for c in range(13):
        nz=np.flatnonzero(A[r:,c])
        if len(nz)==0: continue
        pr=r+int(nz[0]); A[[r,pr]]=A[[pr,r]]
        A[r]=(A[r]*INV7[int(A[r,c])])%7
        rr=np.flatnonzero(A[r+1:,c])+r+1
        if len(rr): A[rr]=(A[rr]-A[rr,c,None]*A[r][None,:])%7
        r+=1
    if r==len(basis)+1:
        basis.append(list(v)); sel.append((kind,i,w))
Csel=np.array(basis,dtype=np.int64)%7
assert Csel.shape==(13,13)
# invert Csel
A=np.hstack([Csel%7,np.eye(13,dtype=np.int64)])
for c in range(13):
    nz=np.flatnonzero(A[c:,c]); pr=c+int(nz[0]); A[[c,pr]]=A[[pr,c]]
    A[c]=(A[c]*INV7[int(A[c,c])])%7
    for i in range(13):
        if i!=c and A[i,c]: A[i]=(A[i]-A[i,c]*A[c])%7
Cinv=A[:,13:].copy()
print('selected basis rows:')
for k,(kind,i,w) in enumerate(sel): print(k,kind,i,float(w))
# rows: D21 nonzero pairs (all pairs) + coset rows
rows=[]
# D21 pairs: pick one rep each (v, -v same residue up to sign; for ±1 condition same; weight q_pair counts both)
seen={}
for i in range(len(C0)):
    v=tuple(C0[i].tolist())
    if all(x==0 for x in v): continue
    nv=tuple(int((-x)%7) for x in v); key=min(v,nv)
    if key not in seen:
        seen[key]=i
        lam=(np.array(v,dtype=np.int64)@Cinv)%7
        depth=int(np.flatnonzero(lam).max())+1 if np.any(lam) else 0
        rows.append((depth,lam,int(wt0[i]),2*u**int(wt0[i])/Z21,0))
for i in range(len(Cp)):
    v=tuple(Cp[i].tolist())
    lam=(np.array(v,dtype=np.int64)@Cinv)%7
    depth=int(np.flatnonzero(lam).max())+1 if np.any(lam) else 0
    rows.append((depth,lam,int(wtc[i]),2*u**3*u**int(wtc[i])/Z21,1))
print('rows',len(rows),'depth counts',np.bincount([r[0] for r in rows],minlength=14).tolist())
# write bnb input: d nrows then each line: depth lam[0..depth-1] weight iscoset
with open(OUT/'bnb_input.txt','w') as fh:
    fh.write(f"n24new_affine 13 {len(rows)}\n")
    for depth,lam,w,q,isc in sorted(rows,key=lambda x:x[0]):
        fh.write(f"{depth} "+" ".join(str(int(x)) for x in lam[:depth])+f" {q:.17g} {isc}\n")
meta=dict(sel=[(k,int(i),float(w)) for k,i,w in sel],Csel=Csel.tolist(),Cinv=Cinv.tolist(),
          nrows=len(rows),theta=(1-0.526047541800843515323827385989659804076866996857)*(1+2*u**3)-1/Z21,
          Z21=Z21,u=u)
(OUT/'03_bnb_meta.json').write_text(json.dumps(meta,indent=1))
print('theta_b',meta['theta'])
