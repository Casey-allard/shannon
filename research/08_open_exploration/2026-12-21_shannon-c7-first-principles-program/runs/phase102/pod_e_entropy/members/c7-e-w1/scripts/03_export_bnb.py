#!/usr/bin/env python3
"""p102-w1: export n24new affine rows (D21 pairs + coset rows) in a
max-newly-determined-mass greedy flag basis of W21* for BnB over t in F7^13 (b fixed)."""
import json, numpy as np, math
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
f=np.load(OUT/'affine_tables.npz')
C0=f['C0'].astype(np.int64); Cp=f['Cp'].astype(np.int64); wt0=f['wt0']; wtc=f['wtc']
u=1/(2*math.cos(math.pi/7)); Z21=float(np.sum(u**wt0.astype(float)))
INV7=np.array([0,1,4,5,2,3,6],dtype=np.int64)
# Build row list with weights: D21 pairs + coset rows
rows=[]  # (lam vector in current t coords, q weight, iscoset)
seen={}
for i in range(len(C0)):
    v=tuple(C0[i].tolist())
    if all(x==0 for x in v): continue
    nv=tuple(int((-x)%7) for x in v); key=min(v,nv)
    if key in seen: continue
    seen[key]=i
    rows.append([np.array(v,dtype=np.int64), 2*u**int(wt0[i])/Z21, 0, ('D21',i,int(wt0[i]))])
for i in range(len(Cp)):
    v=tuple(Cp[i].tolist())
    rows.append([np.array(v,dtype=np.int64), 2*u**3*u**int(wtc[i])/Z21, 1, ('C',i,int(wtc[i]))])
# maintain RREF basis S (list of 13-vectors) for quotient reduction
S=[]  # RREF rows; pivots list
piv=[]
def reduce_vec(x,S,piv):
    y=x.copy()%7
    for row,p in zip(S,piv):
        if y[p]: y=(y-int(y[p])*row)%7
    return y
basis=[]; selmass=0.0; depth_groups=[]
for step in range(13):
    groups={}
    for lam,q,isc,tag in rows:
        r=reduce_vec(lam,S,piv)
        if not np.any(r): continue
        nz=np.flatnonzero(r); first=int(nz[0]); inv=int(INV7[int(r[first])]); key=tuple(((r*inv)%7).tolist())
        if key not in groups: groups[key]=[0.0,0,r.copy()]
        groups[key][0]+=q
        groups[key][1]+=1
    # choose max mass group; tie break fewer rows? deterministic
    best=max(groups.items(), key=lambda kv:(kv[1][0], -kv[1][1], kv[0]))
    key,(mass,cnt,g)=best
    v=g.copy()%7
    # normalize first nonzero to 1 already
    basis.append(v.copy())
    selmass+=mass
    # add v to S and recompute RREF
    M=np.array(S+[v],dtype=np.int64)%7
    # RREF
    r=0; pv=[]
    for c in range(13):
        nz=np.flatnonzero(M[r:,c])
        if len(nz)==0: continue
        pr=r+int(nz[0]); M[[r,pr]]=M[[pr,r]]
        M[r]=(M[r]*INV7[int(M[r,c])])%7
        rr=np.flatnonzero(M[:,c]); rr=rr[rr!=r]
        if len(rr): M[rr]=(M[rr]-M[rr,c,None]*M[r][None,:])%7
        pv.append(int(c)); r+=1
        if r==len(S)+1: break
    S=[M[i].copy() for i in range(r)]; piv=pv
    depth_groups.append((step+1,mass,cnt))
print('bundle greedy steps (depth,new mass,new rows):')
for x in depth_groups: print(' ',x[0],'%.5f'%x[1],x[2])
V=np.array(basis,dtype=np.int64)%7
assert V.shape==(13,13)
# invert V
A=np.hstack([V%7,np.eye(13,dtype=np.int64)])
for c in range(13):
    nz=np.flatnonzero(A[c:,c]); pr=c+int(nz[0]); A[[c,pr]]=A[[pr,c]]
    A[c]=(A[c]*INV7[int(A[c,c])])%7
    for i in range(13):
        if i!=c and A[i,c]: A[i]=(A[i]-A[i,c]*A[c])%7
Vinv=A[:,13:].copy()
outrows=[]
# D21 pairs
seen={}
for i in range(len(C0)):
    v=tuple(C0[i].tolist())
    if all(x==0 for x in v): continue
    nv=tuple(int((-x)%7) for x in v); key=min(v,nv)
    if key in seen: continue
    seen[key]=i
    lam=(np.array(v,dtype=np.int64)@Vinv)%7
    depth=int(np.flatnonzero(lam).max())+1 if np.any(lam) else 0
    outrows.append((depth,lam,2*u**int(wt0[i])/Z21,0))
for i in range(len(Cp)):
    lam=(np.array(Cp[i],dtype=np.int64)@Vinv)%7
    depth=int(np.flatnonzero(lam).max())+1 if np.any(lam) else 0
    outrows.append((depth,lam,2*u**3*u**int(wtc[i])/Z21,1))
depths=np.array([r[0] for r in outrows])
print('depth counts',np.bincount(depths,minlength=14).tolist())
# cumulative determined mass
cum=[]
for k in range(1,14):
    m=sum(r[2] for r in outrows if r[0]<=k); cum.append(m)
print('cumulative mass',[round(x,5) for x in cum])
with open(OUT/'bnb_input.txt','w') as fh:
    fh.write(f"n24new_affine 13 {len(outrows)}\n")
    for depth,lam,q,isc in sorted(outrows,key=lambda x:x[0]):
        fh.write(f"{depth} "+" ".join(str(int(x)) for x in lam[:depth])+f" {q:.17g} {isc}\n")
meta=dict(V=V.tolist(),Vinv=Vinv.tolist(),depth_groups=depth_groups,nrows=len(outrows),
          theta=(1-0.526047541800843515323827385989659804076866996857)*(1+2*u**3)-1/Z21,
          Z21=Z21,u=u,cum=cum)
(OUT/'03_bnb_meta.json').write_text(json.dumps(meta,indent=1))
print('theta_b',meta['theta'],'rows',len(outrows))
