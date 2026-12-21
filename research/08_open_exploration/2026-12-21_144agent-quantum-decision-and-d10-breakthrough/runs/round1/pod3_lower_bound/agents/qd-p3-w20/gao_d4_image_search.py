#!/usr/bin/env python3
"""Vectorised search over the full isometry group of Z7^4 (signed coordinate
permutations + translations) for auxiliary X images of A108 in Gao gadgets on A.
Goal: find t1=6 (all six private pairs selected) with full auxiliary size s1=108
(disjoint from Z=N(PH) cap N(PV)), giving heterogeneous Gao d9 M:
  seed d5 gadget t2=4: 39636 + 4*t1 = 39660
  canonical PS d5 t2=8: 39636 + 8*t1 = 39684
"""
import numpy as np, itertools, json, os, time
W=os.path.dirname(os.path.abspath(__file__))
A=np.array([list(map(int,row)) for row in np.load(W+"/A108.npy")],dtype=np.int64)
Aset=set(map(tuple,A.tolist()))
def cyc(a,b):
    d=abs(a-b); return min(d,7-d)
def conf(a,b): return all(cyc(a[i],b[i])<=1 for i in range(4))
def independent(ps):
    ps=list(ps)
    return not any(conf(ps[i],ps[j]) for i in range(len(ps)) for j in range(i+1,len(ps)))
def closed_neigh(pts):
    out=set()
    for p in pts:
        for off in itertools.product((-1,0,1),repeat=4):
            out.add(tuple((p[i]+off[i])%7 for i in range(4)))
    return out
pairs=[]
for x in itertools.product(range(7),repeat=4):
    if x in Aset: continue
    nb=[a for a in Aset if conf(x,a)]
    if len(nb)==1: pairs.append((nb[0],x))
assert len(pairs)==6
valid=[]
for state in itertools.product((1,2),repeat=6):
    PH=[];PV=[]
    for (r,q),st in zip(pairs,state):
        if st==1: PH.append(r); PV.append(q)
        else: PH.append(q); PV.append(r)
    if independent(PH) and independent(PV): valid.append((state,PH,PV))
print("valid full-6 orientations",len(valid),flush=True)
base=np.indices((7,7,7,7)).reshape(4,-1).T.astype(np.int64)  # 2401 x 4
stride=np.array([343,49,7,1],dtype=np.int64)
def enc(coords): return (coords*stride).sum(axis=-1)
perms=list(itertools.permutations(range(4)))
signs=list(itertools.product((1,-1),repeat=4))
t0=time.time(); found=[]
for oi,(state,PH,PV) in enumerate(valid):
    NH=closed_neigh(PH); NV=closed_neigh(PV); Z=np.array(sorted(NH&NV),dtype=np.int64)
    for p in perms:
        Ap=A[:,list(p)]
        for s in signs:
            img=(Ap*np.array(s,dtype=np.int64))%7  # 108x4
            # forbidden translations c = z - a for all z in Z, a in img
            diff=(Z[:,None,:]-img[None,:,:])%7  # |Z| x108x4
            bad=np.zeros(7**4,dtype=bool)
            bad[enc(diff.reshape(-1,4))]=True
            if not bad.all():
                good=base[np.flatnonzero(~bad)[0]]
                X=((img+good)%7)
                Xset=set(map(tuple,X.tolist()))
                assert not (Xset&(NH&NV)) and independent(Xset)
                XH=Xset&NH; XV=Xset&NV; X0=Xset-NH-NV
                rec=dict(state=list(state),perm=list(p),signs=list(s),shift=[int(v) for v in good],
                         t=6,s=108,o=len(X0),h=len(XH),v=len(XV),profile=[108,6,108,len(X0),len(XH),len(XV)],
                         a12_seed_d5=39636+4*6,a12_canonical_PS=39636+8*6,
                         PH=[list(x) for x in PH],PV=[list(x) for x in PV],
                         X=[list(map(int,x)) for x in X],
                         X0=[list(x) for x in sorted(X0)],XH=[list(x) for x in sorted(XH)],XV=[list(x) for x in sorted(XV)])
                found.append(rec)
                print("FOUND t=6 s=108 orientation",state,"perm",p,"signs",s,"shift",good,"profile",rec["profile"],flush=True)
                break
        if found: break
    if found: break
print("search seconds",round(time.time()-t0,1),"found",len(found),flush=True)
if found:
    with open(W+"/gadget_d4_t6.json","w") as f: json.dump(found[0],f,indent=1)
    with open(W+"/gao_d4_image_search_report.json","w") as f:
        json.dump({"found":True,"best":found[0],"a12_seed_d5":39660,"a12_canonical_PS":39684,"seconds":round(time.time()-t0,1)},f,indent=1)
else:
    with open(W+"/gao_d4_image_search_report.json","w") as f:
        json.dump({"found":False,"seconds":round(time.time()-t0,1)},f,indent=1)
