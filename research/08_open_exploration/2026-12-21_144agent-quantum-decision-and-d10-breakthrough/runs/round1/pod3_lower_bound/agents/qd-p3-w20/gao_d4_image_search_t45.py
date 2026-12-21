#!/usr/bin/env python3
"""Sampled isometry-image search for Gao gadgets on A108 with t=5 or t=4 and
full auxiliary X size s=108 (avoiding Z=N(PH) cap N(PV)).
Uses a fixed deterministic sample of 96 of the 384 signed coordinate permutations
per orientation.  Updates gadget_d4_t45.json if any (t,s=108) candidate found.
"""
import numpy as np, itertools, json, os, time, random
W=os.path.dirname(os.path.abspath(__file__))
A=np.array([list(map(int,row)) for row in np.load(W+"/A108.npy")],dtype=np.int64)
Aset=set(map(tuple,A.tolist()))
def cyc(a,b):
    d=abs(a-b); return min(d,7-d)
def conf(a,b): return all(cyc(a[i],b[i])<=1 for i in range(4))
def independent(ps):
    ps=list(ps); return not any(conf(ps[i],ps[j]) for i in range(len(ps)) for j in range(i+1,len(ps)))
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
states_by_t={t:[] for t in (3,4,5)}
for state in itertools.product((0,1,2),repeat=6):
    t=sum(1 for s in state if s)
    if t not in states_by_t: continue
    PH=[];PV=[]
    for (r,q),st in zip(pairs,state):
        if st==1: PH.append(r);PV.append(q)
        elif st==2: PH.append(q);PV.append(r)
    if independent(PH) and independent(PV): states_by_t[t].append((state,PH,PV))
print("counts",{t:len(v) for t,v in states_by_t.items()},flush=True)
perms=list(itertools.permutations(range(4)))
signs=list(itertools.product((1,-1),repeat=4))
rng=random.Random(20261221)
group=[(p,s) for p in perms for s in signs]
rng.shuffle(group); group=group[:96]
base=np.indices((7,7,7,7)).reshape(4,-1).T.astype(np.int64)
stride=np.array([343,49,7,1],dtype=np.int64)
def enc(coords): return (coords*stride).sum(axis=-1)
t0=time.time(); found=None
for t in (5,4,3):
    for oi,(state,PH,PV) in enumerate(states_by_t[t]):
        NH=closed_neigh(PH); NV=closed_neigh(PV); Z=np.array(sorted(NH&NV),dtype=np.int64)
        for p,s in group:
            img=(A[:,list(p)]*np.array(s,dtype=np.int64))%7
            diff=(Z[:,None,:]-img[None,:,:])%7
            bad=np.zeros(7**4,dtype=bool)
            bad[enc(diff.reshape(-1,4))]=True
            if not bad.all():
                good=base[np.flatnonzero(~bad)[0]]
                X=((img+good)%7); Xset=set(map(tuple,X.tolist()))
                assert not (Xset&(NH&NV)) and independent(Xset)
                XH=Xset&NH; XV=Xset&NV; X0=Xset-NH-NV
                found=dict(t=t,s=108,o=len(X0),h=len(XH),v=len(XV),profile=[108,t,108,len(X0),len(XH),len(XV)],
                           state=list(state),perm=list(p),signs=list(s),shift=[int(v) for v in good],
                           a12_seed_d5=39636+4*t,a12_canonical_PS=39636+8*t,
                           PH=[list(x) for x in PH],PV=[list(x) for x in PV],
                           X=[list(map(int,x)) for x in X],X0=[list(x) for x in sorted(X0)],
                           XH=[list(x) for x in sorted(XH)],XV=[list(x) for x in sorted(XV)])
                print("FOUND t",t,"s108 state",state,"perm",p,"signs",s,"profile",found["profile"],flush=True)
                break
        if found: break
        if oi%20==0: print("progress t",t,"orientation",oi,"/",len(states_by_t[t]),"sec",round(time.time()-t0,1),flush=True)
    if found: break
print("done seconds",round(time.time()-t0,1),"found",found is not None,flush=True)
if found:
    with open(W+"/gadget_d4_t45.json","w") as f: json.dump(found,f,indent=1)
with open(W+"/gao_d4_image_search_t45_report.json","w") as f:
    json.dump({"found":found is not None,"best":found,"sample_group_size":len(group),"seconds":round(time.time()-t0,1)},f,indent=1)
