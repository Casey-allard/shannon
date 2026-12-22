#!/usr/bin/env python3
"""p101-w1: load Phase100-w2 pair reps (canonical +- pairs in W pivot coords),
build q_i=2u^{w_i}/Z, exact Z, and basic profiles: coordinate p_+, weight masses,
support/determined-mass profiles under bases."""
import json, sys, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; MEM=HERE.parent
P100=Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase100/pod_e_entropy/members/c7-e-w2/outputs")
OUT=MEM/'outputs'; OUT.mkdir(exist_ok=True)
U=0.554958132087371191422194871006410481067288862470910089376025968205157535942905361850837894783854087302506
pstar=0.526047541800843515323827385989659804076866996857
rep={}
for name in ['n21','n24new','n30new']:
    t0=time.time()
    const=json.loads((P100/f'consts_{name}.json').read_text())
    with open(P100/f'dfs_input_{name}.txt') as f:
        first=f.readline().split(); nm=first[0]; d=int(first[1]); N=int(first[2]); NN=int(first[3])
        wt=np.array(f.readline().split(),dtype=np.int64)
        assert len(wt)==N
        z=np.zeros((N,d),dtype=np.int8)
        for i in range(N):
            z[i]=np.array(f.readline().split(),dtype=np.int8)
    Z=float(const['Z']); u=float(const['u'])
    q=(2.0*u**wt.astype(np.float64))/Z
    # sanity Z vs sum counts
    vals,cnts=np.unique(wt,return_counts=True)
    Zchk=1.0+float(sum(int(c)*u**int(w) for w,c in zip(vals,cnts)))
    print(name,'d',d,'N',N,'Z',Z,'Zchk',Zchk,'qsum',q.sum(),'1-1/Z',1-1/Z,flush=True)
    # coordinate p+ t=e_j
    pplus=[]
    for j in range(d):
        c=z[:,j].astype(np.int64)%7
        pplus.append(float(q[(c==1)|(c==6)].sum()))
    print(name,'coord p+',np.round(pplus,6),'max',max(pplus),'arg',int(np.argmax(pplus)),flush=True)
    np.savez_compressed(OUT/f'pairs_{name}.npz',z=z,wt=wt,q=q,d=d,N=N,Z=Z,u=u)
    rep[name]=dict(d=d,N=N,NN=NN,Z=Z,qsum=float(q.sum()),coord_pplus=pplus,coord_max=float(max(pplus)),coord_argmax=int(np.argmax(pplus)),wt_counts={int(a):int(b) for a,b in zip(vals,cnts)})
    print(name,'sec',round(time.time()-t0,2),flush=True)
(OUT/'01_prep.json').write_text(json.dumps(dict(pstar=pstar,pstar_bad=1-pstar,rep=rep),indent=1))
