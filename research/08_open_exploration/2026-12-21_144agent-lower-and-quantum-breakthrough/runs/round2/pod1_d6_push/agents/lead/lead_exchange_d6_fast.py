#!/usr/bin/env python3
"""Fast exact local exchange scan around Round-2 d6 M=1120 (1-for-2, 2-for-3)."""
import itertools, json
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
D=6; N=7**D
POWERS=7**np.arange(D-1,-1,-1,dtype=np.int64)
OFFS=np.array([o for o in itertools.product((-1,0,1),repeat=D) if any(o)],dtype=np.int16)
COORDS=np.indices((7,)*D).reshape(D,-1).T.astype(np.int16)
def enc(a): return (np.asarray(a,dtype=np.int64)*POWERS).sum(axis=1)
def nbr(i):
    sh=(COORDS[i]+OFFS)%7
    return (sh.astype(np.int64)*POWERS).sum(axis=1).astype(np.int32)
with open(HERE.parents[1]/"START_d6_M1120.json") as f: W=json.load(f)
pts=[tuple(int(x) for x in p) for p in W["points"]]
pt_idx=enc(pts)
occ=np.zeros(N,dtype=bool); occ[pt_idx]=True
g=occ.astype(np.int16).reshape((7,)*D)
for ax in range(D): g=g+np.roll(g,1,axis=ax)+np.roll(g,-1,axis=ax)
f=g.reshape(-1)-occ.astype(np.int16)
unocc=~occ
vals,counts=np.unique(f[unocc],return_counts=True)
print("M",len(pts),"unoccupied min f",int(vals.min()),"max",int(vals.max()),"f hist<=6:",{int(v):int(c) for v,c in zip(vals,counts) if v<=6},flush=True)
cand_idx=np.flatnonzero(unocc & (f<=4))
by_bs={}
for x in cand_idx:
    ns=nbr(int(x)); bl=tuple(sorted(int(i) for i in ns if occ[i]))
    by_bs.setdefault(bl,[]).append(int(x))
print("candidates f<=4:",len(cand_idx),"blocker sets:",len(by_bs),"by len:",{k:sum(1 for b in by_bs if len(b)==k) for k in range(1,5)},flush=True)
single={b[0]:v for b,v in by_bs.items() if len(b)==1}
pair={b:v for b,v in by_bs.items() if len(b)==2}
pt_pos={int(i):j for j,i in enumerate(pt_idx)}
def compatible(ia,ib):
    diff=np.abs(COORDS[ia].astype(np.int16)-COORDS[ib].astype(np.int16))
    return bool(np.any(np.minimum(diff,7-diff)>=2))
def find_mis(pool,need):
    n=len(pool)
    if n<need: return None
    coords=COORDS[pool].astype(np.int16)
    compat=np.ones((n,n),dtype=bool)
    for i in range(n):
        diff=np.abs(coords[i]-coords)
        compat[i]=np.any(np.minimum(diff,7-diff)>=2,axis=1)
    order=sorted(range(n),key=lambda i:-int(compat[i].sum()))
    cp=compat[np.ix_(order,order)]
    def dfs(start,chosen):
        if len(chosen)>=need:
            return [pool[order[i]] for i in chosen]
        for i in range(start,n):
            if all(cp[i,j] for j in chosen):
                chosen.append(i); r=dfs(i+1,chosen)
                if r is not None: return r
                chosen.pop()
        return None
    return dfs(0,[])
# 1-for-2: release occupied p, pool = singletons blocked by p + p itself
f1=[]
for p,cands in single.items():
    pool=sorted(set(cands+[int(p)]))
    r=find_mis(pool,2)
    if r: f1.append((int(p),r)); print("1-for-2:",p,r,flush=True)
print("1-for-2 improvements:",len(f1),flush=True)
# 2-for-3: release pair R={a,b}; pool includes singles blocked by a/b, pairs blocked by {a,b}, and a,b
S=len(single)
print("single keys:",S,"pair keys:",len(pair),flush=True)
Rs=set(pair.keys())
sk=list(single.keys())
for a,b in itertools.combinations(sk,2): Rs.add(tuple(sorted((a,b))))
print("candidate release pairs:",len(Rs),flush=True)
f2=[]; checked=0
for R in Rs:
    a,b=R
    c=len(single.get(a,[]))+len(single.get(b,[]))+len(pair.get((a,b),[]))
    if c<2: continue
    pool=sorted(set(single.get(a,[])+single.get(b,[])+pair.get((a,b),[])+[int(a),int(b)]))
    checked+=1
    r=find_mis(pool,3)
    if r:
        f2.append((R,r)); print("2-for-3:",R,r,flush=True)
print("2-for-3 checked:",checked,"improvements:",len(f2),flush=True)
out={"M":len(pts),"unoccupied_f_hist_le6":{str(int(v)):int(c) for v,c in zip(vals,counts) if v<=6},
 "candidates_f_le4":len(cand_idx),"blocker_sets_by_len":{str(k):sum(1 for b in by_bs if len(b)==k) for k in range(1,5)},
 "improvements_1_for_2":len(f1),"improvements_2_for_3":len(f2),
 "examples_1":[[int(p),list(map(int,r))] for p,r in f1[:5]],
 "examples_2":[[list(map(int,R)),list(map(int,r))] for R,r in f2[:5]]}
with open(HERE/"lead_exchange_d6_fast_output.json","w") as f: json.dump(out,f,indent=2); f.write("\n")
