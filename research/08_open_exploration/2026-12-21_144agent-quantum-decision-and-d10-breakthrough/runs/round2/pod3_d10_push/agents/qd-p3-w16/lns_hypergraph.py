#!/usr/bin/env python3
"""Targeted hypergraph LNS for improving a fiber inside its allowed mask.

For current fiber S and blocker map bmap: choose a small set of outside points
Y0 with small blocker sets, let R = union of their blockers; pool all outside
points with blockers subset R; find an independent subset Y of pool.  If
|Y|-|R|>0, replace R by Y (strict improvement).  Randomized repeated trials
target small unions of blocker hyperedges."""
from pathlib import Path
import itertools,json,random,sys,time
import numpy as np
RD=Path(__file__).resolve().parent; N=16807
POW=np.array([7**k for k in range(5)],dtype=np.int64)
OFFS5=np.array(list(itertools.product((-1,0,1),repeat=5)),dtype=np.int64)
def dec(idx): return np.stack([(idx//(7**k))%7 for k in range(5)],axis=-1)
def enc(d): return (np.asarray(d,dtype=np.int64)*POW).sum(axis=-1)
z=np.load(RD/'structure_data.npz')
used=z['used']; counts=z['counts']; offs=z['fiber_offs']; flat=z['fiber_flat']; allowed_arr=np.unpackbits(z['allowed_packed'],axis=1).astype(bool)[:,:N]
mask_groups={}
for i in range(len(used)): mask_groups.setdefault(allowed_arr[i].tobytes(),[]).append(i)
groups=sorted(mask_groups.values(),key=lambda v:-len(v))

def build_blocker_map(S,M):
    k=len(S); posS={int(y):j for j,y in enumerate(S)}; Sset=set(posS)
    bl={}
    Sdig=dec(S)
    for j in range(k):
        nb=enc((Sdig[j][None,:]+OFFS5)%7); nb=nb[M[nb]]
        for y in nb.tolist():
            if y in Sset: continue
            bl.setdefault(y,[]).append(j)
    bmap={}
    for y,lst in bl.items():
        bmap.setdefault(tuple(sorted(lst)),[]).append(y)
    return bmap,bl

def conf_adj(points):
    n=len(points); arr=dec(np.asarray(points,dtype=np.int64)); adj=[0]*n
    for i in range(n):
        if i+1<n:
            diff=np.abs(arr[i+1:]-arr[i]); diff=np.minimum(diff,7-diff)
            bad=np.flatnonzero(np.all(diff<=1,axis=1))
            for j in bad:
                jj=i+1+int(j); adj[i]|=1<<jj; adj[jj]|=1<<i
    return adj

def greedy_is(points,adj,rng,tries=8):
    n=len(points); best=[]
    for t in range(tries):
        order=list(range(n))
        if t==0:
            order.sort(key=lambda i: adj[i].bit_count())
        else:
            rng.shuffle(order)
        sel=0; selmask=0
        for i in order:
            if not (adj[i]&selmask):
                sel|=1<<i; selmask|=adj[i]| (1<<i)
        idx=[i for i in range(n) if sel>>i&1]
        if len(idx)>len(best): best=idx
    return [int(points[i]) for i in best]

def run_group(gi,idxs,time_budget=25.0,rng_seed=0):
    i0=idxs[0]; k=int(counts[i0]); S=np.sort(flat[offs[i0]:offs[i0+1]]); M=allowed_arr[i0]
    bmap,bl=build_blocker_map(S,M)
    keys=list(bmap.keys())
    # candidate outside points with blocker count <= maxb
    small=[(key,bmap[key]) for key in keys if len(key)<=8]
    rng=random.Random(rng_seed)
    t0=time.time(); trials=0; best_gain=-10**9; best_move=None
    maxR=10
    while time.time()-t0 < time_budget:
        trials+=1
        # choose seed blockers: 1-4 random small keys, union
        chosen=[]
        R=set()
        nseed=rng.randint(1,4)
        for _ in range(nseed):
            # bias to small blocker count
            key,bys=rng.choice(small)
            nu=set(key)
            if len(R|nu)>maxR: continue
            R|=nu; chosen.extend(bys[:1])
        if not R: continue
        R=tuple(sorted(R))
        # pool: all outside points with blocker set subset R
        pool=[]
        for rr in range(1,len(R)+1):
            for sub in itertools.combinations(R,rr):
                if sub in bmap: pool.extend(bmap[sub])
        if len(pool)>400: pool=rng.sample(pool,400)
        # dedupe
        pool=list(dict.fromkeys(pool))
        if len(pool)<=len(R): continue
        adj=conf_adj(pool)
        Y=greedy_is(pool,adj,rng,tries=4)
        gain=len(Y)-len(R)
        if gain>best_gain:
            best_gain=gain; best_move={'R':list(R),'Y':Y,'gain':gain,'trial':trials,'pool':len(pool)}
            print(' group',gi,'k',k,'trial',trials,'new best gain',gain,'R',len(R),'pool',len(pool),'time',round(time.time()-t0,2),flush=True)
            if gain>0:
                return {'group':gi,'k':k,'found':True,'gain':gain,'move':best_move,'trials':trials,'seconds':round(time.time()-t0,2)}
    return {'group':gi,'k':k,'found':False,'best_gain_seen':best_gain,'best_move':best_move,'trials':trials,'seconds':round(time.time()-t0,2)}

if __name__=='__main__':
    out=[]
    budget=float(sys.argv[1]) if len(sys.argv)>1 else 15.0
    for gi,idxs in enumerate(groups):
        if int(counts[idxs[0]])<300: continue
        tag=('full' if int(counts[idxs[0]])==367 else 'k'+str(int(counts[idxs[0]])))
        print('=== group',gi,'ncosets',len(idxs),'k',int(counts[idxs[0]]),flush=True)
        r=run_group(gi,idxs,time_budget=budget,rng_seed=gi)
        out.append(r)
        with open(RD/'lns_hypergraph_results.json','w') as f: json.dump(out,f,indent=1)
    print('done',json.dumps(out)[:1000])
