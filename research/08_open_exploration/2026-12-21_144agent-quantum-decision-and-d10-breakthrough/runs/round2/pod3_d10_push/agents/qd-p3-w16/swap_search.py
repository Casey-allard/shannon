#!/usr/bin/env python3
"""Exact/tight local set-packing optimization inside allowed masks.

For each unique allowed-mask group representative coset:
  S = current fiber (independent, subset of allowed M).
  For each y in M\\S compute blockers B(y) = {s in S: y~s}.
  A replacement of R subset S by an independent set P subset {y: B(y) subset R}
  yields gain |P|-|R|.
Runs:
  * exact r=2 scan over every blocker pair key;
  * r=3 candidate unions of blocker sets (<=3);
  * randomized LNS / local search for larger R.
Any positive gain gives a valid replacement for that coset; the corresponding
witness-level improvement is checked separately after master compatibility.
"""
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
# unique allowed masks/groups
mask_groups={}
for i in range(len(used)):
    mask_groups.setdefault(allowed_arr[i].tobytes(),[]).append(i)
groups=sorted(mask_groups.values(),key=lambda v:-len(v))

def build_blocker_map(S, M, k):
    """S sorted array of y indices length k; M bool allowed mask.
    Returns dict blocker_tuple(s positions in S)-> list of y, and blockers per y."""
    pos={int(y):i for i,y in enumerate(S)}
    Sset=set(int(y) for y in S)
    bl={}  # y -> list of positions
    out=[]
    Sdig=dec(S)
    for j in range(k):
        nb=enc((Sdig[j][None,:]+OFFS5)%7)
        nb=nb[M[nb]]
        for y in nb.tolist():
            if y in Sset: continue
            bl.setdefault(y,[]).append(j)
    # every allowed point must have >=1 blocker (checked global maximality)
    bmap={}
    for y,lst in bl.items():
        key=tuple(sorted(lst)); bmap.setdefault(key,[]).append(y)
    return bmap, bl

def pool_for_R(bmap, R):
    """all outside allowed points whose blocker set is subset of R"""
    out=[]
    R=tuple(sorted(R))
    # iterate all subsets of R of size>=1 that are keys in bmap
    for r in range(1,len(R)+1):
        for sub in itertools.combinations(R,r):
            if sub in bmap: out.extend(bmap[sub])
    return out

def conf_matrix(points):
    if len(points)==0: return np.zeros((0,0),dtype=bool)
    arr=dec(np.asarray(points,dtype=np.int64))
    n=len(points); adj=np.zeros(n,dtype=object)
    for i in range(n):
        if i+1<n:
            diff=np.abs(arr[i+1:]-arr[i]); diff=np.minimum(diff,7-diff)
            bad=np.flatnonzero(np.all(diff<=1,axis=1))
            for j in bad: adj[i]|=(1<<(i+1+int(j)))
    # symmetric
    for i in range(n):
        m=adj[i]
        while m:
            low=m&-m; j=low.bit_length()-1; m^=low; adj[j]|=1<<i
    return adj

def max_is_bitset(points, target=None):
    """Exact max independent set on small pool using memoized branch&bound.
    If target given, stop once an IS of size >=target is found (returns it)."""
    n=len(points)
    if n==0: return []
    adj=conf_matrix(points)
    allmask=(1<<n)-1
    best=[0,0]
    import functools
    memo={}
    def rec(avail, cur):
        if cur.bit_count()+avail.bit_count() <= best[0]: return
        if target is not None and cur.bit_count()>=target:
            best[0]=cur.bit_count(); best[1]=cur; return
        if avail==0:
            if cur.bit_count()>best[0]: best[0]=cur.bit_count(); best[1]=cur
            return
        # choose vertex with max degree in avail
        m=avail; v=-1; md=-1
        while m:
            low=m&-m; i=low.bit_length()-1; m^=low
            d=(adj[i]&avail).bit_count()
            if d>md: md=d; v=i
        bit=1<<v
        # include v
        rec(avail & ~bit & ~adj[v], cur|bit)
        if target is not None and best[0]>=target: return
        # exclude v
        rec(avail & ~bit, cur)
    rec(allmask,0)
    chosen=[i for i in range(n) if best[1]>>i&1]
    return [int(points[i]) for i in chosen]

res={'groups':[]}
for gi,idxs in enumerate(groups):
    i0=idxs[0]; k=int(counts[i0]); S=np.sort(flat[offs[i0]:offs[i0+1]]); M=allowed_arr[i0]
    if k<300: continue
    t0=time.time()
    bmap, bl=build_blocker_map(S,M,k)
    keys_by_size={}
    for key,lst in bmap.items(): keys_by_size.setdefault(len(key),[]).append((key,len(lst)))
    print('group',gi,'ncosets',len(idxs),'k',k,'allowed',int(M.sum()),'bmap keys',len(bmap),
          'size hist',{s:len(v) for s,v in sorted(keys_by_size.items())},'time',round(time.time()-t0,2),flush=True)
    group_res={'group':gi,'ncosets':len(idxs),'k':k,'allowed':int(M.sum()),
               'bmap_size_hist':{str(s):len(v) for s,v in sorted(keys_by_size.items())},
               'r2_gains':[],'r3_gains':[],'lns_gains':[]}
    # r=2 exact: for each key len2, pool = points with blockers subset key
    for key,lst in keys_by_size.get(2,[]):
        # pool includes blocker1 points subset key too
        pool=pool_for_R(bmap,key)
        if len(pool)>2:
            # quick: target 3
            got=max_is_bitset(pool,target=3)
            if len(got)>=3:
                group_res['r2_gains'].append({'R':list(key),'pool':len(pool),'gain':len(got)-2,'chosen_sample':got[:10]})
    # r=3: candidate R = union of two blocker sets of sizes 2/3/1 whose union size<=3 (or key len3)
    cand_R=set()
    small_keys=[key for key in bmap.keys() if len(key)<=3]
    for key in small_keys:
        if len(key)==3: cand_R.add(key)
    # unions of a len2 key with blocker of another point that lies in S near; generate unions of len2 keys sharing one element
    len2=[key for key in small_keys if len(key)==2]
    for a_i in range(len(len2)):
        a=len2[a_i]
        for b in len2[a_i+1:]:
            u=tuple(sorted(set(a)|set(b)))
            if len(u)==3: cand_R.add(u)
    # also union len1 & len2
    len1=[key for key in small_keys if len(key)==1]
    for a in len1:
        for b in len2:
            u=tuple(sorted(set(a)|set(b)))
            if len(u)<=3: cand_R.add(u)
    print('  r2 candidate pools',sum(1 for k2,_ in keys_by_size.get(2,[]) if len(pool_for_R(bmap,k2))>2),'r3 cand keys',len(cand_R),flush=True)
    for R in cand_R:
        pool=pool_for_R(bmap,R)
        if len(pool)>=4:
            got=max_is_bitset(pool,target=4)
            if len(got)>=4:
                group_res['r3_gains'].append({'R':list(R),'pool':len(pool),'gain':len(got)-3})
    print('  r2 gains',len(group_res['r2_gains']),'r3 gains',len(group_res['r3_gains']),'time',round(time.time()-t0,2),flush=True)
    res['groups'].append(group_res)
    with open(RD/'swap_search_results.json','w') as f: json.dump(res,f,indent=1)
print('done')
