"""Exhaustive k=1 (and k=2) blocker-set exchange analysis around d10 M=134753."""
import json, sys, time, itertools
from pathlib import Path
from collections import defaultdict, Counter
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
sys.path.insert(0,str(HERE))
from d10lib import Fibers, build_nb5, N5CELLS, key_to_coords, load_witness
from blocker_census import boxcnt5
CAMP=HERE.parents[5]
WITNESS=CAMP/'runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json'

def build_C(fb):
    bc=np.zeros((fb.nrows,N5CELLS),dtype=np.int16)
    for r in range(fb.nrows): bc[r]=boxcnt5(fb.fiber_ys[r])
    C=np.zeros((N5CELLS,N5CELLS),dtype=np.int16)
    for r in range(fb.nrows):
        row=bc[r]
        for t in fb.NB5[int(fb.prefixes[r])]:
            C[int(t)] += row
    return C

def alpha_bb_points(cells, d=10):
    n=len(cells)
    if n<=1: return n, list(range(n))
    coords=np.empty((n,d),dtype=np.int16)
    for i,k in enumerate(cells):
        x=k//N5CELLS; y=k%N5CELLS
        coords[i,:5]=key_to_coords(np.array([x]))[0]
        coords[i,5:]=key_to_coords(np.array([y]))[0]
    adj=[0]*n
    for i in range(n):
        diff=np.abs(coords[i+1:]-coords[i]); diff=np.minimum(diff,7-diff)
        m=(diff<=1).all(axis=1)
        for jj in np.flatnonzero(m):
            j=i+1+int(jj); adj[i]|=1<<j; adj[j]|=1<<i
    best=[0,[]]
    def rec(cand,cur):
        if len(cur)+cand.bit_count()<=best[0]: return
        if cand==0:
            if len(cur)>best[0]: best[0]=len(cur); best[1]=list(cur)
            return
        # pick max degree
        c=cand; v=-1; md=-1
        while c:
            lb=c&-c; i=lb.bit_length()-1; dd=(adj[i]&cand).bit_count()
            if dd>md: md=dd; v=i
            c^=lb
        rec(cand & ~adj[v] & ~(1<<v), cur+[v])
        rec(cand & ~(1<<v), cur)
    rec((1<<n)-1,[])
    return best[0], best[1]

def main():
    t0=time.time()
    pts,obj=load_witness(WITNESS)
    nb=build_nb5()
    fb=Fibers(pts,nb)
    fiber_sets=[set(int(y) for y in fb.fiber_ys[r]) for r in range(fb.nrows)]
    pref_to_row={int(p):i for i,p in enumerate(fb.prefixes)}
    nb_cache={}
    def nb_list(y):
        a=nb_cache.get(y)
        if a is None:
            a=[int(q) for q in nb[int(y)]]
            nb_cache[y]=a
        return a
    print("build C",flush=True)
    C=build_C(fb)
    print("C built",time.time()-t0,flush=True)
    res={"M":fb.M}
    # ---- k=1: private neighbours per blocker ----
    idx1=np.argwhere(C==1)
    idx1=idx1[~((C[idx1[:,0],idx1[:,1]]==1) & False)]  # keep all, filter occupied below
    # remove occupied points (their C=1 too)
    occ_keys=set((int(x)*N5CELLS+int(y)) for x,y in zip(fb.pref,fb.suff))
    cells1=[int(x)*N5CELLS+int(y) for x,y in idx1 if int(x)*N5CELLS+int(y) not in occ_keys]
    print("f=1 cells",len(cells1),time.time()-t0,flush=True)
    priv=defaultdict(list)
    for cell in cells1:
        x=cell//N5CELLS; y=cell%N5CELLS
        nbl=nb_list(y); found=None
        for q in nb[int(x)]:
            row=pref_to_row.get(int(q))
            if row is None: continue
            inter=fiber_sets[row].intersection(nbl)
            if inter:
                assert len(inter)==1, (cell,inter)
                yy=next(iter(inter))
                found=int(q)*N5CELLS+yy; break
        assert found is not None
        priv[found].append(cell)
    mult=Counter(len(v) for v in priv.values())
    print("private blockers",len(priv),"multiplicity",{int(k):int(v) for k,v in sorted(mult.items())},time.time()-t0,flush=True)
    gains=[]; maxalpha=1; alpha_dist=Counter()
    for r,cs in priv.items():
        if len(cs)==1:
            al=1; alpha_dist[1]+=1; continue
        al,sel=alpha_bb_points(cs)
        alpha_dist[int(al)]+=1
        if al>maxalpha: maxalpha=al
        if al>1:
            gains.append({"blocker":r,"blockers":cs,"alpha":int(al),"witness_cells":[cs[i] for i in sel]})
    print("k=1 done max_alpha",maxalpha,"alpha_dist",{int(k):int(v) for k,v in alpha_dist.items()},"gains",len(gains),flush=True)
    res["k1"]={"private_cells":len(cells1),"distinct_blockers":len(priv),
               "private_multiplicity_hist":{int(k):int(v) for k,v in sorted(mult.items())},
               "alpha_hist":{int(k):int(v) for k,v in sorted(alpha_dist.items())},"max_alpha":int(maxalpha),"gains_sample":gains[:3]}
    (OUT/"exact_low_swap_k1.json").write_text(json.dumps(res,indent=1))
    if gains:
        print("FOUND 1-SWAP GAIN",gains[0],flush=True)
    # ---- k=2: build blocker pairs for f=2 cells (if time) ----
    idx2=np.argwhere(C==2)
    cells2=[int(x)*N5CELLS+int(y) for x,y in idx2 if int(x)*N5CELLS+int(y) not in occ_keys]
    print("f=2 cells",len(cells2),time.time()-t0,flush=True)
    pair_cells=defaultdict(list)
    for ci,cell in enumerate(cells2):
        x=cell//N5CELLS; y=cell%N5CELLS; nbl=nb_list(y); found=[]
        for q in nb[int(x)]:
            row=pref_to_row.get(int(q))
            if row is None: continue
            inter=fiber_sets[row].intersection(nbl)
            for yy in inter:
                found.append(int(q)*N5CELLS+int(yy))
        assert len(found)==2, (cell,found)
        found.sort()
        pair_cells[(found[0],found[1])].append(cell)
        if (ci+1)%30000==0: print(" k2 scan",ci+1,time.time()-t0,flush=True)
    print("k2 blocker pairs",len(pair_cells),"pair cell multiplicity hist",{int(k):int(v) for k,v in sorted(Counter(len(v) for v in pair_cells.values()).items())},time.time()-t0,flush=True)
    # exact refill alpha for every blocker pair R: T = R union priv[r1] union priv[r2] union pair_cells[R]
    gains2=[]; adist=Counter(); maxa2=2; nontrivial=0
    for pi,((r1,r2),cs2) in enumerate(pair_cells.items()):
        T=[r1,r2]+priv.get(r1,[])+priv.get(r2,[])+cs2
        # dedup
        T=list(dict.fromkeys(T))
        if len(T)==3:
            al=2; adist[2]+=1; continue
        nontrivial+=1
        al,sel=alpha_bb_points(T)
        adist[int(al)]+=1
        if al>maxa2: maxa2=al
        if al>2:
            gains2.append({"R":[r1,r2],"T_size":len(T),"alpha":int(al),"witness_cells":[T[i] for i in sel]})
        if (pi+1)%20000==0: print(" k2 solve",pi+1,"nontriv",nontrivial,"maxa",maxa2,time.time()-t0,flush=True)
    print("k=2 done pairs",len(pair_cells),"nontrivial",nontrivial,"max_alpha",maxa2,"alpha_hist",{int(k):int(v) for k,v in sorted(adist.items())},"gains",len(gains2),flush=True)
    res["k2"]={"f2_cells":len(cells2),"blocker_pairs":len(pair_cells),"nontrivial_pairs":nontrivial,
               "alpha_hist":{int(k):int(v) for k,v in sorted(adist.items())},"max_alpha":int(maxa2),"gains_sample":gains2[:3]}
    (OUT/"exact_low_swap.json").write_text(json.dumps(res,indent=1))
    if gains2: print("FOUND 2-SWAP GAIN",gains2[0],flush=True)

if __name__=='__main__': main()
