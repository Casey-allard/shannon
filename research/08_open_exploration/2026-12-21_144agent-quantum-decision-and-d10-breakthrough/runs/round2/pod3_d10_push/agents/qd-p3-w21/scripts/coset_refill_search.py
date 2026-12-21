"""Block/fiber mutation search on the d=10 M=134753 witness:
exact small-allowed-coset MIS refills + FFT translation search for known 367-codes
inside every allowed coset mask, plus heuristic local search on sampled large masks."""
import json, sys, time, itertools
from pathlib import Path
from collections import Counter, defaultdict
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; LOG=HERE.parent/'logs'
sys.path.insert(0,str(HERE))
from d10lib import Fibers, build_nb5, key_to_coords, coord_to_key, N5CELLS, load_witness

CAMP=HERE.parents[5]
WITNESS=CAMP/'runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json'
CANON5=CAMP.parent/'2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents/lq-p3-w09/witness_d5_M367_canonicalPS.json'
SEED5=CAMP/'seeds/d5_M367.txt'

def parse_seed_txt(p):
    pts=[]
    for line in open(p):
        s=line.strip()
        if s and not s.startswith('#'): pts.append(tuple(int(x) for x in s.split()))
    return np.array(pts,dtype=np.int32)

def nbr_mask_of_keys(keys, NB5):
    return None

def alpha_bb(adj):
    n=len(adj); best=0
    def rec(cand,cur):
        nonlocal best
        if cur+cand.bit_count()<=best: return
        if cand==0:
            if cur>best: best=cur
            return
        c=cand; v=-1; md=-1
        while c:
            lb=c&-c; i=lb.bit_length()-1
            d=(adj[i]&cand).bit_count()
            if d>md: md=d; v=i
            c^=lb
        rec(cand & ~adj[v] & ~(1<<v), cur+1)
        rec(cand & ~(1<<v), cur)
    rec((1<<n)-1,0)
    return best

def exact_mis_small(coords, d=5):
    """coords: (n,5) ints; exact alpha and one witness via B&B on conflict graph."""
    n=len(coords)
    if n==0: return 0, []
    c=np.asarray(coords,dtype=np.int16)
    adj=[0]*n
    for i in range(n):
        diff=np.abs(c[i+1:]-c[i]); diff=np.minimum(diff,7-diff)
        m=(diff<=1).all(axis=1)
        for j in np.flatnonzero(m):
            jj=i+1+int(j); adj[i]|=1<<jj; adj[jj]|=1<<i
    best=[0,[]]
    def rec(cand,cur):
        if len(cur)+cand.bit_count()<=best[0]: return
        if cand==0:
            if len(cur)>best[0]: best[0]=len(cur); best[1]=list(cur)
            return
        # greedy coloring bound simple: skip
        c=cand; v=-1; md=-1
        while c:
            lb=c&-c; i=lb.bit_length()-1
            d=(adj[i]&cand).bit_count()
            if d>md: md=d; v=i
            c^=lb
        rec(cand & ~adj[v] & ~(1<<v), cur+[v])
        rec(cand & ~(1<<v), cur)
    rec((1<<n)-1,[])
    return best[0], best[1]

def fft_best_translation(allowed, code_keys, code_coords):
    """max over translations t in Z7^5 of |(code+t) cap allowed| via 5D FFT."""
    A=np.zeros((7,)*5,dtype=np.float64)
    # allowed is flat C-order bool array consistent with key_to_coords/coord_to_key? 
    # coord_to_key uses powers 7^4..7^0 = C-order reshape((7,7,7,7,5)) flatten; yes reshape(7^5) matches.
    A.reshape(-1)[:]=allowed.astype(np.float64)
    C=np.zeros((7,)*5,dtype=np.float64)
    for p in code_coords:
        C[tuple(p)]+=1.0
    # correlation hits[t] = sum_c A[c+t]? choose sign carefully: np.fft ifft(fft(A)*conj(fft(C))) gives sum_c A[t+c]
    F=np.fft.ifftn(np.fft.fftn(A)*np.conj(np.fft.fftn(C))).real
    idx=np.unravel_index(np.argmax(F),F.shape)
    return int(round(F[idx])), idx

def heuristic_mis_allowed(allowed, NB5, restarts=3, seed=0, target=None):
    """Randomized greedy + 1-swap local search MIS in C7^5 on allowed mask.
    Returns best size found (exact independence by construction)."""
    rng=np.random.default_rng(seed)
    allowed_keys=np.flatnonzero(allowed).astype(np.int32)
    # conflict adjacency for allowed keys using NB5 (243 neighbors)
    # local map key->local index
    loc={int(k):i for i,k in enumerate(allowed_keys)}
    adj=[0]*len(allowed_keys)
    for i,k in enumerate(allowed_keys):
        nb=NB5[int(k)]
        m=0
        for q in nb:
            j=loc.get(int(q))
            if j is not None and j!=i: m|=1<<j
        adj[i]=m
    best=0; bestsel=[]
    n=len(allowed_keys)
    for r in range(restarts):
        # greedy randomized: repeatedly pick vertex with min conflict degree among remaining
        cand=(1<<n)-1; sel=[]
        while cand:
            # sample up to 64 vertices from cand, choose one with min degree in cand
            cs=[]; c=cand
            while c and len(cs)<64:
                lb=c&-c; cs.append(lb.bit_length()-1); c^=lb
            if not cs: break
            degs=[(adj[v]&cand).bit_count() for v in cs]
            # randomized among min degree
            md=min(degs); choices=[v for v,d in zip(cs,degs) if d==md]
            v=choices[int(rng.integers(len(choices)))]
            sel.append(v); cand &= ~adj[v] & ~(1<<v)
        # 1-swap improvement: try replace one selected by >=2 non-selected? use simple 2-for-1 check via cavity
        improved=True
        sel_set=set(sel)
        while improved:
            improved=False
            selmask=0
            for v in sel_set: selmask|=1<<v
            # candidates not selected and not adjacent to any selected: add if exists (shouldn't after greedy max? could)
            for v in range(n):
                if v in sel_set: continue
                if (adj[v]&selmask)==0:
                    sel_set.add(v); selmask|=1<<v; improved=True
            # try remove one selected u, then find >=2 mutually nonadjacent vertices not adjacent to remaining
            for u in list(sel_set):
                rem=selmask & ~(1<<u)
                free=0
                # free vertices: not in sel_set, not adjacent to rem; candidates adjacent only u
                # iterate bits of complement not needed; use allowed not in sel and (adj & rem)==0
                free=[v for v in range(n) if v not in sel_set and (adj[v]&rem)==0 and v!=u]
                # find if free has 2 nonadjacent -> gain
                found=None
                for ii in range(len(free)):
                    a=free[ii]
                    for jj in range(ii+1,len(free)):
                        b=free[jj]
                        if not ((adj[a]>>b)&1):
                            found=(a,b); break
                    if found: break
                if found:
                    sel_set.remove(u); sel_set.update(found); improved=True; break
        if len(sel_set)>best:
            best=len(sel_set); bestsel=sorted(sel_set)
            if target is not None and best>=target: return best, [int(allowed_keys[i]) for i in bestsel]
    return best, [int(allowed_keys[i]) for i in bestsel]

def main():
    pts,obj=load_witness(WITNESS)
    nb=build_nb5()
    fb=Fibers(pts,nb)
    assert fb.exact_independent()
    allow,sizes=fb.allowed_by_coset()
    rep={"witness_M":fb.M,"nrows":fb.nrows,"fiber_hist":fb.histogram(),
         "allowed_size_hist":{int(a):int(b) for a,b in zip(*np.unique(sizes,return_counts=True))}}
    # libraries
    canon=np.array(json.loads(Path(CANON5).read_text())['points'],dtype=np.int32)
    seed=parse_seed_txt(SEED5)
    print("canon5",canon.shape,"seed5",seed.shape,flush=True)
    rep["libraries"]={"canon5_M":len(canon),"seed5_M":len(seed)}
    # exact small cosets:
    small=[]; big=[]
    for r in range(fb.nrows):
        if sizes[r] <= 64: small.append(r)
        else: big.append(r)
    print("small cosets",len(small),"big",len(big),flush=True)
    exact_results=[]
    t0=time.time(); gains=[]
    for r in small:
        A=allow[r]; ys=np.flatnonzero(A)
        coords=key_to_coords(ys)
        al,sel=exact_mis_small(coords,5)
        cur=int(fb.counts[r])
        exact_results.append({"row":r,"prefix":int(fb.prefixes[r]),"fiber_size":cur,"allowed_size":int(sizes[r]),"alpha_allowed":int(al)})
        if al>cur:
            gains.append({"row":r,"prefix":int(fb.prefixes[r]),"old":cur,"new":int(al),"sel_keys":ys[sel].tolist()})
    print("small exact done",time.time()-t0,"gains",len(gains),"alpha>cur",sum(1 for x in exact_results if x['alpha_allowed']>x['fiber_size']),flush=True)
    rep["small_exact_summary"]={"checked":len(exact_results),"gains":len(gains),
        "alpha_minus_old_hist":{int(k):int(v) for k,v in zip(*np.unique([x['alpha_allowed']-x['fiber_size'] for x in exact_results],return_counts=True))}}
    rep["small_gains"]=gains
    (OUT/"coset_small_exact.json").write_text(json.dumps(rep,indent=1))
    # FFT translation containment test for known 367-codes on all big cosets
    fft_results=[]
    best_hits={"canon5":0,"seed5":0}
    full_fit=[]
    t0=time.time()
    for r in big:
        A=allow[r]
        for name,code in (("canon5",canon),("seed5",seed)):
            hits,shift=fft_best_translation(A,None,code)
            if hits>best_hits[name]: best_hits[name]=hits
            if hits==len(code):
                full_fit.append({"row":r,"prefix":int(fb.prefixes[r]),"old":int(fb.counts[r]),"code":name,"shift":[int(x) for x in shift],"hits":hits})
        if r%50==0: print("fft progress",r,"time",time.time()-t0,flush=True)
    rep["fft_known367"]={"big_cosets":len(big),"best_hits_max":best_hits,"full_fits":full_fit,"time_s":round(time.time()-t0,1)}
    print("FFT done",rep["fft_known367"],flush=True)
    (OUT/"coset_small_exact.json").write_text(json.dumps(rep,indent=1))
    # heuristic MIS on sampled large cosets per (fiber_size,allowed_size) group
    groups=defaultdict(list)
    for r in big: groups[(int(fb.counts[r]),int(sizes[r]))].append(r)
    heur=[]
    for key,rs in sorted(groups.items()):
        sample=rs[:2]
        for r in sample:
            A=allow[r]
            t1=time.time()
            best,sel=heuristic_mis_allowed(A,nb,restarts=2,seed=12345+int(r))
            cur=int(fb.counts[r])
            heur.append({"row":r,"prefix":int(fb.prefixes[r]),"fiber_size":cur,"allowed_size":int(sizes[r]),
                         "heuristic_best":int(best),"gain":int(best-cur),"time_s":round(time.time()-t1,1)})
            print("heur",heur[-1],flush=True)
    rep["heuristic_sampled_large"]=heur
    rep["invor"]=None
    (OUT/"coset_small_exact.json").write_text(json.dumps(rep,indent=1))
    print("BEST GAIN SMALL",len(gains),"full_fit",len(full_fit),"heur positives",sum(1 for h in heur if h['gain']>0))

if __name__=='__main__':
    main()
