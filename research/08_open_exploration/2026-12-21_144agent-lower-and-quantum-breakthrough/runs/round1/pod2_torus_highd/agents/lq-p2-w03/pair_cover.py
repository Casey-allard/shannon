#!/usr/bin/env python3
"""Exact 2-coordinate replacement search for the cyclic covering problem."""
import numpy as np, sys, time, json
from local_cover import build_cov, local_search, greedy_greedy
from cyc import eval_all, order_g

def uncovered_masks(cov, S, M):
    """bitmask over S of k NOT covered by coordinate g; array length M (g=0..M-1)."""
    masks=np.zeros(M,dtype=np.uint64)
    for idx,k in enumerate(S):
        masks |= (~cov[k,:]).astype(np.uint64) << np.uint64(idx)
    return masks

def pair_improve(M, cov, gs, cnt, verbose=True):
    """Try all coordinate pairs (i,j): replace (gs[i],gs[j]) by (a,b) covering S fully/minimally."""
    cur_un=int((cnt[1:]==0).sum())
    best=(cur_un, None)
    for i in range(7):
        for j in range(i+1,7):
            base=cnt-cov[:,gs[i]]-cov[:,gs[j]]
            base[0]=1
            S=np.nonzero(base==0)[0]
            if len(S)==0:
                # pair irrelevant, already covered; nothing to gain
                continue
            if len(S)>63:
                continue
            um=uncovered_masks(cov,S,M)
            um[0]=np.uint64((1<<len(S))-1)
            # for each a, look for b with disjoint uncovered mask
            found=None
            U=um[1:]
            for a in range(1,M):
                ua=um[a]
                hit=np.nonzero((U & ua)==0)[0]
                if hit.size:
                    found=(a, int(hit[0])+1)
                    break
            if found is not None:
                if verbose: print(f'  pair ({i},{j}) old ({gs[i]},{gs[j]}) -> {found} covers S (|S|={len(S)})',flush=True)
                return (i,j,found), True
            # else track best reduction by minimizing overlap popcount for a few candidates
            if verbose and len(S)<=80:
                pass
    return None, False

def main():
    import argparse
    ap=argparse.ArgumentParser()
    ap.add_argument('M',type=int)
    ap.add_argument('--trials',type=int,default=50)
    args=ap.parse_args()
    M=args.M; t=(2*M+6)//7
    rng=np.random.default_rng(int(sys.argv[0].__len__())+M)
    cov=build_cov(M,t)
    print(f'M={M} t={t} cov built',flush=True)
    t0=time.time()
    best=None
    from rand_greedy import rand_greedy
    for tr in range(args.trials):
        gs=rand_greedy(M,cov,t,rng,slack=int(rng.choice([0,1,2,3])))
        gs,un=local_search(M,cov,gs,verbose=False)
        res,ok=pair_improve(M,cov,gs,sum(cov[:,g].astype(np.int16) for g in gs).astype(np.int16),verbose=False)
        if ok:
            i,j,ab=res
            gs=list(gs); gs[i],gs[j]=ab
            gs,un=local_search(M,cov,gs,verbose=False)
            arr=eval_all(gs,M)
            print(f'trial {tr}: PAIR IMPROVED to uncovered {int((arr<t).sum())} gs={gs} min={int(arr.min())} order={order_g(gs,M)}',flush=True)
            if int((arr<t).sum())==0:
                json.dump({'M':M,'t':t,'g':[int(x) for x in gs],'min_cyc':int(arr.min()),'order':int(order_g(gs,M)),'kind':'cyclic_prime_pair'},open(f'candidate_M{M}.json','w'),indent=1)
                print('FOUND',M,gs,flush=True); return
        if tr%10==0:
            print(f'trial {tr} done best uncovered? time {time.time()-t0:.1f}',flush=True)
    print('done no hit',flush=True)

if __name__=='__main__': main()
