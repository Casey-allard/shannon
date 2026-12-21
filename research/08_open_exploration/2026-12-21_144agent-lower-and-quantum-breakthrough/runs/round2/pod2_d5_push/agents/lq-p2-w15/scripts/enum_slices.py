#!/usr/bin/env python3
"""Enumerate multiple maximum independent sets in each slice allowed region.

Given seed slice neighbours, U_i = vertices non-confusable with S_{i-1} and
S_{i+1}.  Each S_i' subset U_i independent in C7^4 is compatible with the
fixed seed neighbours.  Max size is fixed (= seed slice size, verified by
slice_mis.py).  Enumerate alternative maximum sets via no-good cuts.
"""
import sys, json, time, argparse
from pathlib import Path
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix, vstack, csr_matrix
sys.path.insert(0, str(Path(__file__).resolve().parent))
import slab_reopt as sr

def enum_slice(allow_mask, target_size, max_solutions=40, per_solve_time=3.0, seed_known=None):
    idx = sr.bits(allow_mask)
    n = len(idx)
    pos = {v:k for k,v in enumerate(idx)}
    rows=[]; cols=[]; data=[]; r=0
    for j, v in enumerate(idx):
        m = sr.CONF[v] & allow_mask
        m &= ~((1 << (v+1)) - 1)
        while m:
            lsb=m&-m; w=lsb.bit_length()-1
            rows += [r,r]; cols += [j,pos[w]]; data += [1.0,1.0]
            r+=1; m^=lsb
    A_edge = coo_matrix((data,(rows,cols)), shape=(r,n)).tocsr()
    cuts=[]  # list of (sum over solution <= target_size-1)
    sols=[]
    t0=time.time()
    for it in range(max_solutions):
        mats=[LinearConstraint(A_edge, -np.inf, np.ones(r))] if r>0 else []
        if cuts:
            C=coo_matrix((np.ones(len(cuts)*target_size),
                          (np.repeat(np.arange(len(cuts)), target_size),
                           np.concatenate([np.array(c) for c in cuts]))),
                         shape=(len(cuts), n)).tocsr()
            mats.append(LinearConstraint(C, -np.inf, np.full(len(cuts), target_size-1)))
        res=milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0,1),
                 constraints=mats, options={"time_limit": per_solve_time, "mip_rel_gap":0.0})
        if res.x is None:
            return sols, {"status":res.message, "n":n, "edge_rows":r, "seconds":round(time.time()-t0,2)}
        chosen=[j for j in range(n) if res.x[j] > 0.5]
        if len(chosen) < target_size:
            return sols, {"status":"no more of target size: got "+str(len(chosen)), "n":n, "edge_rows":r, "seconds":round(time.time()-t0,2)}
        sols.append([ idx[j] for j in chosen ])
        cuts.append(chosen)
        if time.time()-t0 > per_solve_time*max_solutions: break
    return sols, {"status":"cap reached", "n":n, "edge_rows":r, "seconds":round(time.time()-t0,2)}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--max-solutions", type=int, default=60)
    ap.add_argument("--per-solve-time", type=float, default=3.0)
    ap.add_argument("--out", default="logs/alt_slices.json")
    args=ap.parse_args()
    pts=sr.pe.load_points_txt(str(sr.CAMPAIGN/"seeds"/"d5_M367.txt"),5)
    S=sr.slices_of(pts)
    ALL=sr.ALL
    pools={}
    meta={}
    for i in range(7):
        allow = ALL
        for p in S[(i-1)%7]+S[(i+1)%7]:
            allow &= ~sr.CONF[sr.vid(p)]
        target=len(S[i])
        sols, st = enum_slice(allow, target, max_solutions=args.max_solutions, per_solve_time=args.per_solve_time)
        # include original seed slice (should be one of them)
        pts_sets=[]
        seen=set()
        for sol in sols:
            key=tuple(sorted(sol))
            if key in seen: continue
            seen.add(key)
            pts_sets.append([[int(x) for x in sr.coords4[v]] for v in sorted(sol)])
        keyorig=tuple(sorted(sr.vid(p) for p in S[i]))
        if keyorig not in seen:
            pts_sets.insert(0, [list(p) for p in S[i]])
        pools[i]=pts_sets
        meta[i]={"target":target,"n_found":len(pts_sets),"status":st}
        print("slice",i,"target",target,"found",len(pts_sets),"meta",st, flush=True)
    out={"slice_sizes":[len(s) for s in S],"pools":{str(k):v for k,v in pools.items()},"meta":{str(k):v for k,v in meta.items()}}
    (sr.AGENT/args.out).write_text(json.dumps(out)+"\n")
    print("wrote",sr.AGENT/args.out)

if __name__=="__main__": main()
