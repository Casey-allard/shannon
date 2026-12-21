#!/usr/bin/env python3
"""Probe the cyclic subspace/dimension inequality for the Gap strip.

Subspace problem (uniform-H reduction, prior R2-B):
  R_i^b <= C^d, i=1..m, b in Z7,
  R_i^b orthogonal R_j^{b'} for i != j and |b-b'|_cyc <= 1.
  V_i = span_b R_i^b.  Claim/conjecture: sum_i dim V_i <= 3 d.

We test rank-1 pieces per (i,b) (frames), minimizing the forbidden-pair
orthogonality penalty by Riemannian gradient on Stiefel frames.
"""
from __future__ import annotations
import json, sys, time
import numpy as np

def project_stiefel(Y):
    U, _, Vt = np.linalg.svd(Y, full_matrices=False)
    return U @ Vt

def make_pairs(active, n):
    pairs = []
    for a in range(len(active)):
        i, b = active[a][0], active[a][1]
        for c in range(a+1, len(active)):
            j, bp = active[c][0], active[c][1]
            if i == j:
                continue
            dist = min((b-bp) % n, (bp-b) % n)
            if dist <= 1:
                pairs.append((a, c))
    return pairs

def optimize(frames, pairs, iters=3000, lr=0.6, seed=0):
    rng = np.random.default_rng(seed)
    cur = []
    for F in frames:
        r = F.shape[1]
        if r == 0:
            cur.append(F.copy())
        else:
            Z = rng.standard_normal(F.shape) + 1j*rng.standard_normal(F.shape)
            cur.append(project_stiefel(Z))
    # simple Riemannian gradient with Armijo-ish fixed step decay
    best = (1e99, [F.copy() for F in cur])
    lr_cur = lr
    for it in range(iters):
        val = 0.0
        grad = [np.zeros_like(F) for F in cur]
        for a,b in pairs:
            Fa, Fb = cur[a], cur[b]
            if Fa.shape[1]==0 or Fb.shape[1]==0:
                continue
            M = Fa.conj().T @ Fb
            z = float(np.sum(np.abs(M)**2))
            val += z
            grad[a] += 2.0 * (Fb @ M.conj().T)
            grad[b] += 2.0 * (Fa @ M)
        if val < best[0]:
            best = (val, [F.copy() for F in cur])
        if val < 1e-28:
            break
        new = []
        for F,G in zip(cur,grad):
            if F.shape[1]==0:
                new.append(F); continue
            M = F.conj().T @ G
            Ms = 0.5*(M+M.conj().T)
            Gt = G - F @ Ms
            new.append(project_stiefel(F - lr_cur*Gt))
        cur = new
        if it % 300 == 299:
            lr_cur *= 0.65
    return best

def span_dims(active, frames, m, d, tol=1e-7):
    dims=[]
    for i in range(m):
        fs=[frames[k] for k,(ii,b) in enumerate(active) if ii==i and frames[k].shape[1]>0]
        if not fs:
            dims.append(0); continue
        M=np.concatenate(fs,axis=1)
        sv=np.linalg.svd(M,compute_uv=False)
        dims.append(int(np.sum(sv>tol)))
    return dims

def random_binary_pattern(n, m, d, rng, cols_target=None):
    # active slots (i,b,rank=1) with column sum <= d
    active=[]
    for b in range(n):
        perm=rng.permutation(m)
        k=int(rng.integers(1,min(d,m)+1))
        for i in perm[:k]:
            active.append((int(i), b))
    return active

def main():
    n=7
    out={}
    t0=time.time()
    for d,m in [(3,4),(3,5),(4,4)]:
        rng=np.random.default_rng(20261221+d*100+m)
        best=[]
        trials=0
        max_trials=40
        while trials<max_trials and time.time()-t0<170:
            active=random_binary_pattern(n,m,d,rng)
            # quick filter: each message active >=2 columns to have chance span>=2
            cnt={i:0 for i in range(m)}
            for i,b in active: cnt[i]+=1
            if max(cnt.values())<2: continue
            if sum(min(d,cnt[i]) for i in range(m))<=3*d: continue
            rank=1
            frames=[np.zeros((d,1),complex) for _ in active]
            pairs=make_pairs(active,n)
            bestval=1e99; bestframes=None
            for rest in range(2):
                val,fs=optimize(frames,pairs,iters=1200,lr=0.7,seed=100*trials+rest)
                if val<bestval: bestval=val; bestframes=fs
                if bestval<1e-18: break
            dims=span_dims(active,bestframes,m,d) if bestval<1e-14 else None
            rec={"trial":trials,"loss":float(bestval),"active":[[int(i),int(b)] for i,b in active],
                 "span_dims":dims,"sum_dims":None if dims is None else int(sum(dims))}
            best.append(rec)
            if dims is not None and sum(dims)>3*d:
                print("FOUND CANDIDATE",json.dumps(rec),flush=True)
            trials+=1
        feasible=[r for r in best if r["span_dims"] is not None]
        out[f"d{d}_m{m}"]={"trials":trials,"feasible_count":len(feasible),
            "max_sum_dims_feasible":max((r["sum_dims"] for r in feasible),default=0),
            "records":best}
        print(f"d={d} m={m} trials={trials} feasible={len(feasible)} max={out[f'd{d}_m{m}']['max_sum_dims_feasible']}",flush=True)
    return out

if __name__=="__main__":
    out=main()
    outp=sys.argv[1] if len(sys.argv)>1 else "outputs/probe_subspaces.json"
    with open(outp,"w") as f: json.dump(out,f,indent=1)
    print("wrote",outp)
