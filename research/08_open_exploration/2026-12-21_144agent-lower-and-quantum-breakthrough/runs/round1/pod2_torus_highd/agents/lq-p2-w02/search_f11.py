#!/usr/bin/env python3
"""Search [I_3 | A] subspace H <= F_11^6 (A in Mat_3(F_11)) with all nonzero codewords
having max cyclic norm >= 4.  Equivalent (coordinate perms + row ops) to any 3-dim subspace.
If found: R = 121*H (mod 1331) gives valid lattice packing M=1331 in d=6.
"""
import sys, json, math, time
import numpy as np

P = 11
T = 4
c = np.arange(P ** 3, dtype=np.int64)
C = np.stack([c // (P * P), (c // P) % P, c % P], axis=1).astype(np.int64)
C_norms = np.minimum(C, P - C)
ZERO = np.zeros(P ** 3, dtype=bool); ZERO[0] = True

def eval_A(A):
    A = np.asarray(A, dtype=np.int64) % P
    W = (C @ A) % P
    nrm = np.minimum(W, P - W)
    mx = np.maximum(C_norms, nrm).max(axis=1)
    bad = (mx < T) & (~ZERO)
    nb = int(bad.sum())
    if nb == 0:
        return 0, 0.0, int(mx[~ZERO].min())
    e = float(((T - mx[bad]).astype(np.float64) ** 2).sum())
    return nb, e, int(mx[~ZERO].min())

def search(seed=0, iters=300000):
    rng = np.random.default_rng(seed)
    A = rng.integers(0, P, size=(3, 3), dtype=np.int64)
    nb, e, f = eval_A(A)
    best = [nb, e, -f, A.copy()]
    temp = 1.5
    for it in range(iters):
        if nb == 0:
            break
        i = int(rng.integers(0, 3)); j = int(rng.integers(0, 3))
        old = int(A[i, j])
        # propose delta: mostly +-1, sometimes larger
        if rng.random() < 0.8:
            delta = 1 if rng.random() < 0.5 else -1
        else:
            delta = int(rng.integers(1, P)) * (1 if rng.random() < 0.5 else -1)
        A[i, j] = (old + delta) % P
        nb2, e2, f2 = eval_A(A)
        de = (nb2 - nb) * (T * T * 1.0) + (e2 - e)
        acc = de <= 0 or rng.random() < math.exp(-min(50.0, de / max(temp, 1e-9)))
        if acc:
            nb, e, f = nb2, e2, f2
            if nb < best[0] or (nb == best[0] and (e < best[1] or (e == best[1] and f > -best[2]))):
                best = [nb, e, -f, A.copy()]
        else:
            A[i, j] = old
        temp *= 0.999993
        if temp < 0.03: temp = 0.03
    return {"seed": seed, "bad": int(best[0]), "deficit2": float(best[1]), "rmin": int(-best[2]),
            "A": best[3].tolist(), "iters": it + 1}

if __name__ == "__main__":
    import concurrent.futures as cf
    seed0 = int(sys.argv[1]); nproc = int(sys.argv[2]); iters = int(sys.argv[3])
    t0 = time.time(); results = []; found = None
    with cf.ProcessPoolExecutor(max_workers=nproc) as ex:
        futs = [ex.submit(search, seed0 + k, iters) for k in range(nproc)]
        for fut in cf.as_completed(futs):
            r = fut.result(); results.append(r)
            print(json.dumps(r), flush=True)
            if r["bad"] == 0 and found is None:
                found = r
                for f2 in futs: f2.cancel()
    with open(f"search_f11_seed{seed0}.json", "w") as f:
        json.dump({"results": results, "found": found, "seconds": time.time() - t0}, f, indent=1)
    print("elapsed", round(time.time() - t0, 1), "found", found is not None)
