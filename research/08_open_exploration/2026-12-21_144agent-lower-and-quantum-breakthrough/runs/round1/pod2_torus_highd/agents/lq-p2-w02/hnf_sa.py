#!/usr/bin/env python3
"""SA/local search over canonical upper-triangular row HNF (all sublattices of Z^d index M)
maximizing rmin of R = ker(H mod M); valid iff 7*rmin >= 2M.
"""
from __future__ import annotations
import sys, json, math, time, argparse
from functools import lru_cache
import numpy as np
from torus_lattice import adj_upper, digit_matrix, rmin_of_R

def divisors(n):
    return [k for k in range(1, n + 1) if n % k == 0]

@lru_cache(maxsize=None)
def factor_tuples(M, d, Bmax):
    if d == 1:
        return [(M,)] if 1 <= M <= Bmax else []
    out = []
    for x in divisors(M):
        if x > Bmax: break
        rem = M // x
        if rem > Bmax ** (d - 1): continue
        for tail in factor_tuples(rem, d - 1, Bmax):
            out.append((x,) + tail)
    return out

def eval_H(H, diag, Tthr):
    A, M = adj_upper(H)
    T = digit_matrix(diag)
    R = (T @ A.T) % M
    dist = np.minimum(R, M - R)
    mx = dist.max(axis=1)
    mx[0] = 10**9  # zero vector ignored
    bad = mx < Tthr
    nb = int(bad.sum())
    if nb == 0:
        return 0, 0.0, int(mx.min())
    d = Tthr - mx[bad]
    e = float((d.astype(np.int64) ** 2).sum())
    return nb, e, int(mx[~bad].min()) if (~bad).any() else 0

def energy(nb, e):
    return nb * 1e6 + e

def chain(d, M, seed, iters, Bmax=12, log=False):
    rng = np.random.default_rng(seed)
    ft = factor_tuples(M, d, Bmax)
    if not ft:
        ft = factor_tuples(M, d, 1000)
    diag = list(ft[int(rng.integers(0, len(ft)))])
    H = np.zeros((d, d), dtype=np.int64)
    for i in range(d):
        H[i, i] = diag[i]
    for i in range(d):
        for j in range(i + 1, d):
            H[i, j] = int(rng.integers(0, diag[j]))
    Tthr = (2 * M + 6) // 7
    nb, e, f = eval_H(H, diag, Tthr)
    curE = energy(nb, e)
    best = [curE, nb, e, -f, H.copy(), list(diag)]
    # temperature: estimate from random moves
    temp = max(1.0, 0.02 * (Tthr * Tthr))
    Tend = 0.01
    decay = (Tend / temp) ** (1.0 / max(1, iters))
    primes_cache = {}
    for it in range(iters):
        if nb == 0:
            break
        mv = rng.random()
        if mv < 0.72:
            # off-diagonal move
            cand = [(i, j) for i in range(d) for j in range(i + 1, d) if diag[j] > 1]
            if not cand:
                continue
            i, j = cand[int(rng.integers(0, len(cand)))]
            old = int(H[i, j])
            if rng.random() < 0.85:
                delta = 1 if rng.random() < 0.5 else -1
            else:
                delta = int(rng.integers(1, diag[j]))
            newv = (old + delta) % diag[j]
            H[i, j] = newv
            nb2, e2, f2 = eval_H(H, diag, Tthr)
            E2 = energy(nb2, e2)
            if E2 <= curE or rng.random() < math.exp(-min(60.0, (E2 - curE) / max(temp, 1e-9))):
                nb, e, f, curE = nb2, e2, f2, E2
            else:
                H[i, j] = old
        else:
            # diagonal prime transfer i -> j
            srcs = [i for i in range(d) if diag[i] > 1]
            if not srcs:
                continue
            i = srcs[int(rng.integers(0, len(srcs)))]
            ds = primes_cache.get(diag[i])
            if ds is None:
                x = diag[i]; pf = []
                for p in range(2, x + 1):
                    if x % p == 0:
                        pf.append(p)
                primes_cache[diag[i]] = pf; ds = pf
            p = ds[int(rng.integers(0, len(ds)))]
            j = int(rng.integers(0, d - 1))
            if j >= i: j += 1
            # old columns state for rollback
            H2 = H.copy()
            olddiag = diag[:]
            diag[i] //= p; diag[j] *= p
            H[i, i] = diag[i]; H[j, j] = diag[j]
            # reduce column i entries above diagonal modulo new diag[i]
            for k in range(i):
                H[k, i] %= diag[i]
            nb2, e2, f2 = eval_H(H, diag, Tthr)
            E2 = energy(nb2, e2)
            if E2 <= curE or rng.random() < math.exp(-min(60.0, (E2 - curE) / max(temp, 1e-9))):
                nb, e, f, curE = nb2, e2, f2, E2
            else:
                H = H2; diag = olddiag
        if curE < best[0] or (curE == best[0] and (nb < best[1] or (nb == best[1] and f > -best[3]))):
            if nb < best[1] or (nb == best[1] and e < best[2]) or (nb == best[1] and e == best[2] and f > -best[3]):
                best = [curE, nb, e, -f, H.copy(), list(diag)]
        temp *= decay
        if log and it % 20000 == 0:
            print(f"  seed {seed} it {it} nb {nb} e {e:.0f} f {f} best {best[1:4]} temp {temp:.1f}", flush=True)
    return {"seed": int(seed), "d": d, "M": M, "Tceil": Tthr, "bad": int(best[1]),
            "deficit2": float(best[2]), "rmin": int(-best[3]), "valid": bool(best[1] == 0),
            "diag": best[5], "H": best[4].tolist(), "iters": it + 1}

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--d", type=int, default=6)
    ap.add_argument("--M", type=int, default=1200)
    ap.add_argument("--nproc", type=int, default=8)
    ap.add_argument("--iters", type=int, default=50000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--Bmax", type=int, default=12)
    ap.add_argument("--out", type=str, default="")
    args = ap.parse_args()
    import concurrent.futures as cf
    t0 = time.time(); results = []; found = None
    with cf.ProcessPoolExecutor(max_workers=args.nproc) as ex:
        futs = [ex.submit(chain, args.d, args.M, args.seed + k, args.iters, args.Bmax) for k in range(args.nproc)]
        for fut in cf.as_completed(futs):
            r = fut.result(); results.append(r)
            print(json.dumps({k: r[k] for k in ("seed", "d", "M", "bad", "deficit2", "rmin", "valid", "diag")}), flush=True)
            if r["valid"] and found is None:
                found = r
                for f2 in futs: f2.cancel()
    out = args.out or f"hnf_sa_d{args.d}_M{args.M}.json"
    with open(out, "w") as f:
        json.dump({"results": results, "found": found, "seconds": time.time() - t0}, f, indent=1)
    if found:
        print("FOUND H=", found["H"], "diag=", found["diag"], flush=True)
    print("elapsed", round(time.time() - t0, 1), "found", found is not None, flush=True)
