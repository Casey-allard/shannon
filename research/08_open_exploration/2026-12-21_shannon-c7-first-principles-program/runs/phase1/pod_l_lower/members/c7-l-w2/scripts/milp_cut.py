#!/usr/bin/env python3
r"""Cutting-plane MILP for D_7(m) >= n in systematic form.

We seek an L x m matrix B over F_7 (L=n-m, m=5 for n=13) such that
for all u in B_L\{0}: u B not in B_m.

For a fixed u the condition is a disjunction over coordinates j:
  (uB)_j mod 7 in {2,3,4,5}.
Each modular value is linearised with integer q,r and binaries a,c
(r in {0,1} -> a=1; r=6 -> c=1; r in {2..5} -> a=c=0), and at most m-1
coordinates are allowed in the bad set {0,1,6}.

We solve a relaxation containing a growing subset of the u-constraints,
find violated u's from the all-box enumeration, add them, and repeat.
"""
import argparse, json, math, os, sys, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

P = 7


def box_vectors(L):
    n = 3 ** L
    U = np.zeros((n, L), dtype=np.int16)
    tmp = np.arange(n)
    for i in range(L):
        U[:, i] = tmp % 3 - 1
        tmp //= 3
    return U[~np.all(U == 0, axis=1)]


def bad_of_B(B, U):
    V = (U.astype(np.int32) @ B.astype(np.int32)) % P
    mask = np.all((V == 0) | (V == 1) | (V == 6), axis=1)
    return U[mask]


def build_milp(Uset, L, m):
    """Uset: (T,L) int array of active u constraints. Returns bounds/cons/nvar."""
    T = Uset.shape[0]
    nB = L * m
    nvar = nB + T * m * 4
    lb = np.zeros(nvar)
    ub = np.zeros(nvar)
    integrality = np.ones(nvar)
    # B variables
    ub[:nB] = 6
    # q,r,a,c
    base = nB
    for t in range(T):
        for j in range(m):
            o = base + (t * m + j) * 4
            lb[o] = -8; ub[o] = 8          # q
            lb[o + 1] = 0; ub[o + 1] = 6   # r
            lb[o + 2] = 0; ub[o + 2] = 1   # a
            lb[o + 3] = 0; ub[o + 3] = 1   # c
    rows = []
    cols = []
    vals = []
    lows = []
    highs = []
    r = 0
    for t in range(T):
        u = Uset[t]
        for j in range(m):
            o = base + (t * m + j) * 4
            # s - 7q - r = 0
            for i in range(L):
                if u[i] != 0:
                    rows.append(r); cols.append(i * m + j); vals.append(float(u[i]))
            rows.append(r); cols.append(o); vals.append(-7.0)
            rows.append(r); cols.append(o + 1); vals.append(-1.0)
            lows.append(0.0); highs.append(0.0); r += 1
            # r + 5a <= 6
            rows += [r, r]; cols += [o + 1, o + 2]; vals += [1.0, 5.0]
            lows.append(-np.inf); highs.append(6.0); r += 1
            # -r + 6c <= 0
            rows += [r, r]; cols += [o + 1, o + 3]; vals += [-1.0, 6.0]
            lows.append(-np.inf); highs.append(0.0); r += 1
            # -r -2a -2c <= -2
            rows += [r, r, r]; cols += [o + 1, o + 2, o + 3]; vals += [-1.0, -2.0, -2.0]
            lows.append(-np.inf); highs.append(-2.0); r += 1
        # sum_j (a+c) <= m-1
        for j in range(m):
            o = base + (t * m + j) * 4
            rows += [r, r]; cols += [o + 2, o + 3]; vals += [1.0, 1.0]
        lows.append(-np.inf); highs.append(float(m - 1)); r += 1
    A = coo_matrix((vals, (rows, cols)), shape=(r, nvar)).tocsc()
    return A, np.array(lows), np.array(highs), lb, ub, integrality


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--m", type=int, required=True)
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--maxiter", type=int, default=100)
    ap.add_argument("--time-per", type=float, default=30.0)
    ap.add_argument("--total-time", type=float, default=120.0)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    m, n = args.m, args.n
    L = n - m
    U = box_vectors(L)
    N = U.shape[0]
    print(f"m={m} n={n} L={L} universe={N}", flush=True)
    rng = np.random.default_rng(args.seed)
    # active constraint set: start with support <= 1 plus random sample
    sup = np.sum(U != 0, axis=1)
    active = [int(i) for i in np.nonzero(sup <= 1)[0]]
    # add a random sample of support2 etc
    rest = np.nonzero(sup > 1)[0]
    rng.shuffle(rest)
    active += [int(i) for i in rest[:200]]
    active = sorted(set(active))
    solved = None
    t0 = time.time()
    for it in range(args.maxiter):
        Uset = U[np.array(active)]
        A, lows, highs, lb, ub, integrality = build_milp(Uset, L, m)
        print(f"iter {it}: active {len(active)} vars {A.shape[1]} rows {A.shape[0]} nnz {A.nnz}", flush=True)
        cons = [LinearConstraint(A, lows, highs)]
        remaining = args.total_time - (time.time() - t0)
        if remaining <= 1:
            print("total time exhausted")
            break
        res = milp(c=np.zeros(A.shape[1]), integrality=integrality,
                   bounds=Bounds(lb, ub), constraints=cons,
                   options={"time_limit": min(args.time_per, remaining), "disp": False})
        if res.status == 2:  # infeasible
            print("MILP infeasible -> no solution with L,m", flush=True)
            out = {"m": m, "n": n, "L": L, "status": "infeasible",
                   "iterations": it + 1, "active": len(active)}
            if args.out:
                with open(args.out, "w") as fh:
                    json.dump(out, fh, indent=1)
            print(json.dumps(out))
            return
        if res.status != 0:
            print("MILP status", res.status, res.message, flush=True)
            break
        x = res.x
        B = np.rint(x[:L * m]).astype(np.int32).reshape(L, m) % P
        bad = bad_of_B(B, U)
        print(f"  found B, bad count {len(bad)}", flush=True)
        if len(bad) == 0:
            out = {"m": m, "n": n, "L": L, "status": "found", "B": B.tolist(),
                   "iterations": it + 1, "active": len(active),
                   "seconds": time.time() - t0}
            if args.out:
                with open(args.out, "w") as fh:
                    json.dump(out, fh, indent=1)
            print(json.dumps(out))
            return
        # add violated constraints; map bad u rows back to indices
        # build dict from tuple to index for U
        bad_list = [tuple(int(v) for v in row) for row in bad]
        # find indices by matching using encoding
        encU = np.zeros(N, dtype=np.int64)
        for i in range(L):
            encU += (U[:, i] + 1).astype(np.int64) * (3 ** i)
        encbad = np.zeros(len(bad), dtype=np.int64)
        for i in range(L):
            encbad += (bad[:, i] + 1).astype(np.int64) * (3 ** i)
        idx = np.searchsorted(encU, encbad)  # encU not sorted initially? 3^ encoding is monotone in base3 digits -> sorted
        # safer: use python map
        pos = {int(e): k for k, e in enumerate(encU)}
        news = [pos[int(e)] for e in encbad if pos[int(e)] not in active]
        # add up to 200 new per iteration, prioritizing low support (hard)
        news = sorted(set(news), key=lambda k: (int(sup[k]), k))[:200]
        print(f"  adding {len(news)} new constraints", flush=True)
        if not news:
            print("no new constraints but still bad; stopping")
            break
        active = sorted(set(active + news))
        solved = B
    out = {"m": m, "n": n, "L": L, "status": "undecided",
           "iterations": args.maxiter, "active": len(active)}
    if args.out:
        with open(args.out, "w") as fh:
            json.dump(out, fh, indent=1)
    print(json.dumps(out))


if __name__ == "__main__":
    main()
