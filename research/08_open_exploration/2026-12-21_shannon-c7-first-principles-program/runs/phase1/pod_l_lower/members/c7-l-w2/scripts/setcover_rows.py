#!/usr/bin/env python3
r"""Row-type set-cover reduction for the systematic linear map problem.

D_7(m) >= n with L=n-m  <=>  exists L x m matrix B over F_7 such that
for every u in B_L\{0}, uB is not in B_m.

Write the m rows of B^T as linear forms r_1,...,r_m on F_7^L (each r_j in
F_7^L).  For a row r define the *active set*

    S_r = { u in B_L\{0} : r.u not in {0,1,-1} mod 7 }.

The condition is exactly  Union_j S_{r_j} = B_L\{0}.
S_r depends only on the multiset of coefficient classes of r under
{0, +-1, +-2, +-3}; so there are C(L+3,3) row types.

This script enumerates the row types, computes their active-set bitmasks,
and searches for a cover with <= m types (greedy / local search / optional
exact ILP via scipy.optimize.milp).
"""
import argparse, itertools, json, math, os, sys, time
import numpy as np


def box_vectors(L):
    n = 3 ** L
    U = np.zeros((n, L), dtype=np.int16)
    tmp = np.arange(n)
    for i in range(L):
        U[:, i] = tmp % 3 - 1
        tmp //= 3
    return U[~np.all(U == 0, axis=1)]


def row_types(L):
    out = []
    # counts c0,c1,c2,c3 sum L ; coefficients 1,2,3 for classes +-1,+-2,+-3
    for c0 in range(L + 1):
        for c1 in range(L - c0 + 1):
            for c2 in range(L - c0 - c1 + 1):
                c3 = L - c0 - c1 - c2
                r = [1] * c1 + [2] * c2 + [3] * c3 + [0] * c0
                out.append({"counts": (c0, c1, c2, c3), "row": r})
    return out


def active_mask(row, U):
    # dot over ints; row length L
    V = U @ np.array(row, dtype=np.int16)
    # mod 7 (numpy % gives nonnegative for positive divisor)
    V = V % 7
    active = (V != 0) & (V != 1) & (V != 6)
    # encode as python int bitmask, bit i = active[i]
    # build via bytes -> int
    bits = np.packbits(active.astype(np.uint8), bitorder='little')
    return int.from_bytes(bits.tobytes(), 'little')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--L", type=int, required=True)
    ap.add_argument("--m", type=int, required=True)
    ap.add_argument("--mode", default="local", choices=["local", "ilp", "greedy", "exact"])
    ap.add_argument("--seconds", type=float, default=20.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    L, m = args.L, args.m
    U = box_vectors(L)
    N = U.shape[0]
    types = row_types(L)
    print(f"L={L} m={m} universe={N} types={len(types)}", flush=True)
    t0 = time.time()
    masks = []
    for t in types:
        masks.append(active_mask(t["row"], U))
    sizes = [x.bit_count() for x in masks]
    FULL = (1 << N) - 1
    print("active mask sizes: min", min(sizes), "max", max(sizes),
          "mean", sum(sizes) / len(sizes), "time", round(time.time() - t0, 2), flush=True)
    res = {"L": L, "m": m, "universe": N, "num_types": len(types),
           "active_size_min": min(sizes), "active_size_max": max(sizes),
           "active_size_mean": sum(sizes) / len(sizes)}

    if args.mode == "greedy":
        # greedy cover
        unc = FULL
        chosen = []
        for step in range(m):
            best = max(range(len(types)), key=lambda i: (masks[i] & unc).bit_count())
            chosen.append(best)
            unc &= ~masks[best]
        print("greedy chosen", chosen, "uncovered", unc.bit_count())
        res["greedy_chosen"] = chosen
        res["greedy_uncovered"] = unc.bit_count()

    elif args.mode == "local":
        rng = np.random.default_rng(args.seed)
        best_unc = N + 1
        best_ch = None
        # randomized greedy / local search over m types
        t_end = time.time() + args.seconds
        it = 0
        while time.time() < t_end:
            it += 1
            # start: random distinct types or greedy-ish
            if it % 3 == 1:
                ch = list(rng.choice(len(types), size=m, replace=True))
            else:
                # greedy cover
                unc = FULL
                ch = []
                for _ in range(m):
                    cand = rng.choice(len(types), size=min(30, len(types)), replace=False)
                    best = max(cand, key=lambda i: (masks[int(i)] & unc).bit_count())
                    ch.append(int(best))
                    unc &= ~masks[best]
            # local improvement: replace one type at a time
            cur_unc = FULL
            for c in ch:
                cur_unc &= ~masks[c]
            improved = True
            while improved:
                improved = False
                for pos in range(m):
                    base = FULL
                    for k, c in enumerate(ch):
                        if k != pos:
                            base &= ~masks[c]
                    # uncovered given other m-1; find best replacement
                    cur_size = (masks[ch[pos]] & base).bit_count()
                    best_i = ch[pos]
                    best_sz = cur_size
                    # sample all types (165) cheap
                    for i in range(len(types)):
                        sz = (masks[i] & base).bit_count()
                        if sz > best_sz:
                            best_sz = sz
                            best_i = i
                    if best_i != ch[pos]:
                        ch[pos] = best_i
                        improved = True
            unc = FULL
            for c in ch:
                unc &= ~masks[c]
            ucnt = unc.bit_count()
            if ucnt < best_unc:
                best_unc = ucnt
                best_ch = ch[:]
                print(f"it={it} best uncovered={best_unc} chosen_types={best_ch}", flush=True)
                if best_unc == 0:
                    break
        res["local_best_uncovered"] = best_unc
        res["local_chosen"] = best_ch
        res["local_iters"] = it
        if best_ch is not None:
            res["local_rows"] = [types[c]["row"] for c in best_ch]
            res["local_types"] = [types[c]["counts"] for c in best_ch]

    elif args.mode == "ilp":
        from scipy.optimize import milp, LinearConstraint, Bounds
        from scipy.sparse import csc_matrix
        print("building ILP...", flush=True)
        # variables x_i in {0,1} for types; minimize sum x_i ; constraints coverage >=1
        rows = []
        cols = []
        # For each u (bit index), list types covering it
        # Build by iterating types and their set bits
        t1 = time.time()
        for i, mask in enumerate(masks):
            mm = mask
            while mm:
                lsb = mm & -mm
                b = lsb.bit_length() - 1
                rows.append(b)
                cols.append(i)
                mm ^= lsb
        data = np.ones(len(rows), dtype=np.float64)
        A = csc_matrix((data, (rows, cols)), shape=(N, len(types)))
        print("nnz", len(rows), "build", round(time.time() - t1, 2), flush=True)
        nvar = len(types)
        c = np.ones(nvar)
        integrality = np.ones(nvar)
        bounds = Bounds(np.zeros(nvar), np.ones(nvar))
        cons = [LinearConstraint(A, np.ones(N), np.full(N, np.inf)),
                LinearConstraint(np.ones((1, nvar)), -np.inf, np.array([m]))]
        resi = milp(c=c, integrality=integrality, bounds=bounds, constraints=cons,
                    options={"time_limit": args.seconds, "disp": True})
        print("status", resi.status, resi.message)
        res["ilp_status"] = int(resi.status)
        res["ilp_message"] = str(resi.message)
        if resi.x is not None:
            chosen = [i for i, v in enumerate(resi.x) if v > 0.5]
            res["ilp_chosen"] = chosen
            res["ilp_rows"] = [types[i]["row"] for i in chosen]
            res["ilp_types"] = [types[i]["counts"] for i in chosen]
            unc = FULL
            for i in chosen:
                unc &= ~masks[i]
            res["ilp_uncovered"] = unc.bit_count()

    elif args.mode == "exact":
        # recursive exact-cover search with bitsets; memo on (depth, chosen set)?
        # use heuristic: choose uncovered element with fewest covering types
        # Precompute for each element the list of types covering it.
        coverers = [[] for _ in range(N)]
        for i, mask in enumerate(masks):
            mm = mask
            while mm:
                lsb = mm & -mm
                b = lsb.bit_length() - 1
                coverers[b].append(i)
                mm ^= lsb
        # order masks maybe
        nodes = [0]
        solution = None
        t_end = time.time() + args.seconds
        def dfs(unc, chosen, depth):
            nonlocal solution
            nodes[0] += 1
            if nodes[0] % 20000 == 0 and time.time() > t_end:
                raise TimeoutError
            if unc == 0:
                solution = chosen[:]
                return True
            if depth == 0:
                return False
            # pick uncovered element with fewest coverers (among all; can't easily filter chosen)
            # iterate set bits of unc, choose min len(coverers)
            best_e = None
            best_len = 10 ** 9
            mm = unc
            while mm:
                lsb = mm & -mm
                e = lsb.bit_length() - 1
                l = len(coverers[e])
                if l < best_len:
                    best_len = l
                    best_e = e
                mm ^= lsb
            cands = sorted(coverers[best_e], key=lambda i: -(masks[i] & unc).bit_count())
            for i in cands:
                chosen.append(i)
                if dfs(unc & ~masks[i], chosen, depth - 1):
                    return True
                chosen.pop()
            return False
        try:
            found = dfs(FULL, [], m)
        except TimeoutError:
            found = False
            res["exact_timeout"] = True
        res["exact_nodes"] = nodes[0]
        res["exact_found"] = bool(found)
        if found:
            res["exact_chosen"] = solution
            res["exact_rows"] = [types[i]["row"] for i in solution]
            res["exact_types"] = [types[i]["counts"] for i in solution]
        print("exact nodes", nodes[0], "found", found, "timeout", res.get("exact_timeout", False))

    if args.out:
        with open(args.out, "w") as fh:
            json.dump(res, fh, indent=1)
    print(json.dumps({k: v for k, v in res.items() if k not in ("local_rows", "exact_rows", "ilp_rows")}))


if __name__ == "__main__":
    main()
