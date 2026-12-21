#!/usr/bin/env python3
"""Exhaustive local block scan for r=2 quotient codes in F_7^4.

A block (n,r)=(4,2) has 2850 two-dimensional subspaces H <= F_7^4.
For each valid H (H cap {-1,0,1}^4 = {0}), compute the exact quotient image F
of the 3^4 cube in F_7^4/H ~= F_7^2 and the exact independence number of the
quotient Cayley graph.  Exact integer arithmetic modulo 7 only.
"""
from __future__ import annotations

import itertools
import json
from pathlib import Path

import numpy as np

P = 7
OUT = Path(__file__).resolve().parent
B4 = np.array(list(itertools.product((-1, 0, 1), repeat=4)), dtype=np.int64) % P


def encode_base7(arr: np.ndarray, r: int) -> np.ndarray:
    arr = np.asarray(arr, dtype=np.int64)
    return arr @ (P ** np.arange(r, dtype=np.int64))


def rref_mod7(rows: np.ndarray) -> np.ndarray:
    A = np.array(rows, dtype=np.int64) % P
    m, n = A.shape
    r = 0
    for c in range(n):
        nz = np.nonzero(A[r:, c])[0]
        if nz.size == 0:
            continue
        i = r + int(nz[0])
        A[[r, i]] = A[[i, r]]
        A[r] = (A[r] * pow(int(A[r, c]), -1, P)) % P
        for j in range(m):
            if j != r and A[j, c] % P:
                A[j] = (A[j] - int(A[j, c]) * A[r]) % P
        r += 1
        if r == m:
            break
    return A


def nullspace_2x4(G: np.ndarray) -> np.ndarray:
    """Return rows spanning {a in F7^4 : G a^T = 0}."""
    A = np.array(G, dtype=np.int64) % P
    piv = []
    r = 0
    for c in range(4):
        nz = np.nonzero(A[r:, c])[0]
        if nz.size == 0:
            continue
        i = r + int(nz[0])
        A[[r, i]] = A[[i, r]]
        A[r] = (A[r] * pow(int(A[r, c]), -1, P)) % P
        for j in range(2):
            if j != r and A[j, c] % P:
                A[j] = (A[j] - int(A[j, c]) * A[r]) % P
        piv.append(c)
        r += 1
        if r == 2:
            break
    free = [c for c in range(4) if c not in piv]
    N = []
    for f in free:
        row = [0] * 4
        row[f] = 1
        for ri, pc in enumerate(piv):
            row[pc] = (-int(A[ri, f])) % P
        N.append(row)
    return np.array(N, dtype=np.int64) % P


def all_rref_2dim_subspaces_f7_4():
    """Canonical RREF bases for all 2-dim subspaces of F_7^4 (Gaussian binomial [4 choose 2]_7=2850)."""
    for p0 in range(4):
        for p1 in range(p0 + 1, 4):
            free0 = [c for c in range(p0 + 1, 4) if c != p1]
            free1 = [c for c in range(p1 + 1, 4)]
            for vals0 in itertools.product(range(P), repeat=len(free0)):
                for vals1 in itertools.product(range(P), repeat=len(free1)):
                    R = np.zeros((2, 4), dtype=np.int64)
                    R[0, p0] = 1
                    R[1, p1] = 1
                    for c, v in zip(free0, vals0):
                        R[0, c] = v
                    for c, v in zip(free1, vals1):
                        R[1, c] = v
                    yield R


def quotient_for_H(G: np.ndarray):
    """For H=rowspan(G) dim2 in F7^4, return A (2x4), F mask bool[49], alpha."""
    A = nullspace_2x4(G)
    assert np.all((A @ G.T) % P == 0)
    # sanity: y=A x in {0,1,6} has all coordinates...; identify forbidden quotient points from cube
    F = np.zeros(49, dtype=bool)
    for b in B4:
        y = (A @ b) % P
        F[int(y[0] + 7 * y[1])] = True
    # exact alpha of quotient: missing set M plus zero.
    missing = [i for i in range(49) if not F[i]]
    coords = [(i % 7, i // 7) for i in range(49)]
    # adjacency among missing: x-y in M
    adj = {i: set() for i in missing}
    for x in missing:
        for y in missing:
            if x == y:
                continue
            dx = (coords[x][0] - coords[y][0]) % P
            dy = (coords[x][1] - coords[y][1]) % P
            if not F[dx + 7 * dy]:
                adj[x].add(y)
    # max clique on up to 49 vertices exact brute Bron-Kerbosch branch-and-bound
    best = 0

    def expand(clique_size, candidates):
        nonlocal best
        if clique_size + len(candidates) <= best:
            return
        if not candidates:
            best = max(best, clique_size)
            return
        # simple pivot/branch on first
        cand_list = list(candidates)
        for idx, v in enumerate(cand_list):
            if clique_size + len(candidates) <= best:
                return
            expand(clique_size + 1, candidates.intersection(adj[v]))
            candidates = candidates - {v}

    expand(0, set(missing))
    return {"A": A.tolist(), "G": G.tolist(), "F_size": int(F.sum()),
            "missing_size": len(missing), "alpha_quotient": int(best + 1)}


def main():
    n_sub=0
    valid=0
    records=[]
    fsize_hist={}
    alpha_hist={}
    best_alpha=0
    best_examples=[]
    for G in all_rref_2dim_subspaces_f7_4():
        n_sub+=1
        # enumerate H=rowspan(G), 49 vectors
        coeffs = np.array(list(itertools.product(range(P), repeat=2)), dtype=np.int64)
        Hvec = (coeffs @ G) % P
        # match against B4: B4 represented mod7 entries 0,1,6
        Bset = set(map(tuple, B4.tolist()))
        bad=0
        for idx,h in enumerate(Hvec):
            if idx==0:
                continue
            # h mod7 to signed? entries in 0..6; B4 has 0,1,6 representation exactly
            if tuple(int(x) for x in h) in Bset:
                bad+=1
        if bad:
            continue
        valid+=1
        q=quotient_for_H(G)
        fsize_hist[q["F_size"]]=fsize_hist.get(q["F_size"],0)+1
        a=q["alpha_quotient"]
        alpha_hist[a]=alpha_hist.get(a,0)+1
        if a>best_alpha:
            best_alpha=a; best_examples=[q]
        elif a==best_alpha and len(best_examples)<10:
            best_examples.append(q)
        records.append(q)
    out={
      "total_2dim_subspaces_F7_4": n_sub,
      "valid_H_intersect_B4_zero": valid,
      "F_size_histogram": {str(k):v for k,v in sorted(fsize_hist.items())},
      "alpha_quotient_histogram": {str(k):v for k,v in sorted(alpha_hist.items())},
      "max_alpha_quotient": best_alpha,
      "max_alpha_examples": best_examples,
      "all_valid_small_records": records,
    }
    (OUT/"local_block_scan.json").write_text(json.dumps(out,indent=2,sort_keys=True)+"\n")
    # concise stdout
    print({k:out[k] for k in ("total_2dim_subspaces_F7_4","valid_H_intersect_B4_zero","F_size_histogram","alpha_quotient_histogram","max_alpha_quotient")})
    print("best examples:", json.dumps(best_examples[:3], indent=1))


if __name__=="__main__":
    main()
