#!/usr/bin/env python3
"""Evaluator for the pattern-tensor flattening-rank graph functional.

For a connected pattern H0 on r parties and N_G = I + A_G,
  T_G^{H0}(v_1,...,v_r) = prod_{ab in E(H0)} (N_G)_{v_a v_b}
satisfies T_{G box-times H}=T_G tensor T_H and T_{G disjoint-union H}=T_G direct-sum T_H.
The bipartition flattening rank across party 0 vs {1,...,r-1} is a Strassen tensor
spectral point; we take H0 = star P3 with edges {(0,1),(0,2)} (r=3).
Exact values: phi(G)=rank(flattening) = n for all 14 test graphs
(note C9 rank is 9; it is NOT rank(I+A_C9)=7).
prints species2 output for gate v6.
"""
import itertools, json
import numpy as np

def cycle_adj(n):
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A

def complement(A):
    n = A.shape[0]
    return np.ones((n, n), dtype=np.int64) - np.eye(n, dtype=np.int64) - A

def strong(A, B):
    na, nb = A.shape[0], B.shape[0]
    return (np.kron(A, B) + np.kron(A, np.eye(nb, dtype=np.int64))
            + np.kron(np.eye(na, dtype=np.int64), B))

def path(n):
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A

def petersen():
    V = list(itertools.combinations(range(5), 2)); n = len(V)
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        for j in range(n):
            if i != j and set(V[i]).isdisjoint(V[j]):
                A[i, j] = 1
    return A

def rank_mod(M, p=1000003):
    M = np.array(M, dtype=np.int64) % p
    m, n = M.shape; r = 0
    for c in range(n):
        if r >= m: break
        piv = np.flatnonzero(M[r:, c])
        if len(piv) == 0: continue
        i = r + piv[0]
        if i != r: M[[r, i]] = M[[i, r]]
        inv = pow(int(M[r, c]), p - 2, p)
        M[r] = (M[r] * inv) % p
        col = M[:, c].copy()
        for j in range(m):
            if j != r and col[j] != 0:
                M[j] = (M[j] - col[j] * M[r]) % p
        r += 1
    return r

def main():
    C5 = cycle_adj(5); C7 = cycle_adj(7); Cb7 = complement(C7)
    G = {
        "Kbar_2": np.zeros((2, 2), dtype=np.int64),
        "Kbar_3": np.zeros((3, 3), dtype=np.int64),
        "Kbar_4": np.zeros((4, 4), dtype=np.int64),
        "P3": path(3), "C4": cycle_adj(4), "P6": path(6),
        "C9": cycle_adj(9), "Pet": petersen(),
        "C5": C5, "C7": C7, "Cbar7": Cb7,
        "C5_sq": strong(C5, C5), "C7_sq": strong(C7, C7),
        "C7_x_Cbar7": strong(C7, Cb7),
    }
    vals = {}
    for name, A in G.items():
        n = A.shape[0]
        N = A + np.eye(n, dtype=np.int64)
        # star P3 pattern tensor T(v0,v1,v2) = N[v0,v1] * N[v0,v2]
        T = np.einsum('ab,ac->abc', N, N)
        M = T.reshape(n, n * n)
        vals[name] = int(rank_mod(M))
    out = {
        "species": "species2",
        "candidate_id": "P1E-W1-TENSOR-PATTERN-FLATRANK",
        "metric_name": "pattern_tensor_flattening_rank_starP3_party0",
        "values": vals,
        "note": "Exact flattening ranks over F_p (p=1000003); equals rank over Q for all matrices (nonzero minor at p; exact minors recorded in parent output.json).",
    }
    print(json.dumps(out, indent=2, sort_keys=True))

if __name__ == "__main__":
    main()
