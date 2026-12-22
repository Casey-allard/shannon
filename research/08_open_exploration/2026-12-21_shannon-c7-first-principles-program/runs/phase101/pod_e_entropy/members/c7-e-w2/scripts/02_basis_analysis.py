#!/usr/bin/env python3
"""Compare coordinate bases of W: pivot chart vs greedy low-weight basis from pairs/D."""
import json
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
RUNS = HERE.parents[4]
P100 = RUNS / "phase100" / "pod_e_entropy" / "members" / "c7-e-w2" / "outputs"

def rref(A):
    A = np.array(A, dtype=np.int64) % 7
    nr, nc = A.shape
    r = 0; piv = []; T = np.zeros((0, nc), dtype=np.int64)
    for c in range(nc):
        idx = np.flatnonzero(A[r:, c])
        if len(idx) == 0: continue
        pr = r + int(idx[0]); A[[r, pr]] = A[[pr, r]]
        A[r] = A[r] * [0,1,4,5,2,3,6][int(A[r, c])] % 7
        rows = np.flatnonzero(A[:, c]); rows = rows[rows != r]
        if len(rows): A[rows] = (A[rows] - A[rows, c, None] * A[r][None, :]) % 7
        piv.append(int(c)); r += 1
        if r == nr: break
    return A[:r], piv

for name in ["n21","n24new","n30new"]:
    Dn = np.load(P100 / f"D_{name}.npz"); D = Dn["D"].astype(np.int64) % 7; wt = Dn["wt"].astype(np.int64)
    P = np.load(OUT / f"pairs_{name}.npz"); v0 = P["v"].astype(np.int64); w = P["w"].astype(np.int64); q = P["q"]
    sd = np.where(D > 3, D - 7, D).astype(np.int64)
    # greedy basis: rows sorted by weight, independent over F7
    order = np.argsort(wt, kind="stable")
    basis_rows = []; basis_mat = np.zeros((0, D.shape[1]), dtype=np.int64); rank = 0
    for i in order:
        cand = np.vstack([basis_mat, sd[i] % 7])
        _, rp = rref(cand)
        r = len(rp)
        if r > rank:
            basis_mat = cand; rank = r; basis_rows.append(int(i))
        if rank == {"n21":13,"n24new":14,"n30new":19}[name]: break
    B = sd[basis_rows] % 7  # d x n
    Br, piv = rref(B)  # rref of rows; piv columns form identity in Br
    # Solve coords c (over F7) such that c @ B = sd rows. Since Br = E @ B for invertible E (row ops), use relation:
    # Actually solve using pivot cols: B[:,piv] is d x d invertible; for any y, coords on basis = y @ inv(B[:,piv])?
    # c @ B = y => c @ B[:,piv] = y[:,piv]; Bp = B[:,piv] (d x d). c = y[:,piv] @ inv(Bp)
    Bp = B[:, piv] % 7
    # inverse mod7 via gauss
    aug = np.concatenate([Bp, np.eye(len(Bp), dtype=np.int64)], axis=1) % 7
    for c in range(len(Bp)):
        pr = c + int(np.flatnonzero(aug[c:, c])[0])
        if pr != c: aug[[c, pr]] = aug[[pr, c]]
        inv = [0,1,4,5,2,3,6][int(aug[c, c])]
        aug[c] = aug[c] * inv % 7
        for r in range(len(Bp)):
            if r != c and aug[r, c]:
                aug[r] = (aug[r] - aug[r, c] * aug[c]) % 7
    Binv = aug[:, len(Bp):]
    Z = (sd[:, piv] % 7) @ Binv % 7
    Z = np.where(Z > 3, Z - 7, Z)
    # verify Z @ B == sd
    assert np.array_equal((Z % 7) @ B % 7, sd % 7)
    v = Z[np.load(OUT / f"pairs_{name}.npz")["pair_rows"].astype(np.int64)] if "pair_rows" in P.files else None
    # rebuild pair rows mapping: use zall? easier: match v0? derive pair rows from 01 not saved. Save pair_rows later.
    print(name, "greedy basis row weights", wt[basis_rows].tolist(), "Z shape", Z.shape)
    supp = (Z != 0).sum(axis=1)
    sv, sc = np.unique(supp, return_counts=True)
    print("  all-rows supp hist", {int(a):int(b) for a,b in zip(sv,sc)})
    # mass by supp: all rows mass u^wt/Z includes zero row
    # save basis coords
    np.savez_compressed(OUT / f"greedy_{name}.npz", Z=Z.astype(np.int8), wt=wt, basis_rows=np.array(basis_rows), piv=piv)
