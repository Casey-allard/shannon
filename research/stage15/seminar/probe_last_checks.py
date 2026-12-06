#!/usr/bin/env python3
"""Final Round-1 (<8s) check of d=10 [10,5]_7 & d=11 [11,6]_7 coset conflicts + L3 Fano/P^1(F_7) nonlinear codes."""

import math
import time
import numpy as np

THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
WAVE26 = 3258840066218353.0 / 1e15


def canon_deltas(m):
    t = np.array(np.meshgrid(*([np.array([0, 1, 6], dtype=np.int64)] * m), indexing="ij")).reshape(m, -1).T
    t = t[np.any(t != 0, axis=1)]
    fnz = np.argmax(t != 0, axis=1)
    return t[t[np.arange(len(t)), fnz] == 1]


def main():
    t0 = time.time()
    rng = np.random.default_rng(999)

    # 1. Check d=10 [10, 5]_7 (16,807 pts/coset, need 9 cosets = 151,263 > 135,093)
    d5 = canon_deltas(5)
    b5 = np.array(np.meshgrid(*([np.array([0, 1, 6], dtype=np.int64)] * 5), indexing="ij")).reshape(5, -1).T  # 243
    A10_5 = None
    for _ in range(500):
        A = rng.integers(0, 7, size=(5, 5))
        y = (d5 @ A) % 7
        if np.sum(np.all((y <= 1) | (y == 6), axis=1)) == 0:
            A10_5 = A; break
    if A10_5 is not None:
        y_full = (b5 @ A10_5) % 7
        pows5 = np.array([2401, 343, 49, 7, 1])
        diffs = (b5[:, None, :] - y_full[None, :, :]) % 7
        forb = np.unique(diffs.reshape(-1, 5) @ pows5)
        E_s = np.bincount((diffs @ pows5).ravel(), minlength=16807)
        print(f"[d=10 [10,5]_7] bad=0 found! Forbidden cosets={len(forb)}/16807 (free={16807-len(forb)}), min_{{s!=0}}|E(s)|={np.min(E_s[1:])}")
        # Check greedy rigid cosets
        best_k = 0
        free_s = np.where(E_s == 0)[0]
        # Build greedy on free_s!
        if len(free_s) > 0:
            all_s = np.array(np.meshgrid(*([np.arange(7, dtype=np.int64)] * 5), indexing="ij")).reshape(5, -1).T
            forb_set = set(forb.tolist())
            for _ in range(30):
                clq = [0]
                cands = rng.permutation(free_s[free_s != 0])
                for c in cands:
                    if all(int(((all_s[c] - all_s[p]) % 7) @ pows5) not in forb_set for p in clq):
                        clq.append(int(c))
                best_k = max(best_k, len(clq))
        print(f"  d=10 [10,5]_7 greedy rigid cosets: K={best_k} -> M={best_k*16807} (need 9 = 151,263)")

    # 2. Check d=11 [11, 6]_7 (117,649 pts/coset, need 4 cosets = 470,596 > 440,245)
    d6 = canon_deltas(6)
    A11_6 = None
    best_b6 = 999
    for _ in range(1000):
        A = rng.integers(0, 7, size=(6, 5))
        y = (d6 @ A) % 7
        nb = int(np.sum(np.all((y <= 1) | (y == 6), axis=1)))
        if nb < best_b6:
            best_b6, A11_6 = nb, A
        if nb == 0:
            break
    print(f"[d=11 [11,6]_7] best |B_bad| in 1000 random = {best_b6}/364")
    b6 = np.array(np.meshgrid(*([np.array([0, 1, 6], dtype=np.int64)] * 6), indexing="ij")).reshape(6, -1).T  # 729
    b5_full = np.array(np.meshgrid(*([np.array([0, 1, 6], dtype=np.int64)] * 5), indexing="ij")).reshape(5, -1).T  # 243
    y6 = (b6 @ A11_6) % 7
    pows5 = np.array([2401, 343, 49, 7, 1])
    diffs11 = (b5_full[:, None, :] - y6[None, :, :]) % 7
    E_s_11 = np.bincount((diffs11 @ pows5).ravel(), minlength=16807)
    print(f"  d=11 [11,6]_7 (bad={best_b6}): min_{{s!=0}}|E(s)|={np.min(E_s_11[1:])}, zero_cosets={np.sum(E_s_11[1:]==0)}, mean_E={np.mean(E_s_11[1:]):.2f}")

    # 3. Check L3: Fano PG(2,2) 7-line nonlinear cubic-residue / quadratic coupling in C_7^7 (m=5, r=2)!
    #Wait: Fano lines on 7 points {0..6}: cyclic shifts of {0, 1, 3} mod 7!
    # Check nonlinear map C_7^7 via 7 Fano-line conditions or (u in F_7^5) with Fano-symmetric cubic form!
    u5 = np.array(np.meshgrid(*([np.arange(7, dtype=np.int64)] * 5), indexing="ij")).reshape(5, -1).T
    # Fano-like trilinear cubic on u5 (plus cyclic shifted):
    q1 = (u5[:,0]*u5[:,1]*u5[:,3] + u5[:,1]*u5[:,2]*u5[:,4] + u5[:,2]*u5[:,3]*u5[:,0]) % 7
    q2 = (u5[:,3]*u5[:,4]*u5[:,1] + u5[:,4]*u5[:,0]*u5[:,2] + 2*(u5[:,0]**3 + u5[:,2]**3)) % 7
    A52 = np.array([[1,0],[0,1],[1,2],[2,1],[3,5]], dtype=np.int64)
    f7_fano = ((u5 @ A52) + np.stack([q1, q2], axis=1)) % 7
    pows5_g = np.array([2401, 343, 49, 7, 1])
    tot_e = 0
    for d in canon_deltas(5):
        v_idx = ((u5 + d[None, :]) % 7) @ pows5_g
        df = (f7_fano[v_idx] - f7_fano) % 7
        tot_e += int(np.sum(np.all((df <= 1) | (df == 6), axis=1)))
    avg_d = 2.0 * tot_e / 16807.0
    print(f"[L3 d=7 Fano-trilinear Q] avg_deg={avg_d:.2f} (vs Bernoulli (3^5-1)*(9/49)={242*9/49:.2f}; Caro-Wei ~ {16807/(avg_d+1):.1f} vs 3,686)")

    print(f"Elapsed: {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
