#!/usr/bin/env python3
r"""
Cycle 2 Part 6: Test coarsened 7-Cycle Slice-Transfer Dual Tr(T^7) on C_7^3 (35 -> 33)!
Idea:
  Every slice S subset C_7^2 is coarsened to a small signature phi(S):
    phi_A(S) = (rows(S), cols(S))  [14 small ints]
    phi_B(S) = (rows(S), cols(S), coset_{x+2y}(S)) [21 small ints]
    phi_C(S) = (rows(S), cols(S), coset_{x+2y}(S), coset_{x-2y}(S)) [28 small ints]
  Two coarsened states (p1, p2) have a valid edge p1 -> p2 iff there EXISTS a valid
  pair (S1, S2) in C_7^2 (S1 disjoint S2, S1 U S2 indep in C_7^2) with phi(S1)=p1, phi(S2)=p2!
  Wait: Because any valid pair (S1, S2) is just a bipartition of a single IS U = S1 U S2 in C_7^2!
  Test: Does the max 7-cycle weight on phi_A / phi_B / phi_C drop strictly below 35 (to 33!) on C_7^3?!
  AND check C_5^3 (10) & C_5^4 (25)!
"""

import time
from collections import defaultdict
from itertools import product
import numpy as np

OUTDIR = "/home/callard/shannon/research/02_discovery_stages/stage16/wedge2_d4"


def test_c7_3_coarsened_phi():
    t0 = time.perf_counter()
    nbr = [0] * 49
    for r0 in range(7):
        for c0 in range(7):
            mask = 0
            for dr, dc in product((-1, 0, 1), repeat=2):
                mask |= 1 << (((r0 + dr) % 7) * 7 + ((c0 + dc) % 7))
            nbr[r0 * 7 + c0] = mask

    # Precompute bitmasks for rows, cols, x+2y, x-2y in C_7^2 (28 masks!)
    # Even faster: for any mask in 0..2^49-1, compute (r0..r6, c0..c6, d1_0..6, d2_0..6) via popcount!
    r_masks = [0] * 7
    c_masks = [0] * 7
    d1_masks = [0] * 7
    d2_masks = [0] * 7
    for v in range(49):
        r0, c0 = v // 7, v % 7
        r_masks[r0] |= (1 << v)
        c_masks[c0] |= (1 << v)
        d1_masks[(r0 + 2 * c0) % 7] |= (1 << v)
        d2_masks[(r0 - 2 * c0) % 7] |= (1 << v)

    def get_sig_A(mask):
        return tuple((mask & m).bit_count() for m in r_masks + c_masks)

    def get_sig_B(mask):
        return tuple((mask & m).bit_count() for m in r_masks + c_masks + d1_masks)

    #Wait: Enumerating all S1, S2 inside all 1.8M IS U is large (~1.8M * 2^s)!
    # Instead, let's check ONLY s >= 4, OR even better: for EVERY IS S1 of size 4, 5, 6, 7:
    # Wait: For any 34-set or 35-set in C_7^3, at least one slice has >= 5, and if max_slice <= 6 -> all slices in {4,5,6}!
    # Actually let's check phi_A on ALL 980 10-sets -> (5,5) splits FIRST!
    # Does phi_A or phi_B ALREADY kill 35 (all (5,5,5,5,5,5,5) chains) in < 1 second?!
    all_10 = []
    def dfs10(start, rem, avail, cur):
        if rem == 0: all_10.append(cur); return
        if avail.bit_count() < rem: return
        mv = avail >> start
        while mv:
            lsb = mv & -mv; v = start + lsb.bit_length() - 1
            dfs10(v + 1, rem - 1, avail & ~nbr[v], cur | (1 << v))
            mv ^= lsb
    dfs10(0, 10, (1 << 49) - 1, 0)

    from itertools import combinations
    edges_A = defaultdict(set)
    edges_B = defaultdict(set)
    edges_C = defaultdict(set)
    for mask in all_10:
        pts = [v for v in range(49) if (mask >> v) & 1]
        for comb in combinations(range(10), 5):
            a = 0
            for idx_c in comb: a |= (1 << pts[idx_c])
            b = mask ^ a
            sa1, sa2 = get_sig_A(a), get_sig_A(b)
            edges_A[sa1].add(sa2)
            sb1, sb2 = get_sig_B(a), get_sig_B(b)
            edges_B[sb1].add(sb2)
            sc1 = tuple((a & m).bit_count() for m in r_masks + c_masks + d1_masks + d2_masks)
            sc2 = tuple((b & m).bit_count() for m in r_masks + c_masks + d1_masks + d2_masks)
            edges_C[sc1].add(sc2)

    print(f"=== COARSENED 5+5 TRANSFER GRAPH ON 10-SETS ({time.perf_counter()-t0:.2f}s) ===", flush=True)
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla
    for name, ed in [("phi_A (rows+cols)", edges_A), ("phi_B (+x+2y)", edges_B), ("phi_C (+x+-2y)", edges_C)]:
        nodes = list(ed.keys())
        n_n = len(nodes)
        idx_map = {u: i for i, u in enumerate(nodes)}
        rows_sp, cols_sp = [], []
        for u, vs in ed.items():
            ui = idx_map[u]
            for v in vs:
                rows_sp.append(ui); cols_sp.append(idx_map[v])
        n_e = len(rows_sp)
        M = sp.csr_matrix((np.ones(n_e, dtype=np.int64), (rows_sp, cols_sp)), shape=(n_n, n_n))
        M2 = (M @ M)
        M2.data[:] = 1
        M4 = (M2 @ M2)
        M4.data[:] = 1
        M3 = (M2 @ M)
        M3.data[:] = 1
        M7 = (M4 @ M3)
        c7_cnt = int(M7.diagonal().astype(bool).sum())
        vals = spla.eigs(M.astype(np.float64), k=1, which="LM", return_eigenvectors=False)
        rho = float(np.abs(vals[0]))
        print(f"  {name:20s}: nodes={n_n:5d}, edges={n_e:6d}, Tr(M^7)_nodes={c7_cnt:5d}, spec_radius={rho:.4f}", flush=True)


if __name__ == "__main__":
    test_c7_3_coarsened_phi()
