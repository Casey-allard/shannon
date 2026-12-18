#!/usr/bin/env python3
"""Quick (<5s) audit of Gate LB-1 idx 26 quotient rank, K-shift ceiling, and full-domain cubic/Z49 checks."""

import json
import time
import numpy as np


def gf7_rank(M):
    A = M.copy() % 7
    r, c = A.shape
    rk = 0
    for col in range(c):
        sel = None
        for rr in range(rk, r):
            if A[rr, col] != 0:
                sel = rr; break
        if sel is None:
            continue
        A[[rk, sel]] = A[[sel, rk]]
        inv = pow(int(A[rk, col]), 5, 7)
        A[rk] = (A[rk] * inv) % 7
        for rr in range(r):
            if rr != rk and A[rr, col] != 0:
                A[rr] = (A[rr] - A[rr, col] * A[rk]) % 7
        rk += 1
    return rk


def main():
    t0 = time.time()
    with open("/home/callard/shannon/research/02_discovery_stages/stage14/stage3_gate_lb1/gate_lb1_summary.json") as f:
        lb1 = json.load(f)
    A26 = np.array(lb1["best_by_seed_group"]["random"]["A"], dtype=np.int64) % 7
    d8_full = np.array(np.meshgrid(*([np.array([0, 1, 6], dtype=np.int64)] * 8), indexing="ij")).reshape(8, -1).T
    e5_full = np.array(np.meshgrid(*([np.array([0, 1, 6], dtype=np.int64)] * 5), indexing="ij")).reshape(5, -1).T
    y_full = (d8_full @ A26) % 7
    base7_5 = np.array([2401, 343, 49, 7, 1], dtype=np.int64)
    diffs = (e5_full[:, None, :] - y_full[None, :, :]) % 7
    E_s = np.bincount((diffs @ base7_5).ravel(), minlength=16807)

    # Check rank of A26, and check all shifts s with |E(s)| == 4 (smallest conflict shifts)!
    print(f"A26 rank={gf7_rank(A26)}, min_{{s!=0}} |E(s)|={np.min(E_s[1:])}, count(|E(s)|==4)={np.sum(E_s[1:]==4)}")
    all_s = np.array(np.meshgrid(*([np.arange(7, dtype=np.int64)] * 5), indexing="ij")).reshape(5, -1).T
    min_s_idxs = np.where(E_s[1:] == np.min(E_s[1:]))[0] + 1
    bad_dir = np.array([[1, 0, 0, 0, 1, 0, 0, 0]], dtype=np.int64)
    for si in min_s_idxs[:5]:
        s_vec = all_s[si]
        v = (y_full + s_vec[None, :]) % 7
        ok = np.all((v <= 1) | (v == 6), axis=1)
        deltas_s = d8_full[ok]
        comb = np.vstack([bad_dir, deltas_s])
        print(f"  s={s_vec.tolist()} (|E|={len(deltas_s)}): deltas={deltas_s.tolist()}, rank(bad union E(s))={gf7_rank(comb)}")

    # Check if A26 is ALSO isomorphic to [10, 6]_7 + [3, 2]_7 up to column/row ops!
    # Look at row 0 = [0,0,0,3,0], row 4 = [0,0,0,5,0]! Only col 3 is nonzero in rows 0 and 4!
    # Wait: look at cols {0,1,2,4} in rows {1,2,3,5,6,7}: 6 rows x 4 cols!
    sub_6x4 = A26[[1, 2, 3, 5, 6, 7]][:, [0, 1, 2, 4]]
    d6_canon = np.array(np.meshgrid(*([np.array([0, 1, 6], dtype=np.int64)] * 6), indexing="ij")).reshape(6, -1).T
    d6_canon = d6_canon[np.any(d6_canon != 0, axis=1)]
    y6 = (d6_canon @ sub_6x4) % 7
    bad6 = int(np.sum(np.all((y6 <= 1) | (y6 == 6), axis=1)))
    print(f"  A26 rows {{1,2,3,5,6,7}} x cols {{0,1,2,4}} = [10,6]_7 subcode bad={bad6}!")

    # Wait: Also check Z_{49} Kerdock / Gray map at d=18 (m=9, k=11 -> 7^{11} in (Wave26^18, Theta^18)):
    # Verify exact numerical comparison of F_7 linear vs Z_{49} slope3 Gray map E[edges]
    # Note: for Z_49 under slope3, univ_safe = 32/48 -> sum c[delta] = 392 -> avg c/49 = 8/48 = 1/6 (exact same as F_7!)
    # Wait: what about 2-coord pairs in {1..48}? Let's verify exact sum_{delta=0..48} c[delta]/49 = 9/49!
    x = np.arange(49)
    a, b = x % 7, x // 7
    phi_slope3 = np.stack([b, (3 * b + a) % 7], axis=1)
    c_prof = np.zeros(49)
    for d in range(49):
        py = phi_slope3[(x + d) % 49]
        dx = (phi_slope3[x, 0] - py[:, 0]) % 7
        dy = (phi_slope3[x, 1] - py[:, 1]) % 7
        c_prof[d] = np.sum(((dx <= 1) | (dx == 6)) & ((dy <= 1) | (dy == 6)))
    print(f"  Exact Gray Parseval check: sum_{{d=0..48}} c[d] / 49^2 = {np.sum(c_prof)/(49*49):.6f} vs 9/49 = {9/49:.6f}")

    print(f"Elapsed: {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
