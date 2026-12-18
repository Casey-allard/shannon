#!/usr/bin/env python3
"""
Deep Structural Diagnosis of Tier 1C (96), Tier 1A (103), Tier 2A (308), Tier 2B (346):
1. Compare exact Lovasz-theta & Schrijver-theta' optimal vertex weights d*(h) on H_40 (by 7 D_4-orbits)
   against actual empirical shell densities of:
     - Tier 0 (H_40 x C_7 = 30, OPT)
     - Tier 1C (H_40 x C_7^2 = 96)
     - Tier 2A (H_40 x C_7^3 = 308)
   Immediately reveals whether Tier 2A (308) is trapped in a flat baseR5-like bulk density
   or matches the optimal boundary-condensation profile!
2. Compute exact Fourier/spectral harmonic profile (n3-mode energy, max|F|/M) of Tier 1C, 1A, 2A, 2B.
3. Test boundary-aligned 2-slab / 3-slab exact CP-SAT on Tier 2A starting from the SDP-weighted boundary!
"""
import itertools
import json
import math
import time
from pathlib import Path
import numpy as np
import cvxpy as cp

OUT = Path("/home/callard/shannon/research/02_discovery_stages/stage18/strikes")
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

def c7_dist(a, b):
    d = abs(a - b) % 7
    return min(d, 7 - d)

def shell_key(p):
    return tuple(sorted((min(p[0], 7 - p[0]), min(p[1], 7 - p[1]))))

def main():
    H40 = [p for p in itertools.product(range(7), repeat=2) if max(min(p[0], 7 - p[0]), min(p[1], 7 - p[1])) >= 2]
    A40 = np.zeros((40, 40), dtype=np.int8)
    for i in range(40):
        for j in range(i + 1, 40):
            if max(c7_dist(H40[i][0], H40[j][0]), c7_dist(H40[i][1], H40[j][1])) <= 1:
                A40[i, j] = A40[j, i] = 1

    # Solve Lovasz theta & Schrijver theta' SDP to inspect exact optimal vertex marginal weights X_ii * theta!
    edges = np.argwhere(np.triu(A40, 1) > 0)
    X = cp.Variable((40, 40), symmetric=True)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), [X >> 0, cp.trace(X) == 1, X[edges[:, 0], edges[:, 1]] == 0, X >= 0])
    prob.solve(solver=cp.SCS, eps=1e-8, max_iters=20000)
    thp = float(prob.value)
    # Vertex marginal density in Schrijver theta' is w_i = (sum_j X_ij) (since X = sum_k c_k v_k v_k^T and <J, X> = sum_i row_sum_i!)
    # Actually better: for Lovasz primal max <J, X> s.t. Tr(X)=1, the fractional-IS marginal is r_i = sum_j X_ij (sums to theta'!),
    # and the diagonal is X_ii * theta' (also sums to theta'!). Check both!
    Xv = X.value
    marg_row = Xv.sum(axis=1)  # sums to theta'!
    marg_diag = np.diag(Xv) * thp

    shell_sizes = {}
    for i, p in enumerate(H40):
        k = shell_key(p)
        shell_sizes[k] = shell_sizes.get(k, 0) + 1

    # Load actual witnesses
    w0 = json.loads((OUT / "lb1_tier0_h40_c7.json").read_text())["points"]
    w1c = json.loads((OUT / "witness_tier1c.json").read_text())["points"]
    w2a = json.loads((OUT / "witness_tier2a.json").read_text())["points"]

    def emp_dens(pts, m_ext):
        cnt = {}
        for p in pts:
            k = shell_key(p)
            cnt[k] = cnt.get(k, 0) + 1
        # Normalize to equivalent H_40 marginal (sum = N / (theta(C_7)^m_ext)? Better: share of N, and per-vertex fraction!)
        tot = len(pts)
        return {k: (cnt.get(k, 0), cnt.get(k, 0) / (shell_sizes[k] * (7 ** m_ext)), cnt.get(k, 0) / tot) for k in sorted(shell_sizes)}

    d0 = emp_dens(w0, 1)
    d1c = emp_dens(w1c, 2)
    d2a = emp_dens(w2a, 3)

    print("=== H_40 BOUNDARY-CONDENSATION ANATOMY (SDP OPTIMAL vs TIER 0 / 1C / 2A) ===")
    print(f"{'Shell':8s} | {'|orb|':>5} | {'deg':>3} | {'SDP share':>9} | {'T0(30) sh':>9} | {'T1C(96)sh':>9} | {'T2A(308)sh':>10} | {'Unif sh':>7}")
    for k in sorted(shell_sizes):
        idxs = [i for i, p in enumerate(H40) if shell_key(p) == k]
        deg = int(A40[idxs[0]].sum())
        sdp_sh = float(marg_row[idxs].sum() / thp)
        unif_sh = shell_sizes[k] / 40.0
        print(f"{str(k):8s} | {shell_sizes[k]:5d} | {deg:3d} | {100*sdp_sh:8.2f}% | {100*d0[k][2]:8.2f}% | {100*d1c[k][2]:8.2f}% | {100*d2a[k][2]:9.2f}% | {100*unif_sh:6.2f}%")

    # Also compute exact 1D/2D/3D-slice distribution & Fourier n3-mode energy of Tier 2A (308) and Tier 2B (346)!
    w2b = json.loads((OUT / "witness_tier2b.json").read_text())["points"]
    for name, pts in [("Tier 1C (96)", w1c), ("Tier 2A (308)", w2a), ("Tier 2B (346)", w2b)]:
        arr = np.array(pts, dtype=np.int32)
        d = arr.shape[1]
        grid = np.zeros((7,) * d, dtype=np.float64)
        grid[tuple(arr.T)] = 1.0
        F = np.fft.fftn(grid)
        mag2 = np.abs(F) ** 2
        M = len(pts)
        # Check max non-DC Fourier mode |F|/M and total energy in |k_j|=3 all-band modes!
        mag2_nodc = mag2.copy(); mag2_nodc[(0,)*d] = 0.0
        maxF = math.sqrt(float(mag2_nodc.max())) / M
        ks = np.indices((7,) * d).reshape(d, -1).T
        n3 = np.isin(ks, (3, 4)).sum(axis=1)
        all3_frac = float(mag2.ravel()[n3 == d].sum()) / (M * (7**d - M))
        print(f"  [{name:14s}] M={M:3d}, max|F|/M={maxF:.4f}, all-3-band Parseval frac={100*all3_frac:.2f}%")

if __name__ == "__main__":
    main()
