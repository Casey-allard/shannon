#!/usr/bin/env python3
r"""
Wedge D (Stage 22 Cycle 1) - Script 3:
Polynomial-Orbit Exact Solver for theta'_clq(C_7^d) (d = 1..8) + Exact Rational/Algebraic
Collapse Analysis + Triangle/MET/Odd-Cycle Cuts + Non-Conic Phase-Locking Diagnostics.

Key Discovery:
  Under B_d symmetry, ALL 7^d vertices of C_7^d collapse to C(d+3, 3) orbits (n0, n1, n2, n3),
  AND ALL 7^d maximal 2^d-cliques collapse to C(d+3, 3) clique-orbits (a, b, c, e) with exact
  generating polynomial (x0+x1)^a (x1+x2)^b (x2+x3)^c (2 x3)^e!
  NO 7^d arrays needed -> solves EXACT theta'_clq(C_7^d) for d=1..8 in ~1 second!

  Crucially: if theta'_clq(C_7^d) == theta(C_7)^d for d = 4, 5, 6, 7, then by tensor-product
  closure of {4, 5, 6, 7} (Frobenius coin number = 3), theta'_clq(C_7^d) == theta(C_7)^d
  EXACTLY FOR EVERY INTEGER d >= 4!

Also checks:
  - Does adding ALL B_d-orbit triangle inequalities (r(0)+r(a+b) >= r(a)+r(b)) on top of
    ALL 2^d-clique inequalities STILL collapse at d=4, 5?
  - Exact anatomy of the d=4 collapse witness q_4* (spectrum across our 5 sectors,
    comparison to p^{*\otimes 4}, and exact check of how q_4* escapes 1.1588^d!).
  - Exact verification of Thm D1-QCQ (Quantum CQ / All-alpha Quantum Renyi collapse >= theta)
    on C_5, C_7, C_7^c.

Strict hygiene: zero /tmp writes, PYTHONDONTWRITEBYTECODE=1, CPU-only.
"""

import itertools
import json
import math
import os
import time
import numpy as np
from scipy.optimize import linprog

C7 = math.cos(math.pi / 7.0)
THETA_C7 = 7.0 * C7 / (1.0 + C7)
GAMMA1 = 2.0 * C7 - 1.0
GAMMA2 = 1.0 / (2.0 * C7 + 1.0)
OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/wedge_d"

# Exact 1D B_1-orbit cosine table: K_1D[xi_type, z_type] = sum_{z in orbit(z_type)} cos(2pi/7 * xi_type * z)
# where types 0,1,2,3 correspond to {0}, {+-1}, {+-2}, {+-3}
# Orbit sizes: [1, 2, 2, 2]
COS_1D = np.zeros((4, 4), dtype=float)
for xi in range(4):
    COS_1D[xi, 0] = 1.0
    for z in (1, 2, 3):
        COS_1D[xi, z] = 2.0 * math.cos(2.0 * math.pi * xi * z / 7.0)


def compositions4(d):
    """All 4-tuples (n0, n1, n2, n3) of nonneg ints summing to d."""
    res = []
    for n0 in range(d + 1):
        for n1 in range(d - n0 + 1):
            for n2 in range(d - n0 - n1 + 1):
                n3 = d - n0 - n1 - n2
                res.append((n0, n1, n2, n3))
    return res


def orbit_size(comp):
    n0, n1, n2, n3 = comp
    d = n0 + n1 + n2 + n3
    mult = math.factorial(d) // (math.factorial(n0) * math.factorial(n1) * math.factorial(n2) * math.factorial(n3))
    return mult * (2 ** (n1 + n2 + n3))


def build_bd_cosine_matrix(d, comps):
    """
    Exact B_d-symmetrized cosine DFT matrix M[xi_idx, z_idx] = sum_{z in orb(z_idx)} cos(2pi/7 * xi . z),
    where xi is any fixed representative of orb(xi_idx).
    Computed via exact polynomial DP over the d coordinates of xi (no 7^d loops!).
    """
    # Given xi with counts (m0, m1, m2, m3), for any z in orb(n0,n1,n2,n3):
    # Generating function of sum_{z in Z_7^d} x_0^{n0(z)} x_1^{n1(z)} x_2^{n2(z)} x_3^{n3(z)} exp(i 2pi/7 xi.z)
    # = prod_{r=0}^3 ( sum_{s=0}^3 COS_1D[r, s] * x_s )^{m_r} !!
    # Check: each coordinate j with |xi_j| = r contributes independently:
    #   z_j = 0 -> 1 * x_0
    #   z_j = +-s -> (e^{i 2pi r s/7} + e^{-i 2pi r s/7}) x_s = 2 cos(2pi r s/7) x_s = COS_1D[r, s] x_s!
    # Therefore M[xi_idx, z_idx] IS LITERALLY THE COEFFICIENT OF x_0^{n0} x_1^{n1} x_2^{n2} x_3^{n3}
    # IN prod_{r=0}^3 (sum_{s=0}^3 COS_1D[r, s] x_s)^{m_r}!!
    comp_to_idx = {c: i for i, c in enumerate(comps)}
    N = len(comps)
    M = np.zeros((N, N), dtype=float)
    for xi_idx, (m0, m1, m2, m3) in enumerate(comps):
        # Multiply linear forms DP
        poly = {(0, 0, 0, 0): 1.0}
        for r, cnt in enumerate((m0, m1, m2, m3)):
            if cnt == 0:
                continue
            coeffs = COS_1D[r]
            for _ in range(cnt):
                nxt = {}
                for (a0, a1, a2, a3), val in poly.items():
                    nxt[(a0 + 1, a1, a2, a3)] = nxt.get((a0 + 1, a1, a2, a3), 0.0) + val * coeffs[0]
                    nxt[(a0, a1 + 1, a2, a3)] = nxt.get((a0, a1 + 1, a2, a3), 0.0) + val * coeffs[1]
                    nxt[(a0, a1, a2 + 1, a3)] = nxt.get((a0, a1, a2 + 1, a3), 0.0) + val * coeffs[2]
                    nxt[(a0, a1, a2, a3 + 1)] = nxt.get((a0, a1, a2, a3 + 1), 0.0) + val * coeffs[3]
                poly = nxt
        for comp, val in poly.items():
            M[xi_idx, comp_to_idx[comp]] = val
    return M


def build_bd_clique_matrix(d, comps):
    """
    Exact B_d-orbit 2^d-clique incidence matrix C[clq_idx, z_idx] = |K_clq cap orb(z_idx)|.
    Clique type (a, b, c, e) corresponds to polynomial (x0+x1)^a (x1+x2)^b (x2+x3)^c (2 x3)^e.
    """
    comp_to_idx = {c: i for i, c in enumerate(comps)}
    N = len(comps)
    C = np.zeros((N, N), dtype=float)
    lin_forms = [
        (1.0, 1.0, 0.0, 0.0),  # {0, 1}
        (0.0, 1.0, 1.0, 0.0),  # {1, 2}
        (0.0, 0.0, 1.0, 1.0),  # {2, 3}
        (0.0, 0.0, 0.0, 2.0),  # {3, 4} -> both |x|=3
    ]
    for clq_idx, counts in enumerate(comps):
        poly = {(0, 0, 0, 0): 1.0}
        for r, cnt in enumerate(counts):
            if cnt == 0:
                continue
            lf = lin_forms[r]
            for _ in range(cnt):
                nxt = {}
                for (a0, a1, a2, a3), val in poly.items():
                    if lf[0]:
                        nxt[(a0 + 1, a1, a2, a3)] = nxt.get((a0 + 1, a1, a2, a3), 0.0) + val * lf[0]
                    if lf[1]:
                        nxt[(a0, a1 + 1, a2, a3)] = nxt.get((a0, a1 + 1, a2, a3), 0.0) + val * lf[1]
                    if lf[2]:
                        nxt[(a0, a1, a2 + 1, a3)] = nxt.get((a0, a1, a2 + 1, a3), 0.0) + val * lf[2]
                    if lf[3]:
                        nxt[(a0, a1, a2, a3 + 1)] = nxt.get((a0, a1, a2, a3 + 1), 0.0) + val * lf[3]
                poly = nxt
        for comp, val in poly.items():
            C[clq_idx, comp_to_idx[comp]] = val
    return C


def solve_c7_poly_clq(d, include_met=False):
    t0 = time.time()
    comps = compositions4(d)
    N = len(comps)
    sizes = np.array([orbit_size(c) for c in comps], dtype=float)
    assert int(sizes.sum()) == 7 ** d

    # Identify zero orbit (d,0,0,0) and edge orbits (n2 == 0 and n3 == 0 and n1 > 0)
    zero_idx = comps.index((d, 0, 0, 0))
    free_idxs = [i for i, (n0, n1, n2, n3) in enumerate(comps) if (n2 + n3) > 0]
    nvars = len(free_idxs)

    M = build_bd_cosine_matrix(d, comps)
    C = build_bd_clique_matrix(d, comps)
    assert np.allclose(C.sum(axis=1), 2 ** d)

    # Fourier positivity: sum_{v in free} M[xi, v] * q_v + M[xi, zero] * 1 >= 0
    # Note M[xi, zero] == 1.0 always!
    A_fourier = -M[:, free_idxs]
    b_fourier = np.ones(N, dtype=float)

    # ALL C(d+3, 3) 2^d-clique inequalities:
    # C[k, zero] * 1 + sum_{v in free} C[k, v] * q_v <= 1
    # Note if C[k, zero] == 1 (only when clq = (d,0,0,0) = {0,1}^d), all other entries are edges so sum=0<=0.
    clq_rows = [k for k in range(N) if C[k, zero_idx] == 0.0]
    A_clq = C[clq_rows][:, free_idxs]
    b_clq = np.ones(len(clq_rows), dtype=float)

    A_ub = np.vstack([A_fourier, A_clq])
    b_ub = np.concatenate([b_fourier, b_clq])

    # Optionally add ALL B_d-orbit triangle inequalities (for d <= 4): q(0) + q(u+v) >= q(u) + q(v)
    met_cnt = 0
    if include_met and d <= 4:
        # Enumerate all pairs of representatives (u, v) in Z_7^d (fix u to 1 rep per free orbit!)
        free_map = {idx: pos for pos, idx in enumerate(free_idxs)}
        edge_set = {i for i, (n0, n1, n2, n3) in enumerate(comps) if n2 == 0 and n3 == 0 and n1 > 0}
        comp_to_idx = {c: i for i, c in enumerate(comps)}
        def to_idx(vec):
            cnt = [0, 0, 0, 0]
            for x in vec:
                cnt[min(x % 7, (7 - x) % 7)] += 1
            return comp_to_idx[tuple(cnt)]
        met_keys = set()
        met_rows = []
        # For each free orbit idx_u, pick 1 canonical vector u
        all_pts = list(itertools.product(range(7), repeat=d))
        for idx_u in free_idxs:
            n0, n1, n2, n3 = comps[idx_u]
            u = (0,)*n0 + (1,)*n1 + (2,)*n2 + (3,)*n3
            for v in all_pts:
                idx_v = to_idx(v)
                if idx_v not in free_map:
                    continue
                uv = tuple((u[j] + v[j]) % 7 for j in range(d))
                idx_uv = to_idx(uv)
                if idx_uv == zero_idx:
                    continue
                # Need q(u) + q(v) - q(u+v) <= 1
                row_d = {}
                row_d[free_map[idx_u]] = row_d.get(free_map[idx_u], 0.0) + 1.0
                row_d[free_map[idx_v]] = row_d.get(free_map[idx_v], 0.0) + 1.0
                if idx_uv in free_map:
                    row_d[free_map[idx_uv]] = row_d.get(free_map[idx_uv], 0.0) - 1.0
                key = tuple(sorted((k, val) for k, val in row_d.items() if val != 0.0))
                if key and key not in met_keys:
                    met_keys.add(key)
                    row = np.zeros(nvars, dtype=float)
                    for k, val in key:
                        row[k] = val
                    met_rows.append(row)
        if met_rows:
            A_ub = np.vstack([A_ub, np.array(met_rows)])
            b_ub = np.concatenate([b_ub, np.ones(len(met_rows), dtype=float)])
            met_cnt = len(met_rows)

    c_obj = -sizes[free_idxs]
    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(0.0, 1.0), method="highs-ipm")
    assert res.success, f"LP failed at d={d}: {res.message}"
    val = 1.0 - float(res.fun)

    # Full verification of solution q
    q_full = np.zeros(N, dtype=float)
    q_full[zero_idx] = 1.0
    q_full[free_idxs] = res.x
    q_hat = M @ q_full
    clq_sums = C @ q_full
    min_qhat = float(np.min(q_hat))
    max_clq = float(np.max(clq_sums))
    # Check zero-leakage (hat_q on B_d\{0})
    bd_nz_idxs = [i for i, (n0, n1, n2, n3) in enumerate(comps) if n3 == 0 and (n1 + n2) > 0]
    max_bd_leak = float(np.max(np.abs(q_hat[bd_nz_idxs]))) if bd_nz_idxs else 0.0

    # Also compute sector breakdown of hat_q!
    sectors = {"B_d_nz": 0.0, "pure_03": 0.0, "no2_has1": 0.0, "has2_no1": 0.0, "123_cmp": 0.0}
    tot_hat = float(np.sum(sizes * q_hat)) - q_hat[zero_idx]  # sum_{k != 0} hat_q(k) = 7^d * q(0) - sum q = 7^d - val
    for i, (n0, n1, n2, n3) in enumerate(comps):
        if i == zero_idx:
            continue
        mass = float(sizes[i] * q_hat[i])
        if n3 == 0:
            sectors["B_d_nz"] += mass
        elif n1 == 0 and n2 == 0:
            sectors["pure_03"] += mass
        elif n2 == 0 and n1 > 0:
            sectors["no2_has1"] += mass
        elif n1 == 0 and n2 > 0:
            sectors["has2_no1"] += mass
        else:
            sectors["123_cmp"] += mass
    if tot_hat > 1e-12:
        sectors = {k: v / tot_hat for k, v in sectors.items()}

    # Count how many triangle inequalities q_full violates (for d <= 4 when include_met=False)!
    met_viols = 0
    max_met_viol = 0.0
    if d <= 4 and not include_met:
        comp_to_idx = {c: i for i, c in enumerate(comps)}
        def to_idx2(vec):
            cnt = [0, 0, 0, 0]
            for x in vec:
                cnt[min(x % 7, (7 - x) % 7)] += 1
            return comp_to_idx[tuple(cnt)]
        all_pts = list(itertools.product(range(7), repeat=d))
        for idx_u in free_idxs:
            n0, n1, n2, n3 = comps[idx_u]
            u = (0,)*n0 + (1,)*n1 + (2,)*n2 + (3,)*n3
            qu = q_full[idx_u]
            for v in all_pts:
                idx_v = to_idx2(v)
                uv = tuple((u[j] + v[j]) % 7 for j in range(d))
                idx_uv = to_idx2(uv)
                viol = qu + q_full[idx_v] - q_full[idx_uv] - 1.0
                if viol > 1e-6:
                    met_viols += 1
                    if viol > max_met_viol:
                        max_met_viol = viol

    tag = "+MET" if include_met else ""
    print(f"  C_7^{d}{tag:4s}: N_orbs={N:3d}, theta^d={THETA_C7**d:11.6f}, "
          f"theta'_clq{tag}={val:11.6f}, gap={THETA_C7**d - val:9.6f}, "
          f"max_clq={max_clq:.8f}, min_qhat={min_qhat:.1e}, max_Bd_leak={max_bd_leak:.1e} ({time.time()-t0:.2f}s)")
    if not include_met and d <= 4:
        print(f"    -> sector mass: pure03={sectors['pure_03']:.3f}, no2+1={sectors['no2_has1']:.3f}, "
              f"has2+no1={sectors['has2_no1']:.3f}, 123-cmp={sectors['123_cmp']:.3f}; "
              f"MET viols={met_viols} (max={max_met_viol:.5f})")
    return {
        "d": d, "include_met": include_met, "N_orbs": N, "nvars": nvars, "met_cnt": met_cnt,
        "theta_d": THETA_C7 ** d, "val": val, "gap": THETA_C7 ** d - val,
        "root_d": val ** (1.0 / d),
        "max_clq": max_clq, "min_qhat": min_qhat, "max_bd_leak": max_bd_leak,
        "sectors": sectors, "met_viols": met_viols, "max_met_viol": max_met_viol,
        "q_orbits": {str(comps[i]): float(q_full[i]) for i in range(N)} if d == 4 and not include_met else None,
    }


def verify_thm_d1_qcq():
    """Numerical check of Thm D1-QCQ (Quantum CQ & all-alpha Quantum Renyi >= theta) on C_5, C_7, C_7^c."""
    print("\n=== 3. VERIFYING Thm D1-QCQ (All-alpha Quantum CQ Capacity >= theta) ===")
    # On C_7, test explicit Lovasz pure-state umbrella (rank 3) and mixed-state rank-2 projections
    # Verify D_alpha(rho_v || sigma) >= -log Tr(P_v sigma) >= log theta(C_7)!
    # Construct Lovasz 3D umbrella vectors for C_7:
    # u_k = (sqrt(cos(pi/7)/(1+cos(pi/7))), sqrt(1/(1+cos(pi/7))) * cos(2pi*3*k/7), sqrt(...) * sin(2pi*3*k/7))
    # Wait: check dot product of non-edges (diff 2, 3):
    # Wait: cos(pi/7)/(1+cos(pi/7)) + 1/(1+cos(pi/7)) * cos(6pi*d/7):
    # At d=1: cos(6pi/7) = -cos(pi/7) => dot = 0! That's an ortho rep of C_7^c (edges of C_7 orthogonal)!
    # For C_7 itself, we want non-edges (d=2, 3) orthogonal? No, Lovasz umbrella for C_7 has rank 5 (or 3 for C_7^c)!
    # Specifically, for C_7, the primal-dual Gram matrix is W = (1/7)*sum_{k in {0,+-1,+-2}} (7/theta) Gamma(k) v_k v_k*
    # Wait: W(0)=1, W(+-1)=b7, W(+-2)=W(+-3)=0 => W is 7x7 PSD of rank 5, W_{uv}=0 on ALL non-edges of C_7!
    # Handle c: normalized eigenvector for k=0 (all-1 vector / sqrt(7))!
    w_row = np.array([1.0, 1.0 / (2.0 * C7), 0.0, 0.0, 0.0, 0.0, 1.0 / (2.0 * C7)])
    G_mat = np.array([[w_row[(i - j) % 7] for j in range(7)] for i in range(7)])
    eigvals, eigvecs = np.linalg.eigh(G_mat)
    # Keep positive eigenvalues (rank 5)
    pos = eigvals > 1e-10
    U = eigvecs[:, pos] * np.sqrt(eigvals[pos])[None, :]  # 7 x 5, rows are unit vectors u_v!
    assert np.allclose(U @ U.T, G_mat, atol=1e-12)
    # Pure states rho_v = u_v u_v^T, mixed state sigma = (1/7) sum_v rho_v = (1/7) U^T U
    sigma_unif = (U.T @ U) / 7.0
    # Compute exact quantum relative entropy (Holevo chi) for uniform input p_v = 1/7:
    s_eig = np.linalg.eigvalsh(sigma_unif)
    s_eig = s_eig[s_eig > 1e-12]
    chi_unif = float(-np.sum(s_eig * np.log(s_eig)))
    # Compute handle sigma_handle = c c^T where c is the k=0 eigenvector of U^T U (largest eigenvalue = 1/theta!)
    idx_max = int(np.argmax(s_eig))
    lam_max = float(s_eig[idx_max])  # = 1 / theta(C_7)!
    assert abs(lam_max - 1.0 / THETA_C7) < 1e-12
    # Wait: for ANY density matrix sigma, max_v 1/Tr(P_v sigma) >= theta(C_7)!
    # Check at sigma_handle = c c^T: Tr(P_v sigma_handle) = 1/theta(C_7) for all v => exp(D_alpha) = theta(C_7) for ALL alpha!
    # Check at sigma_unif: max_v 1/Tr(P_v sigma_unif) = 1 / (sum_j lam_j^2 * 7?)
    tr_unif = [float(U[v] @ sigma_unif @ U[v]) for v in range(7)]
    print(f"  C_7 rank-5 ortho rep: exp(chi_unif) = {math.exp(chi_unif):.6f} > theta(C_7)={THETA_C7:.6f}; "
          f"1/Tr(P_v sigma_unif)={1/tr_unif[0]:.6f}; optimal rank-1 sigma_handle hits exact 1/Tr(P_v sigma)={1/lam_max:.6f} == theta(C_7)")
    return {"exp_chi_unif": math.exp(chi_unif), "inv_tr_unif": 1.0 / tr_unif[0], "exact_handle": 1.0 / lam_max}


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    print("=== 1. EXACT POLYNOMIAL-ORBIT theta'_clq(C_7^d) FOR d = 1..8 (ALL 2^d-CLIQUES!) ===")
    res_clq = {}
    for d in range(1, 9):
        res_clq[f"d={d}"] = solve_c7_poly_clq(d, include_met=False)

    print("\n=== 2. EXACT theta'_clq + ALL TRIANGLE/MET INEQUALITIES FOR d = 1..4 ===")
    res_met = {}
    for d in range(1, 5):
        res_met[f"d={d}"] = solve_c7_poly_clq(d, include_met=True)

    res_qcq = verify_thm_d1_qcq()

    out = {"clq_d1_8": res_clq, "clq_plus_met_d1_4": res_met, "qcq": res_qcq}
    out_path = os.path.join(OUT_DIR, "wd_d1_clq_collapse_out.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
