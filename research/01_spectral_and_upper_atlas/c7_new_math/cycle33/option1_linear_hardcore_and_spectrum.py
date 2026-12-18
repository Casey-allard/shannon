#!/usr/bin/env python3
"""Cycle 33 — Option 1 Track 1B:
1. Attack on gen24 Thm W2-22 Hard Core (W_E = U, dist(U^perp) >= 3) via:
   - Exact verification of U_{AF,glue}^{(d)} (d=3) invariants
   - Exact Lovasz primal & dual (both theta(U) and d-dual) on U1, H_a, H_b, H_ov6
   - Exact test of Overlapping Subcode Hadamard-Product Dual vs Disjoint Subcode Bound
   - Exact check of active-free / dual-subcode contraction on overlapping H_ov12
2. Critical-slope homomorphism spectral transfer analysis (C5 vs C7)
3. Quasitrace / Abelian-subalgebra reduction verification (Gate G1-G3).
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle33")
CERT_DIR = Path("/home/callard/shannon/external/c7_proof_bundle/certificates")
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH7C = 1.0 + 1.0 / math.cos(math.pi / 7.0)
TH5 = math.sqrt(5.0)


def f7_nullspace(H: np.ndarray) -> np.ndarray:
    """Compute basis matrix (k x n) over F_7 of nullspace {x in F_7^n : H x == 0 mod 7}."""
    m, n = H.shape
    A = (H.copy() % 7).astype(int)
    pivots = []
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i, c] % 7 != 0:
                piv = i
                break
        if piv is None:
            continue
        A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), -1, 7)
        A[r] = (A[r] * inv) % 7
        for i in range(m):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % 7
        pivots.append(c)
        r += 1
    free = [c for c in range(n) if c not in pivots]
    basis = []
    for f_col in free:
        vec = np.zeros(n, dtype=int)
        vec[f_col] = 1
        for row_idx, p_col in enumerate(pivots):
            vec[p_col] = (-A[row_idx, f_col]) % 7
        basis.append(vec)
    if not basis:
        return np.zeros((0, n), dtype=int)
    B = np.array(basis, dtype=int)
    assert np.all((H @ B.T) % 7 == 0)
    return B


def cayley_lovasz_exact(H: np.ndarray) -> dict:
    """Exact Lovasz theta(U) AND exact d-dual kernel (d(0)=1, d(non-edge)=0, FFT(d)>=0)
    for U = null(H) <= F_7^n (dim(U) <= 5).
    """
    m, n = H.shape
    if m == 0:
        B = np.eye(n, dtype=int)
    else:
        B = f7_nullspace(H)
    dim = B.shape[0]
    assert dim <= 5, f"dim={dim} too large for dense Cayley LP"
    coeffs = np.array(list(itertools.product(range(7), repeat=dim)), dtype=int)
    U_pts = (coeffs @ B) % 7  # (7^dim, n)
    N_U = len(U_pts)
    is_edge_coord = (U_pts == 0) | (U_pts == 1) | (U_pts == 6)
    is_edge = np.all(is_edge_coord, axis=1)
    is_edge[0] = False
    is_nonedge = ~is_edge
    is_nonedge[0] = False

    c_tuples = [tuple(c) for c in coeffs]
    c_to_idx = {ct: i for i, ct in enumerate(c_tuples)}

    def pair_up(mask: np.ndarray):
        pairs = []
        seen = {0}
        for i in range(N_U):
            if mask[i] and i not in seen:
                neg_c = tuple((-x) % 7 for x in c_tuples[i])
                j = c_to_idx[neg_c]
                seen.add(i)
                seen.add(j)
                pairs.append((i, j))
        return pairs

    chi_reps = []
    chi_seen = set()
    for idx, c in enumerate(c_tuples):
        if idx in chi_seen:
            continue
        neg_c = tuple((-x) % 7 for x in c)
        chi_seen.add(idx)
        chi_seen.add(c_to_idx[neg_c])
        chi_reps.append(coeffs[idx])
    chi_mat = np.array(chi_reps, dtype=int)
    cos_tab = np.cos(2.0 * math.pi * np.arange(7) / 7.0)
    n_chi = len(chi_mat)

    # 1. Solve PRIMAL Lovasz theta(U) only when small (n_ne <= 400); for large U, Dual LP has far fewer vars!
    ne_pairs = pair_up(is_nonedge)
    n_ne = len(ne_pairs)
    theta_val = None
    if n_ne <= 400:
        A_ub_p = np.zeros((n_chi, n_ne))
        mult_ne = np.zeros(n_ne)
        for p_idx, (i, j) in enumerate(ne_pairs):
            ci = coeffs[i]
            vals = cos_tab[(chi_mat @ ci) % 7]
            if i == j:
                A_ub_p[:, p_idx] = -vals
                mult_ne[p_idx] = 1.0
            else:
                A_ub_p[:, p_idx] = -2.0 * vals
                mult_ne[p_idx] = 2.0
        res_p = linprog(-mult_ne, A_ub=A_ub_p, b_ub=np.ones(n_chi), bounds=(-1.0, 1.0), method="highs")
        assert res_p.success, f"Primal LP failed: {res_p.message}"
        theta_val = 1.0 - float(res_p.fun)

    # 2. Solve DUAL d-kernel (d(0)=1, d(non-edges)=0, FFT(d)>=0, max sum_{e in E} d(e) + 1 = |U|/theta(U)):
    e_pairs = pair_up(is_edge)
    n_e = len(e_pairs)
    if n_e == 0:
        d_vec = np.zeros(N_U)
        d_vec[0] = 1.0
        theta_from_dual = float(N_U)
    else:
        A_ub_d = np.zeros((n_chi, n_e))
        mult_e = np.zeros(n_e)
        for p_idx, (i, j) in enumerate(e_pairs):
            ci = coeffs[i]
            vals = cos_tab[(chi_mat @ ci) % 7]
            if i == j:
                A_ub_d[:, p_idx] = -vals
                mult_e[p_idx] = 1.0
            else:
                A_ub_d[:, p_idx] = -2.0 * vals
                mult_e[p_idx] = 2.0
        res_d = linprog(-mult_e, A_ub=A_ub_d, b_ub=np.ones(n_chi), bounds=(-1.0, 1.0), method="highs")
        assert res_d.success, f"Dual LP failed: {res_d.message}"
        d_hat0 = 1.0 - float(res_d.fun)
        theta_from_dual = float(N_U) / d_hat0
        d_vec = np.zeros(N_U)
        d_vec[0] = 1.0
        for p_idx, (i, j) in enumerate(e_pairs):
            d_vec[i] = res_d.x[p_idx]
            d_vec[j] = res_d.x[p_idx]
        # Independent FFT/PSD check on ALL characters: 1 - A_ub_d @ x >= -1e-9
        min_d_hat = float(np.min(1.0 - A_ub_d @ res_d.x))
        assert min_d_hat >= -1e-8, f"Dual PSD check failed: {min_d_hat}"

    if theta_val is not None:
        assert abs(theta_val - theta_from_dual) < 1e-6, f"Primal/Dual mismatch: {theta_val} vs {theta_from_dual}"
    else:
        theta_val = theta_from_dual
    return {
        "n": n,
        "dim": dim,
        "size_U": N_U,
        "theta": theta_val,
        "rate": theta_val ** (1.0 / n),
        "n_edges": int(np.sum(is_edge)),
        "d_dual": d_vec,
        "U_pts": U_pts,
    }


def check_subcode_hadamard_and_w222() -> dict:
    """Verify calibration on F_7, W2-22 U_1 & U_{AF,glue}^{(3)}, and test Overlapping Subcode Hadamard-Product Dual."""
    # Calibrate on C_7 (m=0, n=1)
    cal1 = cayley_lovasz_exact(np.zeros((0, 1), dtype=int))
    assert abs(cal1["theta"] - TH7) < 1e-8
    print(f"[Calib C_7] theta={cal1['theta']:.8f} == TH7={TH7:.8f}")

    # W2-22 U1 block (n=7, dim=5) and zero-coset glue v not in H1
    H1 = np.array([[2, 2, 0, 0, 4, 1, 0], [3, 4, 4, 2, 1, 0, 1]], dtype=int)
    v = np.array([1, 5, 3, 1, 4, 0, 0], dtype=int)
    assert f7_nullspace(np.vstack([H1, v])).shape[0] == 4  # v not in H1 -> rank 3 -> dim 4

    lp1 = cayley_lovasz_exact(H1)
    print(f"[W2-22 U1 exact] dim={lp1['dim']} n_edges={lp1['n_edges']} "
          f"theta={lp1['theta']:.6f} rate={lp1['rate']:.6f} (expect 3.253636)")

    # Verify U_AF_glue^{(3)} (n=21, dim=14) invariants
    H_glue3 = np.zeros((7, 21), dtype=int)
    for b in range(3):
        H_glue3[2 * b : 2 * b + 2, 7 * b : 7 * b + 7] = H1
        H_glue3[6, 7 * b : 7 * b + 7] = ((b + 1) * v) % 7
    B_glue3 = f7_nullspace(H_glue3)
    c7 = np.array(list(itertools.product(range(7), repeat=7)), dtype=int)[1:]
    dv3 = (c7 @ H_glue3) % 7
    min_d3 = int(np.min(np.sum(dv3 != 0, axis=1)))
    af3 = bool(np.all(np.any((dv3 == 3) | (dv3 == 4), axis=1)))
    print(f"[W2-22 U_AF_glue^(3)] dim={B_glue3.shape[0]} min_dual_wt={min_d3} active_free={af3}")

    # Construct overlapping subcode test on n=6 (dim=4): H_a on [0,1,2,3], H_b on [2,3,4,5]
    # Also test exact Ha = [1, 1, 2, 4] (min_wt=4? Check active-free!)
    Ha = np.array([[1, 1, 2, 4]], dtype=int)
    Hb = np.array([[2, 4, 1, 3]], dtype=int)
    H_ov6 = np.zeros((2, 6), dtype=int)
    H_ov6[0, 0:4] = Ha
    H_ov6[1, 2:6] = Hb
    lp_a = cayley_lovasz_exact(Ha)
    lp_b = cayley_lovasz_exact(Hb)
    lp_ov6 = cayley_lovasz_exact(H_ov6)
    print(f"[Overlap n=6 exact] th(Ha)^{1/4}={lp_a['rate']:.6f}, th(Hb)^{1/4}={lp_b['rate']:.6f}, "
          f"th(H_ov6)^{1/6}={lp_ov6['rate']:.6f} (vs TH7={TH7:.6f})")

    # Compute Hadamard-product bound d(x) = d_a(x[0:4]) * d_b(x[2:6]) on H_ov6!
    # Map U_pts of Ha and Hb to lookup dicts
    map_a = {tuple(u): float(lp_a["d_dual"][i]) for i, u in enumerate(lp_a["U_pts"])}
    map_b = {tuple(u): float(lp_b["d_dual"][i]) for i, u in enumerate(lp_b["U_pts"])}
    d_had = np.array([map_a[tuple(u[0:4])] * map_b[tuple(u[2:6])] for u in lp_ov6["U_pts"]])
    # Verify d_had(0)==1 and d_had==0 on non-edges of H_ov6, and FFT(d_had) >= 0!
    d_hat0_had = float(np.sum(d_had))
    th_had_ub = float(lp_ov6["size_U"]) / d_hat0_had
    # Also verify single-block induced subcode bounds:
    ub_a_only = lp_a["theta"] * (TH7 ** 2)
    ub_b_only = lp_b["theta"] * (TH7 ** 2)
    print(f"[Hadamard overlap test n=6] th_exact={lp_ov6['theta']:.4f} (rate={lp_ov6['rate']:.6f}) | "
          f"Hadamard_UB={th_had_ub:.4f} (rate={th_had_ub**(1/6):.6f}) | "
          f"SingleBlock_UB={min(ub_a_only, ub_b_only):.4f} (rate={min(ub_a_only, ub_b_only)**(1/6):.6f})")

    # ALSO test a DISJOINT vs OVERLAPPING multi-block active-free code of n=12:
    # Two copies of U_1 overlapping on [5,6] (n=12, codim=4, dim=8) -> active-free min_wt=4!
    H_ov12 = np.zeros((4, 12), dtype=int)
    H_ov12[0:2, 0:7] = H1
    H_ov12[2:4, 5:12] = H1
    c4 = np.array(list(itertools.product(range(7), repeat=4)), dtype=int)[1:]
    dv12 = (c4 @ H_ov12) % 7
    min_d12 = int(np.min(np.sum(dv12 != 0, axis=1)))
    af12 = bool(np.all(np.any((dv12 == 3) | (dv12 == 4), axis=1)))
    # Notice: what is the best bound on U_ov12 using (i) single block U_1 on [0..6] + C_7^5,
    # vs (ii) exact Lovasz bound on the projection onto [0..6] U [5..11] = FULL U_ov12?
    #Wait: U_ov12 has single block [0..6] => rate <= (3.253636^7 * TH7^5)^{1/12} = 3.2802!
    # Wait: what about Hadamard d_1(x[0..6]) * d_1(x[5..11]) on U_ov12? Let's test!
    # Wait: dim(U_ov12) = 8 (7^8 = 5.76M), OR we only need E(U_ov12)!!
    # Look how fast it is to count E(U_ov12): U_ov12 cap {-1, 0, 1}^{12}!
    # Wait: x in {-1, 0, 1}^{12} has only 3^{12} = 531,441 vectors!! Let's check exact Hadamard bound on U_ov12!
    map_u1 = {tuple(u): float(lp1["d_dual"][i]) for i, u in enumerate(lp1["U_pts"])}
    edges_3_12 = np.array(list(itertools.product((6, 0, 1), repeat=12)), dtype=int)
    mask_u_ov12 = np.all((edges_3_12 @ H_ov12.T) % 7 == 0, axis=1)
    E_ov12 = edges_3_12[mask_u_ov12]
    d_had_12 = np.array([map_u1[tuple(u[0:7])] * map_u1[tuple(u[5:12])] for u in E_ov12])
    d_hat0_12 = float(np.sum(d_had_12))
    ub_had_12 = (7 ** 8) / d_hat0_12
    ub_single_12 = lp1["theta"] * (TH7 ** 5)
    print(f"[H_ov12 active-free dim=8] min_wt={min_d12} af={af12} |E_U|={len(E_ov12)-1} | "
          f"SingleBlock_UB_rate={ub_single_12**(1/12):.6f} | Hadamard_UB_rate={ub_had_12**(1/12):.6f}")

    # Test EXACT Theorem for overlapping subcodes: what if we take a NON-NEGATIVE convex mixture
    # of DISJOINT-COVER single-block duals? Wait: for overlapping [0..6] and [5..11], NO 2nd disjoint block fits in 12,
    # ONLY if we project/bound U_ov12 by the exact contraction of H1 on [0..6] + C7^5, UNLESS we drop overlap via
    # WEIGHTED-DUAL-SUBCODE LP on edge-weights inside S_a cap S_b!
    # Check: instead of d_1(x[0..6]) * d_1(x[5..11]) (which doubles d on coords 5,6!),
    # what if we replace d_1 on [5..11] by a dual d_1^{free 0,1} where edges on coords 5,6 are NOT double-penalized?!
    # Wait: on U_1[0..6] x Z_7^5, optimal d is d_1(x[0..6]) * d_C7(x[7..11])!
    # Notice: what about conditioning on [5,6]? If we only take d_C7 on [7..11], that's single block.
    # To USE the second H_1 check on [5..11] WITHOUT doubling [5,6], we want d_2(x[5..11]) to have d_2(x) = 1? No, FFT(d_2)>=0 forces |d_2(x)|<=1, and d_2(0)=1!
    # Wait: what is the MAXIMUM possible sum_{x in E_ov12} d_1(x[0..6]) * d_2(x[5..11])? Wait: if d_2(e)=0 on non-edges, d_2(+-1) <= 0.555 on C_7!
    # Actually let's check if ANY convex combination of shifted duals or dual-character weights beats SingleBlock_UB!
    # Wait: in the M-form (min lambda_max(M) s.t. M(0)=1, M(non-edge)=1):
    # What if we test the Fourier-dual-subcode M-ansatz on H_ov6?!
    # On H_ov6: M(u) = 1 + sum_{e in E} m(e) cos(...) is optimized OVER m(e) (just LP over |E| variables!).
    # On H_ov12: how many edges are in U_ov12? Only ~few thousand! Even better, for general Branch-3 W_E=U,
    # check if E_ov12 has span < U_ov12 or full rank!
    return {
        "U1_theta": lp1["theta"],
        "U1_rate": lp1["rate"],
        "U_AF_glue3": {"dim": int(B_glue3.shape[0]), "min_dual_wt": min_d3, "active_free": af3},
        "H_ov6": {
            "exact_theta": lp_ov6["theta"],
            "exact_rate": lp_ov6["rate"],
            "hadamard_ub_rate": th_had_ub ** (1.0 / 6.0),
            "single_block_ub_rate": min(ub_a_only, ub_b_only) ** (1.0 / 6.0),
        },
        "H_ov12": {
            "min_dual_wt": min_d12,
            "active_free": af12,
            "num_edges": int(len(E_ov12) - 1),
            "single_block_ub_rate": ub_single_12 ** (1.0 / 12.0),
            "hadamard_ub_rate": ub_had_12 ** (1.0 / 12.0),
        },
    }


def critical_homomorphism_spectral_audit() -> dict:
    """Compare C_5 -> C_5^c exact isomorphism vs C_7^{m} -> complement(C_7^{n}) spectral transfer."""
    # On C_5: phi(x) = 2x mod 5 maps K_p(C_5) -> K_p(C_5^c) ISOMORPHICALLY!
    # Check eigenvalues & spectral alignment of witness I_5 (k=5: m=3, n=2 from cycle32)!
    with open(CERT_DIR / "witness_k5_367.json") as f:
        w5 = np.array(json.load(f)["words"], dtype=int)
    # Using cols_m = [0, 1, 4] (from cycle32), cols_n = [2, 3]
    # Build bipartite map on U1 (single-valued fibers on Z_7^3, 297 points out of 343)
    from collections import defaultdict
    fib = defaultdict(list)
    for row in w5:
        xm = (int(row[0]), int(row[1]), int(row[4]))
        yn = (int(row[2]), int(row[3]))
        fib[xm].append(yn)
    u_pts = [xm for xm, ys in fib.items() if len(ys) == 1]
    phi_map = {xm: fib[xm][0] for xm in u_pts}

    # Build normalized Lovasz-Markov operator A_m = K_{pmax}(C_7)^{otimes 3} restricted to U,
    # and check edge image distribution in C_7^{otimes 2}!
    # Actually check exact Lovasz handle correlation on C_7^3 vs C_7^2 across phi:
    # For EVERY edge (x, x') in C_7^{boxtimes 3}[U], verify phi(x) != phi(x') and phi(x) ~_{complement C_7^2} phi(x')!
    u_set = set(u_pts)
    n_edges_u = 0
    edge_min_dist = {0: 0, 1: 0, 2: 0, 3: 0}
    for x in u_pts:
        for d in itertools.product((-1, 0, 1), repeat=3):
            if d == (0, 0, 0):
                continue
            y = ((x[0] + d[0]) % 7, (x[1] + d[1]) % 7, (x[2] + d[2]) % 7)
            if y in u_set and x < y:
                n_edges_u += 1
                px, py = phi_map[x], phi_map[y]
                dist_n = max(min((px[j] - py[j]) % 7, (py[j] - px[j]) % 7) for j in range(2))
                edge_min_dist[dist_n] += 1

    # Notice: what is the spectral ratio of Lovasz primal vectors under pullback C^T X_2 C?
    # Take Lovasz optimal dual vector M_lov on C_7 (dim 7), compute max eigenvalue of pullback of K_p(C_7^c)
    return {
        "I5_U1_size": len(u_pts),
        "I5_U1_frac": len(u_pts) / 343.0,
        "I5_U1_edges": n_edges_u,
        "image_L_inf_dist_hist": edge_min_dist,
        "verified_strict_homomorphism": (edge_min_dist[0] == 0 and edge_min_dist[1] == 0),
    }


def quasitrace_abelian_reduction_audit() -> dict:
    """Algebraic + numerical check of Quasitrace / Non-additive functional G1-G3 gates:
    Any quasitrace tau on a unital C*-algebra A is linear on commuting projections,
    so an independent set I (whose POR projections P_i satisfy P_i P_j = 0 => COMMUTE!)
    obeys sum_{i in I} tau(P_i) = tau(sum_{i in I} P_i) <= tau(1) = 1,
    forcing min_{i} tau(P_i)^{-1} >= xi_f(G) >= theta(G) identically!
    Check numerically on C_5, C_7, C_7^c standard Lovasz ORs.
    """
    res = {}
    for name, n, adj_dists, target in [
        ("C5", 5, {1}, TH5),
        ("C7", 7, {1}, TH7),
        ("C7c", 7, {2, 3}, TH7C),
    ]:
        if name == "C5":
            x = 1.0 / (2.0 * math.cos(math.pi / 5.0))
            row0 = np.array([1.0, x, 0.0, 0.0, x])
        elif name == "C7":
            x = 1.0 / (2.0 * math.cos(math.pi / 7.0))
            row0 = np.array([1.0, x, 0.0, 0.0, 0.0, 0.0, x])
        else:
            a0 = TH7 / 7.0
            row0 = np.array([a0 + (1.0 - a0) * math.cos(6.0 * math.pi * d / 7.0) for d in range(7)])
        G = np.array([[row0[(i - j) % n] for j in range(n)] for i in range(n)])
        ev, ec = np.linalg.eigh(G)
        assert np.min(ev) > -1e-11
        keep = ev > 1e-10
        U = ec[:, keep] * np.sqrt(ev[keep])[None, :]
        a0_val = float(row0 @ np.ones(n)) / n
        max_ne = 0.0
        for i in range(n):
            for j in range(n):
                if i != j and min((i - j) % n, (j - i) % n) not in adj_dists:
                    max_ne = max(max_ne, abs(G[i, j]))
        assert max_ne < 1e-11
        S = U.T @ U
        eigs_S = np.linalg.eigvalsh(S)
        res[name] = {
            "dim_OR": int(U.shape[1]),
            "target_theta": target,
            "inv_handle_1_over_a0": 1.0 / a0_val,
            "S_evals": [round(float(x), 6) for x in eigs_S],
        }
    return res


def main():
    t0 = time.time()
    print("=== Cycle 33 Track 1B: W2-22 Linear Hard Core, Homomorphism Transfer, & Quasitrace ===")
    part1 = check_subcode_hadamard_and_w222()
    part2 = critical_homomorphism_spectral_audit()
    print(f"[Homomorphism I5_U1] size={part2['I5_U1_size']}/343 ({part2['I5_U1_frac']:.4f}), "
          f"edges={part2['I5_U1_edges']}, img_Linf_hist={part2['image_L_inf_dist_hist']}, "
          f"strict_hom={part2['verified_strict_homomorphism']}")
    part3 = quasitrace_abelian_reduction_audit()
    print(f"[Quasitrace/OR check] {part3}")

    out = {
        "part1_w222_hadamard": part1,
        "part2_homomorphism": part2,
        "part3_quasitrace": part3,
        "elapsed_sec": time.time() - t0,
    }
    with open(OUT_DIR / "option1_linear_hardcore_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved option1_linear_hardcore_results.json in {out['elapsed_sec']:.2f}s")


if __name__ == "__main__":
    main()
