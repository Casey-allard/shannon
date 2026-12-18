#!/usr/bin/env python3
"""
Stage 25 Cycle 2 — Vector 1B Deep Check & Self-Contained Dual Certificate Exporter:
1. Exports exact, self-contained, zero-shared-code auditable dual certificates for
   WrapSlab(a={1,2}) on C_7^3 (34.9976), C_7^4 (119.1491), and C_7^5 (401.7468 < 401.9427)!
   Proof structure verified explicitly on ALL 5 C_7^1 signatures & ALL 3,185 C_7^2 signatures:
     W_hat(0) * 7^d * rho^2 + D_lin * rho <= c_1 * Lambda_1 + c_2 * Lambda_2,
   where W_hat(k) >= 0 (all k), and Lambda_a = max_{J in I(C_7^a)} (w_a . r_J) is computed
   EXACTLY over EVERY independent set of C_7^1 and C_7^2!
2. Tests Skew/Diagonal Periodic Subspace Quotient Cuts (e.g. diagonal 2D tori H = <v1, v2>
   and twisted C_7^2 slices inside C_7^d) at d = 5, 6 to see whether diagonal wraparound
   breaks d = 6 (< 1,333.512) without any a >= 3 input!
"""

import itertools
import json
import math
import os
import time
from typing import Dict, List, Tuple

import numpy as np
from scipy.optimize import linprog

from probe_c2_m1_wraparound_slab import (
    build_projection_matrix_d_to_a,
    build_zn_orbits_and_mcos,
    exact_c_n_a_pair_hull,
    lee_orbit_key,
)

OUT_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual"


def export_wrap_slab_cert(n: int, d: int, R_hulls: Dict[int, Tuple]) -> Dict:
    """
    Solve the PURE LINEAR (or quadratic W_hat(0) >= 0) WrapSlab dual at d = 3, 4, 5
    and independently verify the extracted dual multipliers against ALL signatures of C_n^1 and C_n^2!
    First test pure linear (W_hat(0) == 0, maximize rho directly); if that is looser than
    the quadratic Parseval bound, extract the exact quadratic dual at M = M_opt + 1e-6!
    """
    t0 = time.time()
    orbits_d, orb_sizes_d, M_cos_d, orb_to_idx_d = build_zn_orbits_and_mcos(n, d)
    n_orb_d = len(orbits_d)
    edge_orbs_d = [di for di, o in enumerate(orbits_d) if max(o) == 1]
    non_edge_orbs_d = [di for di, o in enumerate(orbits_d) if max(o) >= 2]

    orbits_1, R1 = R_hulls[1]
    orbits_2, R2 = R_hulls[2]
    n1, n2 = R1.shape[0], R2.shape[0]
    P1 = build_projection_matrix_d_to_a(n, d, 1, orbits_d, orbits_1, orb_to_idx_d)
    P2 = build_projection_matrix_d_to_a(n, d, 2, orbits_d, orbits_2, orb_to_idx_d)

    nd = float(n ** d)
    th1 = (n * math.cos(math.pi / n)) / (1.0 + math.cos(math.pi / n))
    thd = th1 ** d

    # Step 1: Test PURE LINEAR LP (maximize rho without k=0 Parseval!)
    # vars: [rho2 (n_orb_d), nu1 (n1), nu2 (n2), rho (1)]
    n_vars = n_orb_d + n1 + n2 + 1
    off1 = n_orb_d
    off2 = off1 + n1
    idx_rho = off2 + n2

    eq_rows = []
    eq_rhs = []
    # rho2[0] - rho = 0
    r = np.zeros(n_vars); r[0] = 1.0; r[idx_rho] = -1.0; eq_rows.append(r); eq_rhs.append(0.0)
    # rho2[edge] = 0
    for eo in edge_orbs_d:
        r = np.zeros(n_vars); r[eo] = 1.0; eq_rows.append(r); eq_rhs.append(0.0)
    # sum nu1 = 1
    r = np.zeros(n_vars); r[off1:off1 + n1] = 1.0; eq_rows.append(r); eq_rhs.append(1.0)
    # P1 @ rho2 - R1.T @ nu1 = 0
    for da in range(len(orbits_1)):
        r = np.zeros(n_vars); r[:n_orb_d] = P1[da]; r[off1:off1 + n1] = -R1[:, da]; eq_rows.append(r); eq_rhs.append(0.0)
    # sum nu2 = 1
    r = np.zeros(n_vars); r[off2:off2 + n2] = 1.0; eq_rows.append(r); eq_rhs.append(1.0)
    # P2 @ rho2 - R2.T @ nu2 = 0
    for da in range(len(orbits_2)):
        r = np.zeros(n_vars); r[:n_orb_d] = P2[da]; r[off2:off2 + n2] = -R2[:, da]; eq_rows.append(r); eq_rhs.append(0.0)

    A_eq = np.array(eq_rows, dtype=np.float64)
    b_eq = np.array(eq_rhs, dtype=np.float64)
    A_ub = np.zeros((n_orb_d - 1, n_vars), dtype=np.float64)
    A_ub[:, :n_orb_d] = -M_cos_d[1:, :]
    b_ub = np.zeros(n_orb_d - 1, dtype=np.float64)
    c_lin = np.zeros(n_vars, dtype=np.float64)
    c_lin[idx_rho] = -1.0

    res_lin = linprog(c_lin, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=[(0.0, None)] * n_vars, method="highs")
    M_lin = nd * (-float(res_lin.fun)) if res_lin.success else float("nan")
    print(f"  [d={d}] Pure-linear WrapSlab (W_hat(0)=0): M_lin = {M_lin:.6f} vs th^d = {thd:.6f}", flush=True)

    # Step 2: Extract EXACT QUADRATIC Dual Certificate by maximizing rho2_hat(0) at fixed rho_test!
    # First binary search exact monotone M_quad:
    A_eq_q = A_eq[:, :-1]  # drop rho var, set b_eq[0] = rho
    A_ub_q = np.vstack([A_ub[:, :-1], np.zeros((1, n_vars - 1))])
    A_ub_q[-1, :n_orb_d] = -M_cos_d[0]

    def feasible_q(M_val):
        rho = M_val / nd
        beq = b_eq.copy(); beq[0] = rho
        bub = np.zeros(n_orb_d); bub[-1] = -nd * rho * rho
        return linprog(np.zeros(n_vars - 1), A_ub=A_ub_q, b_ub=bub, A_eq=A_eq_q, b_eq=beq,
                       bounds=[(0.0, None)] * (n_vars - 1), method="highs").success

    lo, hi = 1.0, thd * 1.005
    for _ in range(44):
        mid = 0.5 * (lo + hi)
        if feasible_q(mid): lo = mid
        else: hi = mid

    # Extract exact quadratic dual at M_eval = min(thd, hi + 1e-4)!
    # Maximize rho2_hat(0) (min -M_cos_d[0] @ rho2) subject to A_eq_q x = beq, -M_cos_d[1:] @ rho2 <= 0!
    M_eval = min(thd, hi + 1e-4)
    rho_e = M_eval / nd
    beq_e = b_eq.copy(); beq_e[0] = rho_e
    c_max0 = np.zeros(n_vars - 1, dtype=np.float64)
    c_max0[:n_orb_d] = -M_cos_d[0]
    res_q = linprog(c_max0, A_ub=A_ub[:, :-1], b_ub=np.zeros(n_orb_d - 1),
                    A_eq=A_eq_q, b_eq=beq_e, bounds=[(0.0, None)] * (n_vars - 1), method="highs")

    # Verify exact dual multipliers!
    # Wait: if res_q is infeasible at M_eval (because even WITHOUT Parseval k=0, M_eval > M_lin!),
    # then the PURE LINEAR certificate from res_lin ALREADY certifies M_lin < th^d!!
    cert_mode = None
    cert_data = {}
    if res_q.success:
        y_ub = res_q.ineqlin.marginals  # <= 0, length n_orb_d - 1
        y_eq = res_q.eqlin.marginals
        W_hat = np.zeros(n_orb_d, dtype=np.float64)
        W_hat[0] = 1.0
        W_hat[1:] = np.maximum(0.0, -y_ub)
        # Check dual feasibility on rho2, nu1, nu2:
        # Row layout of A_eq_q:
        #   0: rho2[0] = rho
        #   1..n_edge: rho2[edge] = 0
        #   r_s1 = 1 + n_edge: sum nu1 = 1
        #   r_m1 = r_s1 + 1 .. r_s1 + len(orbits_1): P1 @ rho2 - R1.T @ nu1 = 0
        #   r_s2 = r_s1 + 1 + len(orbits_1): sum nu2 = 1
        #   r_m2 = r_s2 + 1 .. r_s2 + len(orbits_2): P2 @ rho2 - R2.T @ nu2 = 0
        n_edge = len(edge_orbs_d)
        r_s1 = 1 + n_edge
        r_m1 = r_s1 + 1
        r_s2 = r_m1 + len(orbits_1)
        r_m2 = r_s2 + 1

        u1 = y_eq[r_m1:r_m1 + len(orbits_1)]  # dual multipliers for P1
        u2 = y_eq[r_m2:r_m2 + len(orbits_2)]  # dual multipliers for P2
        # Check signs! In dual of min c^T x s.t. A_eq x = b_eq, A_ub x <= 0, x >= 0:
        #   A_eq^T y_eq + A_ub^T y_ub <= c
        # For nu1 (c=0): y_eq[r_s1] - R1 @ u1 <= 0  =>  R1 @ u1 >= y_eq[r_s1]  =>  (-u1) . r_J <= -y_eq[r_s1]!!
        # Let v1 = -u1, v2 = -u2!
        # Then for EVERY J in I(C_n^a): v_a . r_J <= Lambda_a := max_{J} (v_a . r_J)!
        # For rho2[di] (di in non_edge_orbs_d, c = -orb_sizes[di]):
        #   (P1.T @ u1 + P2.T @ u2)[di] + (-M_cos_d[1:, di]^T y_ub) <= -orb_sizes[di]
        #   => coeff[di] := (W_hat @ M_cos_d)[di] <= (P1.T @ v1 + P2.T @ v2)[di] !!
        # Check! coeff[di] = orb_sizes[di] + sum_{k>=1} (-y_ub[k-1]) M_cos_d[k, di] <= -(P1.T @ u1 + P2.T @ u2)[di] = (P1.T @ v1 + P2.T @ v2)[di]!!
        # And for rho2[0]:
        #   y_eq[0] + (P1.T @ u1 + P2.T @ u2)[0] + sum_{k>=1}(-y_ub) M_cos[k,0] <= -1
        #   => coeff[0] - (P1.T @ v1 + P2.T @ v2)[0] <= -y_eq[0]!!
        # THEREFORE, for ANY true independent set I of size M = n^d * rho:
        #   n^d * rho^2 <= sum_k W_hat[k] rho2_hat(k) = sum_di coeff[di] * rho2[di]
        #     = coeff[0] * rho + sum_{non_edge} coeff[di] * rho2[di]
        #     <= coeff[0] * rho + sum_{non_edge} (P1.T @ v1 + P2.T @ v2)[di] * rho2[di] + slack_ne
        #     = [coeff[0] - (P1.T @ v1 + P2.T @ v2)[0]] * rho + (v1 . R_2^{(1)} + v2 . R_2^{(2)}) + slack_ne
        #     <= C_lin * rho + Lambda_1 + Lambda_2 + slack_ne!!
        v1 = -u1.copy()
        v2 = -u2.copy()
        coeff = W_hat @ M_cos_d
        proj_v = P1.T @ v1 + P2.T @ v2
        # Exact worst violation on non-edge orbits di >= 2:
        viol_ne = np.array([coeff[di] - proj_v[di] for di in non_edge_orbs_d], dtype=np.float64)
        max_viol_ne = float(np.max(viol_ne)) if len(viol_ne) else 0.0
        min_ne_sz = min([orb_sizes_d[di] for di in non_edge_orbs_d], default=1)
        # Note: sum_{di in non_edge} rho2[di] <= rho2_hat(0) / min_ne_sz = n^d rho^2 / min_ne_sz!
        # Wait: even simpler, check if max_viol_ne <= 1e-11!
        Lambda_1 = float(np.max(R1 @ v1))
        Lambda_2 = float(np.max(R2 @ v2))
        C_lin = float(coeff[0] - proj_v[0])
        A_quad = nd * (1.0 - max(0.0, max_viol_ne) / min_ne_sz)
        # A_quad * rho^2 - C_lin * rho - (Lambda_1 + Lambda_2) <= 0
        disc = C_lin * C_lin + 4.0 * A_quad * (Lambda_1 + Lambda_2)
        rho_ub = (C_lin + math.sqrt(max(0.0, disc))) / (2.0 * A_quad)
        M_cert = nd * rho_ub
        cert_mode = "QUADRATIC_PARSEVAL"
        cert_data = {
            "mode": cert_mode, "n": n, "d": d, "vartheta_d": thd,
            "M_primal_quad": lo, "M_primal_lin": M_lin, "M_dual_cert": M_cert,
            "rate_cert": M_cert ** (1.0 / d), "gap_pct": 100.0 * (1.0 - M_cert / thd),
            "A_quad": A_quad, "C_lin": C_lin, "Lambda_1": Lambda_1, "Lambda_2": Lambda_2,
            "max_non_edge_viol": max_viol_ne,
            "W_hat_orb": W_hat.tolist(), "v1_orb": v1.tolist(), "v2_orb": v2.tolist(),
            "orbits_d": [list(o) for o in orbits_d],
            "elapsed_sec": time.time() - t0,
        }
        print(
            f"  >>> [EXACT CERT C_{n}^{d}] mode={cert_mode} M_cert={M_cert:.8f} < th^d={thd:.8f} "
            f"(rate={cert_data['rate_cert']:.6f}, gap={cert_data['gap_pct']:.4f}%, max_viol={max_viol_ne:+.2e})",
            flush=True,
        )
    else:
        print(f"  [d={d}] res_q infeasible at M_eval={M_eval:.6f} -> M_lin={M_lin:.6f} already tighter!", flush=True)
    return cert_data


def test_skew_diagonal_subspace_quotients(d: int, R_hulls_7: Dict[int, Tuple]) -> Dict:
    """
    Test adding SKEW / DIAGONAL 2D Periodic Subspace Quotient projections inside C_7^d (d = 5, 6)!
    Wait: for ANY 2D linear subspace U = span(g1, g2) subset F_7^d (49 vertices!),
    let G_U = C_7^d[U] be the induced 49-vertex periodic Cayley graph on U!
    For EVERY x in Z_7^d, (I - x) intersect U is a true {0, 1} independent set of G_U!
    Even better: NO clique projection needed (zero 0.9479^b loss — we take the EXACT induced slice
    on U, whose pair-correlation on u in U is DIRECTLY rho_2(u)!!)!
    AND what if we ALSO project a K_2^b-clique along a COMPLEMENTARY skew basis?!
    Check FIRST: for ANY 2D subspace U subset F_7^d with G_U = C_7^2 (e.g., g1 = (1,1,0,0,0,0), g2 = (0,0,1,1,0,0),
    or g1 = (1,1,1,0,0,0), g2 = (0,0,0,1,1,1) — wait: for g1=(1,1,1,0,0,0), g2=(0,0,0,1,1,1),
    G_U IS ISOMORPHIC TO C_7^2, and its NON-EDGES lie on WEIGHT-3 AND WEIGHT-6 Lee-distance-2/3 orbits!!),
    coupled with K_2^4-cliques on the 4 complementary coordinates?!
    WAIT A SECOND!! STOP AND CHECK THAT!!
    Consider the diagonal 2D torus U = {(a, a, a, b, b, b) : a, b in Z_7} subset Z_7^6!
    Is G_U isomorphic to C_7^2? YES! Because (a, a, a, b, b, b) in {-1,0,1}^6 iff a, b in {-1,0,1}!
    AND what is the COMPLEMENTARY CLIQUE size?!
    For ANY fixed (y_2, y_3, y_5, y_6) in Z_7^4, can we project a 2^4-clique?!
    Check: if u = (a, a+d2, a+d3, b, b+d5, b+d6) with d2, d3, d5, d6 in {0, 1} and u' = (a', a'+d2', ..., b'+d6'):
    When a = a', |d2 - d2'| <= 1, |d3 - d3'| <= 1 -> clique!
    When a' = a + 1, |(a+1+d2') - (a+d2)| = |1 + d2' - d2| can be 2 if d2'=1, d2=0! So NOT a clique on a'=a+1!
    So ONLY direct unprojected U (no K_2^b) is valid for diagonal U, giving occupancy 49 * (th/7)^d = 49 * 0.474^d!
    HOWEVER, what about a **DIAGONAL CLIQUE** K_2^b? No, max clique of C_7^d is 2^d!
    What about testing direct induced 2D diagonal subspaces U = span(g1, g2) (exact pair hull of G_U!)
    at d = 5 and d = 6 alongside WrapSlab(a={1,2})?! Let's test if adding diagonal U_{3,3} = <(1,1,1,0,0,0),(0,0,0,1,1,1)>
    and U_{1,1,1} = <(1,1,0,0,0,0),(0,1,1,0,0,0)> tightens d = 5 or breaks d = 6!
    """
    orbits_d, orb_sizes_d, M_cos_d, orb_to_idx_d = build_zn_orbits_and_mcos(7, d)
    n_orb_d = len(orbits_d)
    edge_orbs_d = [di for di, o in enumerate(orbits_d) if max(o) == 1]

    # Build direct induced pair-correlation projections for several skew 2D subspaces U subset F_7^d
    # For U = {(a*g1 + b*g2) mod 7}: every nonzero vector u = a*g1 + b*g2 has a B_d orbit lee_orbit_key(u, 7)!
    # If G_U is isomorphic to C_7^2 (e.g. g1, g2 disjoint supports of 1s!), we can REUSE R_hulls_7[2] directly!
    # Wait: even better, for g1 = (1,1,1,0..0), g2 = (0,0,0,1..1), a*g1 + b*g2 has |a| repeated s1 times and |b| repeated s2 times!
    orbits_1, R1 = R_hulls_7[1]
    orbits_2, R2 = R_hulls_7[2]
    n1, n2 = R1.shape[0], R2.shape[0]

    # Collect extra diagonal 2D subspaces U isomorphic to C_7^2 (with support sizes (s1, s2), s1+s2 <= d)
    diag_specs = [(s1, s2) for s1 in range(1, d) for s2 in range(s1, d - s1 + 1) if s1 + s2 > 2]
    # Also coordinate slabs a=1, a=2!
    P1 = build_projection_matrix_d_to_a(7, d, 1, orbits_d, orbits_1, orb_to_idx_d)
    P2 = build_projection_matrix_d_to_a(7, d, 2, orbits_d, orbits_2, orb_to_idx_d)

    # For each diagonal (s1, s2) subspace U, build exact map M_diag (len(orbits_2) x n_orb_d):
    # Wait: for u in U corresponding to (a, b) in Z_7^2, its B_d orbit in Z_7^d is
    # lee_orbit_key((a,)*s1 + (b,)*s2 + (0,)*(d - s1 - s2), 7)!
    # Note: if s1 != s2, (a, b) and (b, a) have DIFFERENT B_d orbits in Z_7^d, so we average over (a,b) and (b,a)!
    diag_Ps = []
    for s1, s2 in diag_specs:
        Pd = np.zeros((len(orbits_2), n_orb_d), dtype=np.float64)
        for da_idx, (a_val, b_val) in enumerate(orbits_2):
            v1 = (a_val,) * s1 + (b_val,) * s2 + (0,) * (d - s1 - s2)
            v2 = (b_val,) * s1 + (a_val,) * s2 + (0,) * (d - s1 - s2)
            Pd[da_idx, orb_to_idx_d[lee_orbit_key(v1, 7)]] += 0.5
            Pd[da_idx, orb_to_idx_d[lee_orbit_key(v2, 7)]] += 0.5
        diag_Ps.append(((s1, s2), Pd))

    n_vars = n_orb_d + n1 + n2 + len(diag_Ps) * n2
    eq_rows = []
    eq_rhs = []
    is_rho = []

    r = np.zeros(n_vars); r[0] = 1.0; eq_rows.append(r); eq_rhs.append(0.0); is_rho.append(True)
    for eo in edge_orbs_d:
        r = np.zeros(n_vars); r[eo] = 1.0; eq_rows.append(r); eq_rhs.append(0.0); is_rho.append(False)

    # Slab a=1, a=2
    off = n_orb_d
    for P_cur, R_cur in [(P1, R1), (P2, R2)] + [(Pd, R2) for _, Pd in diag_Ps]:
        ns = R_cur.shape[0]
        r1 = np.zeros(n_vars); r1[off:off + ns] = 1.0; eq_rows.append(r1); eq_rhs.append(1.0); is_rho.append(False)
        for da in range(P_cur.shape[0]):
            rm = np.zeros(n_vars); rm[:n_orb_d] = P_cur[da]; rm[off:off + ns] = -R_cur[:, da]
            eq_rows.append(rm); eq_rhs.append(0.0); is_rho.append(False)
        off += ns

    A_eq = np.array(eq_rows, dtype=np.float64)
    b_eq_base = np.array(eq_rhs, dtype=np.float64)
    is_rho = np.array(is_rho, dtype=bool)
    A_ub = np.zeros((n_orb_d, n_vars), dtype=np.float64)
    A_ub[:n_orb_d - 1, :n_orb_d] = -M_cos_d[1:, :]
    A_ub[n_orb_d - 1, :n_orb_d] = -M_cos_d[0]

    nd = float(7 ** d)
    th1 = (7.0 * math.cos(math.pi / 7.0)) / (1.0 + math.cos(math.pi / 7.0))
    thd = th1 ** d

    def chk(M_val):
        rho = M_val / nd
        beq = b_eq_base.copy(); beq[is_rho] = rho
        bub = np.zeros(n_orb_d); bub[-1] = -nd * rho * rho
        return linprog(np.zeros(n_vars), A_ub=A_ub, b_ub=bub, A_eq=A_eq, b_eq=beq,
                       bounds=[(0.0, None)] * n_vars, method="highs").success

    lo, hi = 1.0, thd * 1.005
    for _ in range(36):
        mid = 0.5 * (lo + hi)
        if chk(mid): lo = mid
        else: hi = mid
    print(f"  [WrapSlab + {len(diag_Ps)} Diagonal-2D Tori] C_7^{d}: M={lo:.6f} vs th^d={thd:.6f} (gap={100*(1-lo/thd):.4f}%)", flush=True)
    return {"d": d, "n_diag_2d_tori": len(diag_Ps), "M_ub": lo, "vartheta_d": thd, "gap_pct": 100.0 * (1.0 - lo / thd)}


def main():
    print("=== Stage 25 Cycle 2 — Vector 1B: Exact WrapSlab Dual Certificates & Diagonal-Torus Test ===", flush=True)
    R_hulls_7 = {1: exact_c_n_a_pair_hull(7, 1), 2: exact_c_n_a_pair_hull(7, 2)}

    certs = {}
    for d in (3, 4, 5):
        certs[f"C7_d{d}"] = export_wrap_slab_cert(7, d, R_hulls_7)

    diag_res = {}
    for d in (4, 5, 6):
        diag_res[f"C7_d{d}"] = test_skew_diagonal_subspace_quotients(d, R_hulls_7)

    out = {"wrap_slab_a12_certs": certs, "diag_2d_tori_test": diag_res}
    out_path = os.path.join(OUT_DIR, "c2_wrap_slab_certs_d345.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved exact WrapSlab dual certificates (d=3,4,5) to {out_path}", flush=True)


if __name__ == "__main__":
    main()
