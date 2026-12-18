#!/usr/bin/env python3
"""
Gen 6 Phase D — Targeted Mutation & Audit Probes (`G6-D1`, `G6-D2`, `G6-D3`) addressing #82 & #83:
  - G6-D1 (`@theorist-spectrum`): Exact Thm S19 Farkas cone L^2 / Schrijver (0 <= q_xi <= 1) audit
          on tight pk(8,2) (incl. U_{8,2}) vs non-tight pk(10,3), pk(11,3):
            * Does U_{8,2} remain tight under Schrijver box 0 <= q_xi <= 1 (theta' == theta^8)?
            * Exact ||q||_inf, ||q||_2^2, |supp(q)|, and Parseval ratio N*||q||_2^2 / ((l0-1)^2 + 2|E_0|)!
  - G6-D2 (`@theorist-wild`): Thm W14.4 General Matrix Lovasz Compensator Z_r x Gamma on:
            * 3-cluster q=6, d=1 (m=3, rank-2 Gamma, Tr <= 2/5) at r=2 (full-matrix audit!) & r=3
            * 3-cluster q=9, d=2 (m=3, rank-2 Gamma, Tr <= 2/7) at r=3
            * Asymmetric non-isotropic 3-cluster q=6, d=1 (eta_12=0.0, eta_13=0.1, eta_23=0.3)
              using general spectral Gamma = (1/(q-d)) * (E[B|_{V_perp}])_+ at r=2 (audit!) & r=3!
  - G6-D3 (`@theorist-fourier`): Exact bigint Delta_v(W_m) = v_p(1+c(W_m)) - (3r-n) & |Z(W_m)|
          on Thm S16(b)'s GV-lifted family W_m = W_3^{+m} + iota(C) at (6,3), (9,4), (12,5)!
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import linprog

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen5/oracle")
import probe_gen5_baseline as g5b
import probe_phase_d_aniso as pd5a
sys.path.insert(0, str(Path(__file__).parent))
import probe_spectrum_g6 as ps6
import probe_wild_g6 as pw6

PI = math.pi
THETA7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
C1 = 1.0 / (2.0 * math.cos(PI / 7.0))


# =============================================================================
# Probe G6-D1: Thm S19 Farkas Schrijver Box (0 <= q_xi <= 1) & L^2 Anatomy on Tight pk(8,2)
# =============================================================================

def run_g6_d1() -> Dict[str, Any]:
    print("=== Probe G6-D1: Thm S19 Farkas Cone Schrijver Box (0<=q<=1) & L^2 Anatomy on pk(8,2) ===")
    t0 = time.perf_counter()
    rng = np.random.default_rng(6363)
    Ps_82 = pd5a.sample_3color_pk(2, 6, 15, rng, enforce_d5=True)
    Ps_82[0] = np.array([[0, 5, 0, 3, 2, 1], [2, 4, 3, 5, 1, 6]], dtype=np.int64)

    rows = []
    for idx_p, P in enumerate(Ps_82):
        G_ok, _, wt, _ = ps6.get_edges_and_tau1(P)
        nz_tot, Z_all = ps6.get_all_zero_cosets_fft(P, max_keep=5000, rng=rng)
        # Extract unique unordered nonzero edge pairs E0 and unordered zero-coset pairs Z_pairs
        nz_rows = G_ok[np.any(G_ok != 0, axis=1)]
        seen_e, E0 = set(), []
        for row in nz_rows:
            t = tuple(int(x) for x in row)
            tn = tuple((-int(x)) % 7 for x in row)
            c = min(t, tn)
            if c not in seen_e:
                seen_e.add(c); E0.append(c)
        E0 = np.array(E0, dtype=np.int64)

        seen_z, Zp = set(), []
        for row in Z_all:
            t = tuple(int(x) for x in row)
            tn = tuple((-int(x)) % 7 for x in row)
            c = min(t, tn)
            if c not in seen_z:
                seen_z.add(c); Zp.append(c)
        Zp = np.array(Zp, dtype=np.int64)
        if len(Zp) == 0:
            continue

        cos_tab = np.cos(2.0 * PI * np.arange(7) / 7.0)
        # Careful with +- pairing! For each unordered pair {z, -z}, q_z = q_{-z} = q_pair / 2:
        # sum_{z in Z} q_z e^{2pi i <z, e>/7} = sum_{pair} (2 q_z) cos(2pi <z, e>/7) = sum_{pair} q_pair cos(...) == -1!
        # So in terms of q_pair = 2 q_z:
        #   sum q_pair = l0 - 1,  and Schrijver 0 <= q_z <= 1 <=> 0 <= q_pair <= 2!
        C_mat = cos_tab[(E0 @ Zp.T) % 7]  # (m_e, m_zp)
        # 1. Pure Lovasz Farkas (q_pair >= 0, minimize L_inf = max q_pair via epigraph t: q_pair <= t, min t!)
        m_z = C_mat.shape[1]
        # Variables: [q_pair (m_z), t (1)]
        A_eq_linf = np.hstack([C_mat, np.zeros((C_mat.shape[0], 1))])
        b_eq_linf = -np.ones(C_mat.shape[0])
        # q_pair - t <= 0
        A_ub_linf = sp.hstack([sp.eye(m_z, format="csr"), sp.csr_matrix(np.full((m_z, 1), -1.0))], format="csr")
        b_ub_linf = np.zeros(m_z)
        c_linf = np.zeros(m_z + 1); c_linf[-1] = 1.0
        res = linprog(c_linf, A_ub=A_ub_linf, b_ub=b_ub_linf, A_eq=A_eq_linf, b_eq=b_eq_linf, bounds=(0.0, None), method="highs")
        if not res.success:
            continue
        q_pair = res.x[:m_z]
        q_z_max = float(res.x[-1]) / 2.0  # exact min possible max_{z in Z} q_z!
        l0_val = float(np.sum(C1 ** wt))
        sum_q = float(np.sum(q_pair))
        # Parseval check: sum_{z in Z} q_z^2 = sum_{pair} 2 * (q_pair/2)^2 = 0.5 * sum(q_pair^2)
        q2_norm = 0.5 * float(np.sum(q_pair ** 2))
        N = 7 ** 6
        pars_lb = ((l0_val - 1.0) ** 2 + 2.0 * len(E0)) / float(N)
        rec = {
            "idx": idx_p, "name": "U_{8,2}" if idx_p == 0 else f"pk(8,2)#{idx_p}",
            "n_edges_pairs": len(E0), "n_Z_tot": nz_tot, "l0_minus_1": l0_val - 1.0,
            "sum_q_check": sum_q, "min_possible_max_qz": q_z_max,
            "schrijver_tight_theta_prime": (q_z_max <= 1.0 + 1e-6),
            "q_l2_sq": q2_norm, "parseval_l2_lb": pars_lb,
            "support_pairs": int(np.sum(q_pair > 1e-7)),
        }
        rows.append(rec)
        print(
            f"  [{rec['name']:10s}] |E0|={len(E0):3d}, |Z|={nz_tot:4d}, l0-1={l0_val-1:.4f} | "
            f"min_max(q_z)={q_z_max:.6f} (Schrijver tight={rec['schrijver_tight_theta_prime']}) | "
            f"||q||_2^2={q2_norm:.5f} (Pars LB={pars_lb:.5f}, |supp|={rec['support_pairs']})"
        )
    return {"tight_pk82_rows": rows, "elapsed_s": time.perf_counter() - t0}


# =============================================================================
# Probe G6-D2: Thm W14.4 General Matrix Compensator Z_r x Gamma (m=3 & Asymmetric!)
# =============================================================================

def eval_matrix_compensator_case(
    name: str,
    r: int,
    q: int,
    d: int,
    E_B: np.ndarray,
    block_sampler,
    rng: np.random.Generator,
    do_full_audit: bool = False,
) -> Dict[str, Any]:
    """
    General Thm W14.4 Matrix Lovasz Compensator:
      Given expected q x q block E_B (with E_B 1 = d 1), restrict E_B to V_perp_1 (dim q-1):
        E_perp = U_p1^T E_B U_p1  (symmetric (q-1) x (q-1)).
      Set Gamma_perp = (1 / (q - d)) * (E_perp)_+  (exact PSD positive part!!).
      Then A_comp = J_{7^r} x P_0 + Z_r x Gamma + (alpha_res I_{V_perp} + A_base x Gamma - (1/(q-d)) A_H|_{V_perp}) >= 0
      vanishes IDENTICALLY on E(H), giving:
        q * 7^r / (th(H) * th_r) <= (1 + Tr(Gamma)*(th_r - 1) + (q - 1) * alpha_res) / th_r!!
    """
    tc = time.perf_counter()
    pts, offs, _ = pw6.build_base_pairs(r, dense=False)
    n7 = 7 ** r
    th_r = THETA7 ** r
    pows = 7 ** np.arange(r - 1, -1, -1, dtype=np.int64)
    A_base = np.zeros((n7, n7), dtype=np.int8)
    for t in range(n7):
        nbrs = ((pts[t][None, :] + offs) % 7) @ pows
        A_base[t, nbrs] = 1
    u_pairs = np.argwhere(np.triu(A_base, 1) == 1)

    # Orthonormal basis U_p1 (q x (q-1)) of 1_q^perp
    u0 = np.ones((q, 1)) / math.sqrt(q)
    U_full, _, _ = np.linalg.svd(u0, full_matrices=True)
    if U_full[0, 0] < 0:
        U_full[:, 0] = -U_full[:, 0]
    U_p1 = U_full[:, 1:]  # q x (q-1)
    qm1 = q - 1

    # Optimal spectral Gamma_perp = (1/(q-d)) * (U_p1^T E_B U_p1)_+
    E_perp = 0.5 * (U_p1.T @ E_B @ U_p1 + (U_p1.T @ E_B @ U_p1).T)
    ev_e, vec_e = np.linalg.eigh(E_perp)
    ev_pos = np.maximum(0.0, ev_e)
    Gamma_perp = (vec_e * (ev_pos / float(q - d))) @ vec_e.T
    tr_Gamma = float(np.sum(ev_pos)) / float(q - d)
    rank_Gamma = int(np.sum(ev_pos > 1e-10))
    # Scalar baseline: mu_scal = max(0, max(ev_e)) / (q - d) on ALL (q-1) modes!
    mu_scal = float(np.max(ev_pos)) / float(q - d)

    # Assemble A_H|_{V_perp} in (qm1 * n7) basis
    rows_p, cols_p, data_p = [], [], []
    B_list = []
    for (u, v) in u_pairs:
        B = block_sampler(rng)
        if do_full_audit:
            B_list.append((int(u), int(v), B))
        Bp = U_p1.T @ B @ U_p1
        for a in range(qm1):
            for b in range(qm1):
                if abs(Bp[a, b]) > 1e-12:
                    rows_p.append(qm1 * u + a); cols_p.append(qm1 * v + b); data_p.append(Bp[a, b])
                    rows_p.append(qm1 * v + b); cols_p.append(qm1 * u + a); data_p.append(Bp[a, b])
    A_pp = sp.csr_matrix((data_p, (rows_p, cols_p)), shape=(qm1 * n7, qm1 * n7), dtype=np.float64) / float(q - d)
    A_base_sp = sp.csr_matrix(A_base, dtype=np.float64)

    # 1. Scalar W14.1(2) via zero-RAM LinearOperator!
    dim_p = qm1 * n7
    def mv_scal(v: np.ndarray) -> np.ndarray:
        V = v.reshape(n7, qm1)
        return (A_pp @ v) - mu_scal * (A_base_sp @ V).ravel()
    op_scal = spla.LinearOperator((dim_p, dim_p), matvec=mv_scal, dtype=np.float64)
    alpha_scal = max(0.0, float(spla.eigsh(op_scal, k=1, which="LA", tol=1e-10, return_eigenvectors=False)[0]))
    ub_scal = (1.0 + qm1 * mu_scal * (th_r - 1.0) + qm1 * alpha_scal) / th_r

    # 2. General Matrix Compensator Z_r x Gamma via zero-RAM LinearOperator!
    def mv_mat(v: np.ndarray) -> np.ndarray:
        V = v.reshape(n7, qm1)
        return (A_pp @ v) - ((A_base_sp @ V) @ Gamma_perp.T).ravel()
    op_mat = spla.LinearOperator((dim_p, dim_p), matvec=mv_mat, dtype=np.float64)
    alpha_mat = max(0.0, float(spla.eigsh(op_mat, k=1, which="LA", tol=1e-10, return_eigenvectors=False)[0]))
    ub_mat = (1.0 + tr_Gamma * (th_r - 1.0) + qm1 * alpha_mat) / th_r

    audit_lmin, audit_edge = None, None
    if do_full_audit:
        N = q * n7
        A_H_full = np.zeros((N, N), dtype=np.float64)
        for u, v, B in B_list:
            A_H_full[q * u:q * u + q, q * v:q * v + q] = B
            A_H_full[q * v:q * v + q, q * u:q * u + q] = B.T
        P0_1 = np.ones((q, q)) / float(q)
        Pp_1 = np.eye(q) - P0_1
        Gamma_q = U_p1 @ Gamma_perp @ U_p1.T
        Z_r = pw6.build_Z_r(r)
        P_p_full = np.kron(np.eye(n7), Pp_1)
        A_comp = (
            np.kron(np.ones((n7, n7)), P0_1)
            + np.kron(Z_r, Gamma_q)
            + alpha_mat * P_p_full
            + np.kron(A_base.astype(np.float64), Gamma_q)
            - (P_p_full @ A_H_full @ P_p_full) / float(q - d)
        )
        audit_edge = float(np.max(np.abs(A_comp[A_H_full > 0.5])))
        audit_lmin = float(np.linalg.eigvalsh(A_comp)[0])
        assert audit_edge < 1e-12 and audit_lmin >= -1e-10, f"Audit failed: {audit_edge}, {audit_lmin}"

    return {
        "name": name, "r": r, "q": q, "d": d, "N": q * n7,
        "rank_Gamma": rank_Gamma, "Tr_Gamma": tr_Gamma, "asympt_limit": tr_Gamma,
        "UB_scalar": ub_scal, "UB_matrix_Gamma": ub_mat,
        "audit_lmin": audit_lmin, "audit_edge": audit_edge,
        "elapsed_s": time.perf_counter() - tc,
    }


def run_g6_d2() -> List[Dict[str, Any]]:
    print("\n=== Probe G6-D2: Thm W14.4 Matrix Compensator Z_r x Gamma on m=3 Clusters & Asymmetric Coupling ===")
    rng = np.random.default_rng(6767)
    out = []

    # Case 1: 3-cluster q=6, d=1 (clusters {0,1}, {2,3}, {4,5}, eta=0.0 -> 3 disjoint mixing 2-covers!)
    # E_B: 1/2 on each 2x2 diagonal block, 0 elsewhere => E_perp has two +1 eigenvalues (rank 2) and three 0 eigenvalues!
    E_B_3c6_0 = np.kron(np.eye(3), np.full((2, 2), 0.5))
    def samp_3c6_0(r_g):
        B = np.zeros((6, 6))
        for c in range(3):
            p = int(r_g.integers(0, 2))
            B[2 * c, 2 * c + p] = B[2 * c + 1, 2 * c + (1 - p)] = 1.0
        return B

    for r_v in [2, 3]:
        rec = eval_matrix_compensator_case("3-cluster q=6 d=1 (eta=0.0)", r_v, 6, 1, E_B_3c6_0, samp_3c6_0, rng, do_full_audit=(r_v == 2))
        out.append(rec)

    # Case 2: 3-cluster q=9, d=2 (clusters of size 3, eta=0.0 -> 3 disjoint mixing (3,2)-blowups!)
    # Each 3x3 block is random 2-regular bipartite (J_3 - random perm) -> E_B = (2/3) J_3 on each cluster!
    # E_perp has two +2 eigenvalues (rank 2) and six 0 eigenvalues! Tr(Gamma) = 2 * 2 / 7 = 4/7 = 0.5714 < 1!
    E_B_3c9_0 = np.kron(np.eye(3), np.full((3, 3), 2.0 / 3.0))
    perms3 = list(itertools.permutations(range(3)))
    def samp_3c9_0(r_g):
        B = np.zeros((9, 9))
        for c in range(3):
            perm = perms3[int(r_g.integers(0, 6))]
            blk = np.ones((3, 3))
            for i_p, j_p in enumerate(perm):
                blk[i_p, j_p] = 0.0
            B[3 * c:3 * c + 3, 3 * c:3 * c + 3] = blk
        return B
    rec = eval_matrix_compensator_case("3-cluster q=9 d=2 (eta=0.0)", 3, 9, 2, E_B_3c9_0, samp_3c9_0, rng, do_full_audit=False)
    out.append(rec)

    # Case 3: ASYMMETRIC non-isotropic 3-cluster q=6, d=1!
    # Probabilities of cluster-level permutation:
    #   id (stay): 0.60, swap(1,2): 0.00, swap(1,3): 0.10, swap(2,3): 0.30! (within each matched 2x2 pair, random perm!)
    # Exact cluster-level expected transition matrix P_cl:
    #   P_cl = 0.60*I_3 + 0.10*S_{02} + 0.30*S_{12}
    #   (diagonal = [0.90, 0.70, 0.60] — wait: S_{02} fixes 1, S_{12} fixes 0 -> diag = [0.90, 0.70, 0.60]!)
    P_cl = np.array([
        [0.90, 0.00, 0.10],
        [0.00, 0.70, 0.30],
        [0.10, 0.30, 0.60],
    ], dtype=np.float64)
    E_B_asym = np.kron(P_cl, np.full((2, 2), 0.5))
    def samp_asym(r_g):
        u = float(r_g.random())
        if u < 0.60:
            mp = [0, 1, 2]
        elif u < 0.70:
            mp = [2, 1, 0]
        else:
            mp = [0, 2, 1]
        B = np.zeros((6, 6))
        for c in range(3):
            c2 = mp[c]
            p = int(r_g.integers(0, 2))
            B[2 * c, 2 * c2 + p] = B[2 * c + 1, 2 * c2 + (1 - p)] = 1.0
        return B

    for r_v in [2, 3]:
        rec = eval_matrix_compensator_case("Asym 3-cluster q=6 d=1", r_v, 6, 1, E_B_asym, samp_asym, rng, do_full_audit=(r_v == 2))
        out.append(rec)

    for rec in out:
        aud = f" [AUDIT: lmin={rec['audit_lmin']:+.1e}, |A|_E={rec['audit_edge']:.1e}]" if rec["audit_lmin"] is not None else ""
        print(
            f"  [{rec['name']:27s} r={rec['r']} N={rec['N']:4d}] rank(G)={rec['rank_Gamma']}, Tr(G)={rec['Tr_Gamma']:.4f} | "
            f"Scalar={rec['UB_scalar']:.5f} -> MATRIX={rec['UB_matrix_Gamma']:.5f}{aud} ({rec['elapsed_s']:.2f}s)"
        )
    return out


# =============================================================================
# Probe G6-D3: Exact bigint Delta_v(W_m) on Thm S16(b)'s GV-Lifted Family W_m
# =============================================================================

def run_g6_d3() -> List[Dict[str, Any]]:
    print("\n=== Probe G6-D3: Exact bigint Delta_v(W_m) & |Z| on Thm S16(b) GV-Lifted W_m = W_3^{+m} + iota(C) ===")
    # W_3 = span{(1, 2, 3)} <= F_7^3 (pure-kernel (3,1) code!).
    # Lift W_m = W_3^{+m} + span{v_lift} (dim r = m + 1 in F_7^{3m}, so 3r - n = 3 ALWAYS!)
    # Check 30 random non-trivial lifts v_lift for m = 2 (6,3), m = 3 (9,4), m = 4 (12,5)!
    rng = np.random.default_rng(6868)
    g1_p_all = [g5b.pow_za(g5b.G1_ZA, j) for j in range(13)]
    g2_p_all = [g5b.pow_za(g5b.G2_ZA, j) for j in range(13)]
    out = []
    for m, n_samp in [(2, 30), (3, 30), (4, 15)]:
        tc = time.perf_counter()
        n = 3 * m
        r = m + 1
        lb = 3 * r - n  # == 3
        W_base = np.zeros((m, n), dtype=np.int64)
        for bi in range(m):
            W_base[bi, 3 * bi:3 * bi + 3] = [1, 2, 3]
        coeffs = np.indices((7,) * r).reshape(r, -1).T  # 7^r rows
        hist_dv: Dict[int, int] = {}
        c_vals = []
        for _ in range(n_samp):
            # Pick random lift vector v_lift outside W_base
            while True:
                v_l = rng.integers(0, 7, size=(1, n), dtype=np.int64)
                # Ensure v_l is not in W_base (check rank mod 7 via simple nonzero projection)
                W = np.vstack([W_base, v_l])
                vecs = (coeffs @ W) % 7
                # Distinct if zero appears only once!
                if int(np.sum(np.all(vecs == 0, axis=1))) == 1:
                    break
            act = vecs[~np.any((vecs == 3) | (vecs == 4), axis=1)]
            n1 = np.sum((act == 1) | (act == 6), axis=1)
            n2 = np.sum((act == 2) | (act == 5), axis=1)
            tot = (0, 0, 0)
            uniq, cnts = np.unique(np.column_stack([n1, n2]), axis=0, return_counts=True)
            for (a1, a2), cnt in zip(uniq, cnts):
                tot = g5b.add_za(tot, g5b.scale_za(int(cnt), g5b.mul_za(g1_p_all[int(a1)], g2_p_all[int(a2)])))
            vp = g5b.v_p_za(tot)
            assert vp >= lb
            dv = vp - lb
            hist_dv[dv] = hist_dv.get(dv, 0) + 1
            # Real value 1 + c(W) = tot[0] + tot[1]*a1 + tot[2]*a1^2
            a1_r = g5b.ALPHA_ROOTS[0]
            val_r = tot[0] + tot[1] * a1_r + tot[2] * (a1_r ** 2)
            c_vals.append(val_r - 1.0)
        frac_tmax0 = sum(cnt for dv, cnt in hist_dv.items() if dv < 3) / float(n_samp)
        rec = {
            "m": m, "n": n, "r": r, "lb_3r_minus_n": lb, "n_samp": n_samp,
            "Delta_v_hist": {str(k): v for k, v in sorted(hist_dv.items())},
            "frac_G20b_forces_tmax0": frac_tmax0,
            "cW_min_med_max": [round(min(c_vals), 6), round(float(np.median(c_vals)), 6), round(max(c_vals), 6)],
            "elapsed_s": time.perf_counter() - tc,
        }
        out.append(rec)
        print(
            f"  [W_{m} ({n:2d},{r}) 3r-n=3, n={n_samp:2d}] Delta_v hist={rec['Delta_v_hist']} | "
            f"G20(b) forces t_max(Z)=0: {100*frac_tmax0:.1f}% | c(W)={rec['cW_min_med_max']} ({rec['elapsed_s']:.2f}s)"
        )
    return out


def main() -> None:
    t0 = time.perf_counter()
    d1 = run_g6_d1()
    d2 = run_g6_d2()
    d3 = run_g6_d3()
    out = {"elapsed_s": time.perf_counter() - t0, "G6_D1": d1, "G6_D2": d2, "G6_D3": d3}
    out_path = Path(__file__).with_name("probe_phase_d_gen6_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved all Gen 6 Phase D results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
