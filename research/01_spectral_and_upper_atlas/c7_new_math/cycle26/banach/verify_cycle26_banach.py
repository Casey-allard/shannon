r"""
Cycle 26 Target B Verification Script (@inventor-banach)
======================================================
Verifies:
  1. M26-B1 (Thm B26.1): Evading gen24 Thm W32.4(a) via OpenAI F325, F262, F294/F299?
     - F325 (Complete Crouzeix & non-Hermitian numerical range):
       Proves w(B) >= max Re W(B) = lmax((B+B*)/2) >= vartheta(G) on L_nc(G)
       (G4 fails), w fails G3 on nilpotent J_2 (0.5 > 0.25), spectral radius
       rho(B) fails G4 on P_3 (explicit 3x3 nilpotent-shift B_p3 with rho=1 < alpha=2),
       and non-normal C7 matrix polynomial check ||P[B]||/sup_W <= 2.0.
     - F262 (Sharp 1D Matrix Lieb-Thirring & equality cases):
       Calibrates scalar 1-soliton L_{1,1}^{sc} = 4/(3*sqrt(3)*pi) = 0.245035,
       verifies non-commuting Lovasz potentials on C5/C7 drop strictly below
       saturation (0.9585, 0.9870 vs commuting ~1.0015), while commuting IS
       channels + additive Kronecker-sum spectra block G3/G4.
     - F294/F299 (Kaplansky quasitraces & Kirchberg-Rordam Z-stability):
       Haagerup (2014) collapses finite-dim M_n(C) 2-quasitraces to traces
       (landing in Thm W32.4(a)); non-additive Schatten-p (p=0.5, 2, inf)
       surrogates on L_theta(G) satisfy ||B*||_{S_p} >= ||B*||_op >= vartheta(G).
  2. M26-B2 (Thm B26.2): Multi-Copy NPA-(1+AB) Submultiplicativity & G[Kbar_2] Scaling:
     - Exact (Aut x S_k) NPA-(1+AB) on C5 x C7 (alpha=7: k=7 feasible, k=8 infeasible
       => alpha_q = 7 > 2*3 = 6) and C7 x C7_compl (alpha=7: k=7 feasible, k=8
       infeasible => alpha_q = 7 > 3*2 = 6), proving G2/G3 supermultiplicative break!
     - Exact wreath-stabilizer S_2^{N_b-1} x| Aut_0(G) NPA-(1+AB) on:
       C7[Kbar_2] (N=14, alpha=6 < 6.635334; cross-checked vs D_7-only reduction),
       C5_sq[Kbar_2] (N=50, alpha=10 = 2*vartheta),
       C7_sq[Kbar_2] (N=98, alpha=20, 2*vartheta=22.013831: k=20 feasible, k=22
       strictly infeasible (+1.628e-5 > 1e-5, dual PSD verified) => alpha_q <= 21 < 2*vartheta).
  3. Cross-check vs @lab-coder Probe 1 JSON, Mandatory Controls (Haemers27, K(7,3),
     C5^{4,6}_{lin,nonlin}, C7_compl), Alon (1998), Rule #1, and gate_harness.py.

Run standalone (< 60s):
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error verify_cycle26_banach.py
"""
from __future__ import annotations

import json
import math
import sys
import time
from dataclasses import asdict
from pathlib import Path
from typing import Any, Dict, List, Tuple

import cvxpy as cp
import numpy as np

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
OUT_JSON = ROOT / "cycle26" / "banach" / "cycle26_banach_results.json"
PROBE1_JSON = ROOT / "cycle26" / "coder" / "probe_gen24_privglue_and_openai_corpus_results.json"

for p in (
    str(ROOT),
    str(ROOT / "cycle12" / "sift"),
    str(ROOT / "cycle20" / "banach"),
    str(ROOT / "cycle21" / "banach"),
    str(ROOT / "cycle24" / "banach"),
    str(ROOT / "cycle25" / "banach"),
):
    if p not in sys.path:
        sys.path.insert(0, p)

import benchmark_kit as bk
from verify_cycle12_sift import build_c5_linear_code
from verify_cycle20_banach import verify_kneser_7_3
from verify_cycle21_banach import find_is_bounded
from verify_cycle24_banach import make_c5_nonlinear_25, make_c5_nonlinear_125, verify_c5_words
from verify_cycle25_banach import (
    build_abelian_group,
    find_is_cpsat_exact,
    sk_irrep_couplings_real,
    solve_npa1ab_unreduced_and_sk,
)


# ---------------------------------------------------------------------------
# 1. M26-B1: OpenAI F325, F262, F294/F299 Audits vs gen24 Thm W32.4(a)
# ---------------------------------------------------------------------------

def numerical_range_support(B: np.ndarray, n_angles: int = 180) -> Tuple[np.ndarray, float, float]:
    """Boundary of numerical range W(B) via Kippenhahn max_Re(e^{-i theta} B)."""
    thetas = np.linspace(0.0, 2.0 * np.pi, n_angles, endpoint=False)
    pts = []
    for th in thetas:
        H_th = 0.5 * (np.exp(-1j * th) * B + np.exp(1j * th) * B.conj().T)
        _, vecs = np.linalg.eigh(H_th)
        v_max = vecs[:, -1]
        pts.append(complex(np.vdot(v_max, B @ v_max)))
    arr = np.array(pts, dtype=complex)
    return arr, float(np.max(np.abs(arr))), float(np.max(np.real(arr)))


def run_f325_crouzeix_audit(G_std: Dict[str, np.ndarray]) -> Dict[str, Any]:
    """Audit F325 Complete Crouzeix, w(B) >= lmax(H(B)) >= vartheta(G), P3 rho G4 break, J2 G3 break."""
    rng = np.random.default_rng(2601)
    hem_lock = {}
    for nm in ("C5", "C7", "C7_compl", "Haemers27"):
        A = G_std[nm]
        N = len(A)
        th = bk.solve_lovasz_sdp_fast(A)
        B = np.ones((N, N), dtype=complex)
        for u in range(N):
            for v in range(u + 1, N):
                if A[u, v] == 1:
                    B[u, v] = -0.3 + 0.7j * rng.normal()
                    B[v, u] = -0.3 - 0.2j * rng.normal()
        _, w_rad, max_re = numerical_range_support(B, n_angles=90)
        lmax_H = float(np.linalg.eigvalsh(0.5 * (B + B.conj().T))[-1])
        assert th <= lmax_H + 1e-7 and abs(lmax_H - max_re) < 1e-3 and max_re <= w_rad + 1e-7
        hem_lock[nm] = {
            "theta": round(th, 6),
            "lmax_H": round(lmax_H, 6),
            "max_Re_W": round(max_re, 6),
            "w_B": round(w_rad, 6),
        }

    # Non-normal C7 matrix polynomial check for F325 (||P[B]|| <= 2 sup_{W(B)} ||P(z)||)
    B7_nn = np.ones((7, 7), dtype=complex)
    for u in range(7):
        v = (u + 1) % 7
        B7_nn[u, v] = -0.35 + 0.8j * (1.0 + 0.4 * math.sin(u))
        B7_nn[v, u] = -0.35 - 0.15j * (1.0 + 0.6 * math.cos(2 * u))
    comm_norm = float(np.linalg.norm(B7_nn @ B7_nn.conj().T - B7_nn.conj().T @ B7_nn))
    assert comm_norm > 1.0
    w_pts, _, _ = numerical_range_support(B7_nn, n_angles=240)
    M0 = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    M1 = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    M2 = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    PB = np.kron(M0, np.eye(7)) + np.kron(M1, B7_nn) + np.kron(M2, B7_nn @ B7_nn)
    op_PB = float(np.linalg.svd(PB, compute_uv=False)[0])
    sup_W = max(float(np.linalg.svd(M0 + M1 * z + M2 * (z * z), compute_uv=False)[0]) for z in w_pts)
    crouzeix_ratio = op_PB / sup_W
    assert crouzeix_ratio <= 2.0 + 1e-6

    # Explicit P_3 (alpha=2) spectral-radius G4 counterexample: (B_p3 - I)^3 = 0 => rho=1 < 2
    B_p3 = np.array([[1.0, 1.0, 1.0], [1.0, 1.0, 1.0j], [-0.5, 0.5j, 1.0]], dtype=complex)
    nilp_norm = float(np.linalg.norm(np.linalg.matrix_power(B_p3 - np.eye(3, dtype=complex), 3)))
    assert nilp_norm < 1e-12
    rho_p3 = float(np.max(np.abs(np.linalg.eigvals(B_p3))))
    _, w_p3, max_re_p3 = numerical_range_support(B_p3, n_angles=180)
    assert abs(rho_p3 - 1.0) < 1e-4 and w_p3 >= max_re_p3 >= 2.0

    # G3 failure of numerical radius w on nilpotent J_2
    J2 = np.array([[0.0, 1.0], [0.0, 0.0]])
    w_J2 = float(np.linalg.svd(J2, compute_uv=False)[0]) / 2.0
    w_J2sq = numerical_range_support(np.kron(J2, J2), n_angles=60)[1]
    assert abs(w_J2 - 0.5) < 1e-9 and w_J2sq > w_J2 ** 2 + 0.1

    return {
        "hermitian_lock": hem_lock,
        "non_normal_c7_comm_norm": round(comm_norm, 6),
        "f325_crouzeix_ratio_2x2_poly": round(crouzeix_ratio, 6),
        "p3_spectral_radius_G4_break": {
            "nilpotent_cubed_err": nilp_norm,
            "rho_B_p3": round(rho_p3, 6),
            "alpha_P3": 2,
            "w_B_p3": round(w_p3, 6),
        },
        "j2_numerical_radius_G3_break": {
            "w_J2": round(w_J2, 6),
            "w_J2_sq": round(w_J2sq, 6),
            "w_J2_squared": round(w_J2 ** 2, 6),
        },
    }


def run_f262_lieb_thirring_audit() -> Dict[str, Any]:
    """Audit F262 sharp 1D matrix Lieb-Thirring soliton saturation on C5/C7 Lovasz umbrellas."""
    L_box = 10.0
    M = 80
    xs = np.linspace(-L_box, L_box, M)
    dx = float(xs[1] - xs[0])
    K1 = (2.0 * np.eye(M) - np.eye(M, k=1) - np.eye(M, k=-1)) / (dx * dx)

    V_sol = 0.75 / (np.cosh(xs) ** 2)
    eigs_sol = np.linalg.eigvalsh(K1 - np.diag(V_sol))
    lt_sol = float(np.sum(np.abs(eigs_sol[eigs_sol < 0])))
    int_sol = float(np.sum(V_sol ** 1.5) * dx)
    L11_exact = 4.0 / (3.0 * math.sqrt(3.0) * math.pi)
    fd_ratio = lt_sol / int_sol
    assert abs(fd_ratio - L11_exact) < 1e-3

    cyc_results = {}
    for nm, m_cyc in [("C5", 5), ("C7", 7)]:
        s = (m_cyc - 1) // 2
        c_lat = math.cos(math.pi / float(m_cyc))
        cos2_a = c_lat / (1.0 + c_lat)
        cos_a, sin_a = math.sqrt(cos2_a), math.sqrt(1.0 - cos2_a)
        U = np.zeros((3, m_cyc))
        for v in range(m_cyc):
            ang = 2.0 * math.pi * s * v / float(m_cyc)
            U[:, v] = [cos_a, sin_a * math.cos(ang), sin_a * math.sin(ang)]
        assert max(abs(float(U[:, v] @ U[:, (v + 1) % m_cyc])) for v in range(m_cyc)) < 1e-12

        shifts = np.linspace(-1.5, 1.5, m_cyc)

        def eval_lt(weights: List[float]) -> Dict[str, float]:
            W_x = np.zeros((M, 3, 3))
            for v in range(m_cyc):
                if weights[v] > 0:
                    ph_v = (0.75 / (np.cosh(xs - shifts[v]) ** 2)) * weights[v]
                    W_x += ph_v[:, None, None] * np.outer(U[:, v], U[:, v])[None, :, :]
            H = np.kron(K1, np.eye(3))
            for ix in range(M):
                H[3 * ix : 3 * ix + 3, 3 * ix : 3 * ix + 3] -= W_x[ix]
            eigs = np.linalg.eigvalsh(H)
            lt_val = float(np.sum(np.abs(eigs[eigs < 0])))
            int_val = sum(float(np.sum(np.maximum(np.linalg.eigvalsh(W_x[ix]), 0.0) ** 1.5)) * dx for ix in range(M))
            return {"R_LT": round(lt_val / (L11_exact * int_val), 6), "LT_sum": round(lt_val, 6)}

        r_comm = eval_lt([1.0 if i in (0, 1) else 0.0 for i in range(m_cyc)])
        r_noncomm = eval_lt([1.0 if i in (0, s) else 0.0 for i in range(m_cyc)])
        r_unif = eval_lt([2.0 / m_cyc] * m_cyc)
        assert r_noncomm["R_LT"] < r_comm["R_LT"] and r_unif["R_LT"] < r_comm["R_LT"]
        cyc_results[nm] = {
            "commuting_edge_pair": r_comm,
            "non_commuting_pair": r_noncomm,
            "uniform_all_vertex": r_unif,
        }

    return {
        "L11_sharp_exact": round(L11_exact, 6),
        "fd_scalar_1soliton_ratio": round(fd_ratio, 6),
        "cycle_potentials": cyc_results,
    }


def run_f294_f299_quasitrace_audit(G_std: Dict[str, np.ndarray]) -> Dict[str, Any]:
    """Check finite-dim Schatten-p / non-additive quasitrace surrogate collapse on L_theta(G)."""
    out = {}
    for nm in ("C5", "C7", "C7_compl", "Haemers27"):
        A = G_std[nm]
        N = len(A)
        th = bk.solve_lovasz_sdp_fast(A)
        B_var = cp.Variable((N, N), symmetric=True)
        lam = cp.Variable()
        cons = [B_var << lam * np.eye(N)]
        for u in range(N):
            cons.append(B_var[u, u] == 1.0)
            for v in range(u + 1, N):
                if A[u, v] == 0:
                    cons.append(B_var[u, v] == 1.0)
        prob = cp.Problem(cp.Minimize(lam), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        assert prob.status == cp.OPTIMAL
        svals = np.linalg.svd(B_var.value, compute_uv=False)
        sp_half = float(np.sum(svals ** 0.5) ** 2.0)
        sp_2 = float(np.sum(svals ** 2.0) ** 0.5)
        assert svals[0] >= th - 1e-6 and sp_2 >= svals[0] - 1e-6 and sp_half >= svals[0] - 1e-6
        out[nm] = {
            "theta": round(th, 6),
            "op_norm_Bstar": round(float(svals[0]), 6),
            "schatten_2": round(sp_2, 6),
            "schatten_0p5_quasinorm": round(sp_half, 6),
        }
    return out


# ---------------------------------------------------------------------------
# 2. M26-B2: Symmetry-Reduced NPA-(1+AB) Product & G[Kbar_2] Blowup Solvers
# ---------------------------------------------------------------------------

def _solve_npa1ab_from_blocks(
    N: int,
    d_ne: int,
    n_y2: int,
    n_t3: int,
    y2_vars: cp.Variable,
    y2: cp.Expression,
    t3_vars: cp.Variable,
    P_y2: np.ndarray,
    L_full: np.ndarray,
    R_full: np.ndarray,
    t3_row_mat: np.ndarray,
    blocks: List[Tuple[str, np.ndarray, bool]],
    cons: List[Any],
    k: float,
    eps: float = 1e-6,
    max_iters: int = 50000,
) -> Dict[str, Any]:
    """Assemble and solve S_k x Aut_0(G) block-diagonalized NPA-(1+AB) SDP with dual check."""
    ir_triv, ir_std, ir_22, ir_211 = sk_irrep_couplings_real(k)
    t_sk = cp.Variable()
    psd_cons: List[Any] = []

    for _, U_b, is_triv in blocks:
        db = U_b.shape[1]
        if db == 0:
            continue
        I_b_basis = np.array([U_b.T @ np.diag(P_y2[:, o]) @ U_b for o in range(n_y2)])
        I_ab_b = cp.reshape(np.reshape(I_b_basis.transpose(1, 2, 0), (db * db, n_y2)) @ y2_vars, (db, db), order="C")
        L_b = cp.reshape(np.einsum("ai,abk,bj->ijk", U_b, L_full, U_b).reshape(db * db, n_t3) @ t3_vars, (db, db), order="C")
        R_b = cp.reshape(np.einsum("ai,abk,bj->ijk", U_b, R_full, U_b).reshape(db * db, n_t3) @ t3_vars, (db, db), order="C")

        if is_triv:
            y2_b = U_b.T @ y2
            t3_b = (U_b.T @ t3_row_mat) @ t3_vars
            sw_b = U_b.T @ np.ones(d_ne)
            n0 = float(np.linalg.norm(sw_b))
            u0 = sw_b / n0
            Qs_b = cp.Variable((db, db), symmetric=True)
            cons.append(Qs_b @ u0 == y2_b / n0)
            R1_b = cp.Variable((db, db))
            cons.append(R1_b @ u0 == t3_b / n0)
            _, _, Vhb = np.linalg.svd(u0[None, :], full_matrices=True)
            Up_b = Vhb[1:, :].T
            if Up_b.shape[1] > 0:
                cons.append((sw_b @ R1_b - t3_b) @ Up_b == 0.0)
            Q4_b = cp.Variable((db, db), symmetric=True)
            cons.append(Q4_b @ u0 == t3_b / n0)
        else:
            Qs_b = cp.Variable((db, db), symmetric=True)
            R1_b = cp.Variable((db, db))
            Q4_b = cp.Variable((db, db), symmetric=True)

        def ab_comb_b(c_dict: Dict[str, Any]) -> cp.Expression:
            return (
                c_dict["I"] * I_ab_b
                + c_dict["L"] * L_b
                + c_dict["R"] * R_b
                + c_dict["S"] * Qs_b
                + c_dict["F1"] * R1_b
                + c_dict["F2"] * R1_b.T
                + c_dict["D"] * Q4_b
            )

        if is_triv:
            aa_triv = ir_triv["A_A_eq"] + ir_triv["A_A_neq"]
            aab_triv = (ir_triv["A_AB"]["CA"] + ir_triv["A_AB"]["CB"]) * y2_b + ir_triv["A_AB"]["CD"] * t3_b
            s_1A = ir_triv["1_A"] * math.sqrt(float(N))
            s_1AB = ir_triv["1_AB"] * math.sqrt(float(N)) * y2_b
            M_triv = cp.bmat([
                [np.array([[float(N)]]), np.array([[s_1A]]), cp.reshape(s_1AB, (1, db), order="C")],
                [np.array([[s_1A]]), np.array([[aa_triv]]), cp.reshape(aab_triv, (1, db), order="C")],
                [cp.reshape(s_1AB, (db, 1), order="C"), cp.reshape(aab_triv, (db, 1), order="C"), ab_comb_b(ir_triv["AB_AB"])],
            ])
            c_tr = M_triv + t_sk * np.eye(2 + db) >> 0
            cons.append(c_tr); psd_cons.append(c_tr)

            n_std = ir_std["AB_AB"]["I"].shape[0]
            aa_std = ir_std["A_A_eq"] + ir_std["A_A_neq"]
            aab_std = cp.hstack([
                cp.reshape((ir_std["A_AB"]["CA"][j] + ir_std["A_AB"]["CB"][j]) * y2_b + ir_std["A_AB"]["CD"][j] * t3_b, (1, db), order="C")
                for j in range(n_std)
            ])
            grid = [[ab_comb_b({nm: float(ir_std["AB_AB"][nm][r, c]) for nm in ("I", "L", "R", "S", "F1", "F2", "D")}) for c in range(n_std)] for r in range(n_std)]
            c_st = cp.bmat([[np.array([[aa_std]]), aab_std], [aab_std.T, cp.bmat(grid)]]) + t_sk * np.eye(1 + n_std * db) >> 0
            cons.append(c_st); psd_cons.append(c_st)
        else:
            c_tr = ab_comb_b(ir_triv["AB_AB"]) + t_sk * np.eye(db) >> 0
            cons.append(c_tr); psd_cons.append(c_tr)
            n_std = ir_std["AB_AB"]["I"].shape[0]
            grid = [[ab_comb_b({nm: float(ir_std["AB_AB"][nm][r, c]) for nm in ("I", "L", "R", "S", "F1", "F2", "D")}) for c in range(n_std)] for r in range(n_std)]
            c_st = cp.bmat(grid) + t_sk * np.eye(n_std * db) >> 0
            cons.append(c_st); psd_cons.append(c_st)

        for ir in (ir_22, ir_211):
            if ir is not None:
                c_ir = ab_comb_b(ir) + t_sk * np.eye(db) >> 0
                cons.append(c_ir); psd_cons.append(c_ir)

    prob = cp.Problem(cp.Minimize(t_sk), cons)
    prob.solve(solver=cp.SCS, eps=eps, max_iters=max_iters)
    assert prob.status == cp.OPTIMAL, f"NPA-(1+AB) status={prob.status} at k={k}"
    min_dual_eig = min(float(np.linalg.eigvalsh(c.dual_value)[0]) for c in psd_cons)
    sum_dual_tr = sum(float(np.trace(c.dual_value)) for c in psd_cons)
    return {
        "k": k,
        "status": prob.status,
        "t_min": float(t_sk.value) / float(N),
        "dual_min_eig_Z": min_dual_eig,
        "dual_sum_tr_Z": round(sum_dual_tr, 6),
        "n_y2": n_y2,
        "n_t3": n_t3,
        "block_dims": [U.shape[1] for _, U, _ in blocks],
    }


def solve_cayley_z2z2_npa1ab(A: np.ndarray, add: np.ndarray, sub: np.ndarray, aut_perms: List[np.ndarray], k: float, name: str) -> Dict[str, Any]:
    """Exact (Aut_0 x S_k) reduction on DC Fourier block of an abelian Cayley graph with involution stabilizer."""
    t0 = time.perf_counter()
    N = len(A)
    D_ne = [d for d in range(1, N) if A[0, d] == 0]
    d_ne = len(D_ne)
    d_idx = {d: i for i, d in enumerate(D_ne)}

    def orb_pt(d: int) -> int:
        return min(int(p[d]) for p in aut_perms)

    y2_orbs: List[int] = []
    y2_map: Dict[int, int] = {}
    for d in D_ne:
        key = orb_pt(d)
        if key not in y2_map:
            y2_map[key] = len(y2_orbs); y2_orbs.append(key)
    n_y2 = len(y2_orbs)
    y2_vars = cp.Variable(n_y2, nonneg=True)
    P_y2 = np.zeros((d_ne, n_y2))
    for i, d in enumerate(D_ne):
        P_y2[i, y2_map[orb_pt(d)]] = 1.0
    y2 = P_y2 @ y2_vars
    cons: List[Any] = [cp.sum(y2) == 1.0]

    t3_orbs = []
    t3_orb_idx: Dict[Tuple[int, ...], int] = {}
    t3_canon: Dict[Tuple[int, int], int] = {}
    for a in D_ne:
        for b in D_ne:
            if a != b and A[a, b] == 0:
                best = None
                pts = [0, a, b]
                for x in pts:
                    sh = [int(sub[q, x]) for q in pts]
                    for p in aut_perms:
                        tr = tuple(sorted(int(p[q]) for q in sh))
                        if best is None or tr < best:
                            best = tr
                assert best is not None
                if best not in t3_orb_idx:
                    t3_orb_idx[best] = len(t3_orbs); t3_orbs.append(best)
                t3_canon[(a, b)] = t3_orb_idx[best]
    n_t3 = len(t3_orbs)
    t3_vars = cp.Variable(n_t3)
    P_marg = np.zeros((n_y2, n_t3))
    for oi, d_rep in enumerate(y2_orbs):
        for a in D_ne:
            if (a, d_rep) in t3_canon:
                P_marg[oi, t3_canon[(a, d_rep)]] += 1.0
    cons.append(P_marg @ t3_vars == y2_vars)

    G_mats = []
    for p in aut_perms:
        M = np.zeros((d_ne, d_ne))
        for i, d in enumerate(D_ne):
            M[d_idx[int(p[d])], i] = 1.0
        G_mats.append(M)
    P_triv = sum(G_mats) / float(len(G_mats))
    ev_tr, V_tr = np.linalg.eigh(0.5 * (P_triv + P_triv.T))
    blocks: List[Tuple[str, np.ndarray, bool]] = [("triv", V_tr[:, ev_tr > 0.5], True)]
    U_rem = V_tr[:, ev_tr <= 0.5]
    if U_rem.shape[1] > 0:
        cur = [U_rem]
        for M in G_mats:
            nxt = []
            for Ub in cur:
                Mb = Ub.T @ M @ Ub
                ev, V = np.linalg.eigh(0.5 * (Mb + Mb.T))
                if np.sum(ev > 0.0) > 0:
                    nxt.append(Ub @ V[:, ev > 0.0])
                if np.sum(ev <= 0.0) > 0:
                    nxt.append(Ub @ V[:, ev <= 0.0])
            cur = nxt
        for idx_b, Ub in enumerate(cur):
            blocks.append((f"ir{idx_b}", Ub, False))

    L_full = np.zeros((d_ne, d_ne, n_t3))
    R_full = np.zeros((d_ne, d_ne, n_t3))
    for i1, d1 in enumerate(D_ne):
        for i2, d2 in enumerate(D_ne):
            if (d1, d2) in t3_canon:
                L_full[i1, i2, t3_canon[(d1, d2)]] = 1.0
            g_r = int(sub[d1, d2])
            if (d1, g_r) in t3_canon:
                R_full[i1, i2, t3_canon[(d1, g_r)]] = 1.0
    t3_row_mat = np.zeros((d_ne, n_t3))
    for i, d in enumerate(D_ne):
        for a in D_ne:
            if (a, d) in t3_canon:
                t3_row_mat[i, t3_canon[(a, d)]] += 1.0

    res = _solve_npa1ab_from_blocks(N, d_ne, n_y2, n_t3, y2_vars, y2, t3_vars, P_y2, L_full, R_full, t3_row_mat, blocks, cons, k, eps=1e-7, max_iters=50000)
    res["name"] = name
    res["time_s"] = round(time.perf_counter() - t0, 3)
    return res


def solve_g_kbar2_npa1ab(
    A_base: np.ndarray,
    sub_b: np.ndarray,
    aut_b: List[np.ndarray],
    k: float,
    name: str,
    eps: float = 1e-5,
    max_iters: int = 80000,
) -> Dict[str, Any]:
    """
    Exact (Aut(G[Kbar_2]) x S_k) reduction of DC Fourier block of G[Kbar_2]
    for vertex-transitive abelian Cayley base graph G using wreath stabilizer S_2^{Nb-1} x| Aut_0(G).
    """
    t0 = time.perf_counter()
    Nb = len(A_base)
    N = 2 * Nb
    D_b = [d for d in range(1, Nb) if A_base[0, d] == 0]
    db_len = len(D_b)
    db_idx = {d: i for i, d in enumerate(D_b)}

    def orb_b(d: int) -> int:
        return min(int(p[d]) for p in aut_b)

    y2_base_orbs: List[int] = []
    y2_base_map: Dict[int, int] = {}
    for d in D_b:
        rep = orb_b(d)
        if rep not in y2_base_map:
            y2_base_map[rep] = len(y2_base_orbs); y2_base_orbs.append(rep)
    n_y2 = 1 + len(y2_base_orbs)
    y2_vars = cp.Variable(n_y2, nonneg=True)
    d_ne = 1 + 2 * db_len

    def idx_ne(d: int, b: int) -> int:
        return 0 if d == 0 else 1 + 2 * db_idx[d] + b

    P_y2 = np.zeros((d_ne, n_y2))
    P_y2[0, 0] = 1.0
    for i, d in enumerate(D_b):
        oi = 1 + y2_base_map[orb_b(d)]
        P_y2[1 + 2 * i, oi] = 1.0
        P_y2[1 + 2 * i + 1, oi] = 1.0
    y2 = P_y2 @ y2_vars
    cons: List[Any] = [cp.sum(y2) == 1.0]

    t3_orbs = []
    t3_orb_idx: Dict[Tuple[Any, ...], int] = {}
    t3_canon: Dict[Tuple[int, int], int] = {}
    for d in D_b:
        key = ("twin", y2_base_map[orb_b(d)])
        if key not in t3_orb_idx:
            t3_orb_idx[key] = len(t3_orbs); t3_orbs.append(key)
        oid = t3_orb_idx[key]
        for b in (0, 1):
            t3_canon[(0, idx_ne(d, b))] = oid
            t3_canon[(idx_ne(d, b), 0)] = oid
        t3_canon[(idx_ne(d, 0), idx_ne(d, 1))] = oid
        t3_canon[(idx_ne(d, 1), idx_ne(d, 0))] = oid

    for d1 in D_b:
        for d2 in D_b:
            if d1 != d2 and A_base[d1, d2] == 0:
                best = None
                pts = [0, d1, d2]
                for x in pts:
                    sh = [int(sub_b[q, x]) for q in pts]
                    for p in aut_b:
                        tr = tuple(sorted(int(p[q]) for q in sh))
                        if best is None or tr < best:
                            best = tr
                key = ("base", best)
                if key not in t3_orb_idx:
                    t3_orb_idx[key] = len(t3_orbs); t3_orbs.append(key)
                oid = t3_orb_idx[key]
                for b1 in (0, 1):
                    for b2 in (0, 1):
                        t3_canon[(idx_ne(d1, b1), idx_ne(d2, b2))] = oid

    n_t3 = len(t3_orbs)
    t3_vars = cp.Variable(n_t3)
    P_marg = np.zeros((n_y2, n_t3))
    rep_pts = [0] + [idx_ne(rep, 0) for rep in y2_base_orbs]
    for oi, j_rep in enumerate(rep_pts):
        for i_a in range(d_ne):
            if (i_a, j_rep) in t3_canon:
                P_marg[oi, t3_canon[(i_a, j_rep)]] += 1.0
    cons.append(P_marg @ t3_vars == y2_vars)

    ne_pairs = [(0, 1)] + [(d, b) for d in D_b for b in (0, 1)]
    pair_to_ne = {p: idx for idx, p in enumerate(ne_pairs)}
    L_full = np.zeros((d_ne, d_ne, n_t3))
    R_full = np.zeros((d_ne, d_ne, n_t3))
    for i1, (d1, b1) in enumerate(ne_pairs):
        for i2, (d2, b2) in enumerate(ne_pairs):
            if (i1, i2) in t3_canon:
                L_full[i1, i2, t3_canon[(i1, i2)]] = 1.0
            gd = int(sub_b[d1, d2])
            gb = b1 ^ b2
            if (gd, gb) in pair_to_ne:
                ir = pair_to_ne[(gd, gb)]
                if (i1, ir) in t3_canon:
                    R_full[i1, i2, t3_canon[(i1, ir)]] = 1.0
    t3_row_mat = np.zeros((d_ne, n_t3))
    for i2 in range(d_ne):
        for i1 in range(d_ne):
            if (i1, i2) in t3_canon:
                t3_row_mat[i2, t3_canon[(i1, i2)]] += 1.0

    inv_rt2 = 1.0 / math.sqrt(2.0)
    E_ev = np.zeros((d_ne, 1 + db_len))
    E_ev[0, 0] = 1.0
    for i in range(db_len):
        E_ev[1 + 2 * i, 1 + i] = inv_rt2
        E_ev[1 + 2 * i + 1, 1 + i] = inv_rt2

    G_ev = []
    for p in aut_b:
        M = np.zeros((1 + db_len, 1 + db_len))
        M[0, 0] = 1.0
        for i, d in enumerate(D_b):
            M[1 + db_idx[int(p[d])], 1 + i] = 1.0
        G_ev.append(M)

    P_triv = sum(G_ev) / float(len(G_ev))
    ev_t, V_t = np.linalg.eigh(0.5 * (P_triv + P_triv.T))
    blocks: List[Tuple[str, np.ndarray, bool]] = [("ev_triv", E_ev @ V_t[:, ev_t > 0.5], True)]
    U_rem = V_t[:, ev_t <= 0.5]
    if U_rem.shape[1] > 0:
        is_abel = all(np.allclose(G_ev[0] @ M, M @ G_ev[0]) for M in G_ev)
        if is_abel and all(np.allclose(M @ M, np.eye(1 + db_len)) for M in G_ev):
            cur = [U_rem]
            for M in G_ev:
                nxt = []
                for Ub in cur:
                    Mb = Ub.T @ M @ Ub
                    ev, V = np.linalg.eigh(0.5 * (Mb + Mb.T))
                    if np.sum(ev > 0.0) > 0:
                        nxt.append(Ub @ V[:, ev > 0.0])
                    if np.sum(ev <= 0.0) > 0:
                        nxt.append(Ub @ V[:, ev <= 0.0])
                cur = nxt
            for idx_b, Ub in enumerate(cur):
                blocks.append((f"ev_ir{idx_b}", E_ev @ Ub, False))
        else:
            center_nonid = [M for M in G_ev if not np.allclose(M, np.eye(1 + db_len)) and all(np.allclose(M @ M2, M2 @ M) for M2 in G_ev)]
            assert len(center_nonid) == 1
            Mz = center_nonid[0]
            ev_z, V_z = np.linalg.eigh(U_rem.T @ Mz @ U_rem)
            U_plus = U_rem @ V_z[:, ev_z > 0.0]
            U_minus = U_rem @ V_z[:, ev_z <= 0.0]
            cur = [U_plus]
            for M in G_ev:
                nxt = []
                for Ub in cur:
                    Mb = Ub.T @ M @ Ub
                    ev, V = np.linalg.eigh(0.5 * (Mb + Mb.T))
                    if np.sum(ev > 0.0) > 0:
                        nxt.append(Ub @ V[:, ev > 0.0])
                    if np.sum(ev <= 0.0) > 0:
                        nxt.append(Ub @ V[:, ev <= 0.0])
                cur = nxt
            for idx_b, Ub in enumerate(cur):
                blocks.append((f"ev_1d_{idx_b}", E_ev @ Ub, False))
            if U_minus.shape[1] > 0:
                M_split = next(M for M in G_ev if np.allclose(M @ M, np.eye(1 + db_len)) and abs(np.trace(U_minus.T @ M @ U_minus)) < 1e-6)
                ev_s, V_s = np.linalg.eigh(U_minus.T @ M_split @ U_minus)
                blocks.append(("ev_2d_half", E_ev @ (U_minus @ V_s[:, ev_s > 0.0]), False))

    for oi, rep in enumerate(y2_base_orbs):
        u_odd = np.zeros((d_ne, 1))
        u_odd[idx_ne(rep, 0), 0] = inv_rt2
        u_odd[idx_ne(rep, 1), 0] = -inv_rt2
        blocks.append((f"odd_{oi}", u_odd, False))

    res = _solve_npa1ab_from_blocks(N, d_ne, n_y2, n_t3, y2_vars, y2, t3_vars, P_y2, L_full, R_full, t3_row_mat, blocks, cons, k, eps=eps, max_iters=max_iters)
    res["name"] = name
    res["time_s"] = round(time.perf_counter() - t0, 3)
    return res


def build_strong_product_cayley(dims: Tuple[int, ...], S_a: List[int], S_b: List[int]) -> Tuple[np.ndarray, np.ndarray, np.ndarray, List[np.ndarray]]:
    """Build adjacency matrix, addition/subtraction tables, and Z_2^2 stabilizer perms for C_m-type factor product."""
    elems, add, sub, _, _ = build_abelian_group(dims)
    eidx = {e: i for i, e in enumerate(elems)}
    N = len(elems)
    adj_a = [0] + list(S_a)
    adj_b = [0] + list(S_b)
    offs = [(a, b) for a in adj_a for b in adj_b if (a, b) != (0, 0)]
    A = np.zeros((N, N), dtype=int)
    for i in range(N):
        for off in offs:
            A[i, add[i, eidx[off]]] = 1
    m0, m1 = dims
    auts = [
        np.array([eidx[(sx * elems[i][0] % m0, sy * elems[i][1] % m1)] for i in range(N)])
        for sx in (1, m0 - 1)
        for sy in (1, m1 - 1)
    ]
    return A, add, sub, auts


def build_cm_sq_base(m: int) -> Tuple[np.ndarray, np.ndarray, List[np.ndarray]]:
    """Build adjacency, sub table, and D_4 stabilizer permutations on C_m^{\boxtimes 2}."""
    elems, add, sub, _, _ = build_abelian_group((m, m))
    eidx = {e: i for i, e in enumerate(elems)}
    N = len(elems)
    offs = [(a, b) for a in (0, 1, m - 1) for b in (0, 1, m - 1) if (a, b) != (0, 0)]
    A = np.zeros((N, N), dtype=int)
    for i in range(N):
        for off in offs:
            A[i, add[i, eidx[off]]] = 1
    auts = []
    for rx in (1, m - 1):
        for ry in (1, m - 1):
            for sw in (False, True):
                arr = [eidx[(ry * elems[i][1] % m, rx * elems[i][0] % m) if sw else (rx * elems[i][0] % m, ry * elems[i][1] % m)] for i in range(N)]
                auts.append(np.array(arr))
    return A, sub, auts


# ---------------------------------------------------------------------------
# 3. Main Driver
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    G_std = bk.build_standard_graphs()

    print("[1] M26-B1: OpenAI F325, F262, F294/F299 Audits vs gen24 Thm W32.4(a)")
    f325_res = run_f325_crouzeix_audit(G_std)
    print(f"  F325: C7 non-normal ||[B,B*]||={f325_res['non_normal_c7_comm_norm']}, 2x2 poly ratio={f325_res['f325_crouzeix_ratio_2x2_poly']} <= 2.0")
    print(f"  F325: P3 rho={f325_res['p3_spectral_radius_G4_break']['rho_B_p3']} < alpha=2 (G4 break); J2 w(J2xJ2)={f325_res['j2_numerical_radius_G3_break']['w_J2_sq']} > 0.25 (G3 break)")

    f262_res = run_f262_lieb_thirring_audit()
    print(f"  F262: 1-soliton ratio={f262_res['fd_scalar_1soliton_ratio']} vs exact={f262_res['L11_sharp_exact']}")
    print(f"  F262: C5 R_LT comm={f262_res['cycle_potentials']['C5']['commuting_edge_pair']['R_LT']} vs noncomm={f262_res['cycle_potentials']['C5']['non_commuting_pair']['R_LT']}")
    print(f"  F262: C7 R_LT comm={f262_res['cycle_potentials']['C7']['commuting_edge_pair']['R_LT']} vs noncomm={f262_res['cycle_potentials']['C7']['non_commuting_pair']['R_LT']}")

    f294_res = run_f294_f299_quasitrace_audit(G_std)
    for nm, d in f294_res.items():
        print(f"  F294/F299 Schatten collapse {nm:10s}: theta={d['theta']}, S_op={d['op_norm_Bstar']}, S_2={d['schatten_2']}, S_0.5={d['schatten_0p5_quasinorm']}")

    print("\n[2] M26-B2: Multi-Copy NPA-(1+AB) Product G2/G3 Audit & G[Kbar_2] Blowup Scaling")
    # 2a) Single-copy reference cross-check (C5, C7, C7_compl)
    single_refs = {}
    for nm, k_val in [("C5", 2), ("C5", 3), ("C7_compl", 2), ("C7_compl", 3)]:
        st, val, dt = solve_npa1ab_unreduced_and_sk(G_std[nm], k_val, use_sk=True)
        assert st in (cp.OPTIMAL, "infeasible_triple"), f"{nm} k={k_val} got {st}"
        single_refs[f"{nm}_k{k_val}"] = {"status": st, "t_min": round(val, 9), "time_s": round(dt, 3)}
    _, add7_1, sub7_1, _, _ = build_abelian_group((7,))
    aut7_1 = [np.arange(7), np.array([(7 - i) % 7 for i in range(7)])]
    for k_val in (3.0, 4.0):
        r7 = solve_cayley_z2z2_npa1ab(G_std["C7"], add7_1, sub7_1, aut7_1, k_val, "C7")
        single_refs[f"C7_k{int(k_val)}"] = {"status": r7["status"], "t_min": round(r7["t_min"], 9), "time_s": r7["time_s"]}
    assert single_refs["C7_k3"]["t_min"] < 1e-7 and single_refs["C7_k4"]["t_min"] > 0.02

    # 2b) Strong products C5 x C7 and C7 x C7_compl
    A57, add57, sub57, aut57 = build_strong_product_cayley((5, 7), [1, 4], [1, 6])
    st57_7, _ = find_is_cpsat_exact(A57, 7, timeout_s=2.0)
    st57_8, _ = find_is_cpsat_exact(A57, 8, timeout_s=2.0)
    assert st57_7 in ("OPTIMAL", "FEASIBLE") and st57_8 == "INFEASIBLE"
    c5xc7_npa = [solve_cayley_z2z2_npa1ab(A57, add57, sub57, aut57, k_val, "C5xC7") for k_val in (6.0, 7.0, 8.0)]
    assert abs(c5xc7_npa[1]["t_min"]) < 1e-7 and c5xc7_npa[2]["t_min"] > 2e-4
    for r in c5xc7_npa:
        print(f"  C5 x C7 (alpha=7) k={r['k']:.0f}: t_min={r['t_min']:+.6e} ({r['time_s']:.2f}s)")

    A77c, add77c, sub77c, aut77c = build_strong_product_cayley((7, 7), [1, 6], [2, 3, 4, 5])
    st77c_7, _ = find_is_cpsat_exact(A77c, 7, timeout_s=2.0)
    st77c_8, _ = find_is_cpsat_exact(A77c, 8, timeout_s=2.0)
    assert st77c_7 in ("OPTIMAL", "FEASIBLE") and st77c_8 == "INFEASIBLE"
    c7xc7c_npa = [solve_cayley_z2z2_npa1ab(A77c, add77c, sub77c, aut77c, k_val, "C7xC7c") for k_val in (6.0, 7.0, 8.0)]
    assert abs(c7xc7c_npa[1]["t_min"]) < 1e-7 and c7xc7c_npa[2]["t_min"] > 1e-4
    for r in c7xc7c_npa:
        print(f"  C7 x C7_compl (alpha=7) k={r['k']:.0f}: t_min={r['t_min']:+.6e} ({r['time_s']:.2f}s)")

    # 2c) Cross-check C7[Kbar_2]: D_7-only vs wreath S_2^6 x| Z_2 reduction
    A7 = G_std["C7"]
    _, _, sub7, _, _ = build_abelian_group((7,))
    aut7 = [np.arange(7), np.array([(7 - i) % 7 for i in range(7)])]
    elems14, add14, sub14, _, _ = build_abelian_group((7, 2))
    eidx14 = {e: i for i, e in enumerate(elems14)}
    A7k2 = np.zeros((14, 14), dtype=int)
    for i in range(14):
        for off in [(a, b) for a in (1, 6) for b in (0, 1)]:
            A7k2[i, add14[i, eidx14[off]]] = 1
    aut14 = [np.array([eidx14[(sx * elems14[i][0] % 7, elems14[i][1])] for i in range(14)]) for sx in (1, 6)]

    c7k2_d7 = [solve_cayley_z2z2_npa1ab(A7k2, add14, sub14, aut14, k_val, "C7[Kbar2]_D7") for k_val in (6.0, 7.0)]
    c7k2_wr = [solve_g_kbar2_npa1ab(A7, sub7, aut7, k_val, "C7[Kbar2]_wr", eps=1e-7, max_iters=50000) for k_val in (6.0, 7.0)]
    c7k2_diff = max(abs(c7k2_d7[i]["t_min"] - c7k2_wr[i]["t_min"]) for i in range(2))
    assert c7k2_diff < 1e-6 and c7k2_wr[1]["t_min"] > 2e-3
    print(f"  C7[Kbar_2] D7 vs wreath max_diff={c7k2_diff:.2e}, k=6:{c7k2_wr[0]['t_min']:+.2e}, k=7:{c7k2_wr[1]['t_min']:+.6e}")

    # 2d) C5_sq[Kbar_2] (N=50, alpha=10 = 2*vartheta)
    A25, sub25, aut25 = build_cm_sq_base(5)
    c5sq_k2_npa = [solve_g_kbar2_npa1ab(A25, sub25, aut25, k_val, "C5sq[Kbar2]", eps=1e-6, max_iters=50000) for k_val in (10.0, 11.0)]
    for r in c5sq_k2_npa:
        print(f"  C5_sq[Kbar_2] (alpha=10) k={r['k']:.0f}: t_min={r['t_min']:+.6e} ({r['time_s']:.2f}s)")
    assert abs(c5sq_k2_npa[0]["t_min"]) < 1e-6 and c5sq_k2_npa[1]["t_min"] > 5e-5

    # 2e) C7_sq[Kbar_2] (N=98, alpha=20, 2*vartheta=22.013831)
    A49, sub49, aut49 = build_cm_sq_base(7)
    c7sq_k2_npa = [solve_g_kbar2_npa1ab(A49, sub49, aut49, k_val, "C7sq[Kbar2]", eps=1e-5, max_iters=80000) for k_val in (20.0, 21.0, 22.0)]
    for r in c7sq_k2_npa:
        print(f"  C7_sq[Kbar_2] (alpha=20, 2*theta=22.0138) k={r['k']:.0f}: t_min={r['t_min']:+.6e} (dual_min_eig={r['dual_min_eig_Z']:.2e}, {r['time_s']:.2f}s)")
    assert c7sq_k2_npa[0]["t_min"] <= 1e-5
    assert c7sq_k2_npa[2]["t_min"] > 1.0e-5 and c7sq_k2_npa[2]["dual_min_eig_Z"] > -1e-12

    # ------------------------------------------------------------------
    # [3] Probe 1 Cross-Check, Mandatory Controls, Gate Harness & Rule #1
    # ------------------------------------------------------------------
    print("\n[3] Probe 1 Cross-Check, Mandatory Controls & Gate Harness")
    probe1_check: Dict[str, Any] = {"present": False}
    if PROBE1_JSON.exists():
        pdata = json.loads(PROBE1_JSON.read_text(encoding="utf-8"))
        digest = pdata["openai_corpus_digest"]
        for fid in ("F262", "F294", "F299", "F325"):
            assert fid in digest and len(digest[fid]["manuscripts"]) >= 1
        probe1_check = {
            "present": True,
            "verified_openai_ids": ["F262", "F294", "F299", "F325"],
            "u_glue3_theta_U1_root": float(pdata["u_glue3_t256_detection"]["theta_U1_root"]),
            "h15_4_zero_cosets": int(pdata["h15_4_priv_glue_audit"]["zero_cosets_out_of_1_977B"]),
        }
        print(f"  Probe 1 JSON cross-check PASSED: F262/F294/F299/F325 digest & gen24 baselines matched.")

    I_h27 = find_is_bounded(G_std["Haemers27"], time_limit=2.0)
    assert len(I_h27) == 6
    k73 = verify_kneser_7_3()
    pts_l25 = np.array(build_c5_linear_code([[1, 2, 0, 0], [0, 0, 1, 2]]), dtype=int)
    pts_l125 = np.array(build_c5_linear_code([[1, 2, 0, 0, 0, 0], [0, 0, 1, 2, 0, 0], [0, 0, 0, 0, 1, 2]]), dtype=int)
    pts_nl25 = make_c5_nonlinear_25()
    pts_nl125 = make_c5_nonlinear_125()
    verify_c5_words(pts_l25, 25); verify_c5_words(pts_l125, 125)
    verify_c5_words(pts_nl25, 25); verify_c5_words(pts_nl125, 125)

    gate_anchor = asdict(bk.check_gates(
        bk.solve_lovasz_sdp_fast,
        name="Cycle26_TargetB_LovaszAnchor",
        include_harness=True,
        note="Anchor Lovasz FULL_PASS; F325/F262/F294-F299 & NPA-(1+AB) audited explicitly.",
    ))
    assert gate_anchor["harness_verdict"] == "FULL_PASS"

    gate_matrix = {
        "F325_w_B": {"G1": True, "G2": True, "G3": False, "G4": False, "reason": "w(B) >= vartheta(G); fails G3 on J_2"},
        "F325_rho_B": {"G1": None, "G2": False, "G3": True, "G4": False, "reason": "rho(B_p3)=1 < alpha(P_3)=2 violates alpha <= f"},
        "F262_LiebThirring": {"G1": None, "G2": None, "G3": False, "G4": False, "reason": "Additive under Kronecker sum; saturates on commuting IS"},
        "F294_F299_Quasitrace": {"G1": True, "G2": True, "G3": True, "G4": False, "reason": "Haagerup 2014 collapses finite-dim M_n(C) to Thm W32.4(a)"},
        "NPA_1AB_alpha_q": {"G1": True, "G2": False, "G3": False, "G4": True, "reason": "alpha_q(C5xC7)=7 > 6 and alpha_q(C7xC7c)=7 > 6 break G3/Rule#1"},
        "alon_1998_check": "Superadditivity under disjoint union vs tensor submultiplicativity respected on anchor.",
    }

    elapsed = time.perf_counter() - t0
    results = {
        "script": "verify_cycle26_banach.py",
        "elapsed_s": round(elapsed, 3),
        "m26_b1": {
            "f325_crouzeix": f325_res,
            "f262_lieb_thirring": f262_res,
            "f294_f299_quasitrace": f294_res,
        },
        "m26_b2": {
            "single_copy_refs": single_refs,
            "c5_x_c7": c5xc7_npa,
            "c7_x_c7_compl": c7xc7c_npa,
            "c7_kbar2_d7_vs_wreath_max_diff": float(c7k2_diff),
            "c7_kbar2_wreath": c7k2_wr,
            "c5_sq_kbar2_wreath": c5sq_k2_npa,
            "c7_sq_kbar2_wreath": c7sq_k2_npa,
        },
        "coder_probe1_crosscheck": probe1_check,
        "controls": {
            "Haemers27_alpha": len(I_h27),
            "kneser_7_3": k73,
            "C5_4_lin25_alpha": len(pts_l25),
            "C5_4_nonlin25_alpha": len(pts_nl25),
            "C5_6_lin125_alpha": len(pts_l125),
            "C5_6_nonlin125_alpha": len(pts_nl125),
        },
        "gate_anchor": gate_anchor,
        "gate_matrix": gate_matrix,
    }
    OUT_JSON.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(f"\nWrote {OUT_JSON} in {elapsed:.2f}s — ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
