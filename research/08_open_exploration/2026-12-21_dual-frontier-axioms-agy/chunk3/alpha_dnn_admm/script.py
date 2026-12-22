#!/usr/bin/env python3
"""Team Alpha-DNN-ADMM (Chunk 3, Dual-Frontier Program for Theta(C_7)).

Enforces FULL physical-space DNN (L_x(x_0) in PSD cap R_+, and optionally
L_x(1 - y_0) in PSD cap R_+, plus y-field entrywise nonnegativity and 1D Axiom A1)
globally on P_d(rho) via product-space over-relaxed ADMM (Douglas-Rachford
operator splitting) with:
  - Exact B_d Schur-Weyl Fourier PSD block projections (tiny blocks, max 60x60)
  - Exact unitary 2d-dimensional scipy.fft rfftn/irfftn adjoints (verified < 1e-13)
  - Exact diagonal-plus-rank-n_p normal equations (zero dense 3668x3668 solves!)
  - Automatic active-set dual Farkas certificate extraction & independent
    CLARABEL / eigvalsh verification whenever infeasibility is detected.

Write isolation: ONLY writes inside chunk3/alpha_dnn_admm/.
Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py --phase all
"""
from __future__ import annotations

import argparse
import importlib.util
import itertools
import json
import math
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any

import clarabel
import numpy as np
from scipy import fft as sfft
from scipy import linalg as sla
from scipy import sparse

OUT_DIR = Path(__file__).resolve().parent
REPO_ROOT = OUT_DIR.parents[4]
SCRIPTS_DIR = REPO_ROOT / "scripts"
W18_DIR = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
    / "runs/round2_agy/pod3_globald/r2_p3_w18"
)
CHUNK1_ANAT_PATH = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk1/alpha_anatomy/script.py"
)
CHUNK2_YFIELD_PATH = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk2/alpha_yfield/script.py"
)
M_STAR_CACHE = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk1/alpha_anatomy/m_star_cache.npz"
)
Z_A123_CACHE = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk2/alpha_yfield/z_330_a1a2a3.npz"
)
SEED_D4_M108 = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt"
)
SEED_D3_M33 = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"
)
RESULTS_PATH = OUT_DIR / "results.json"

for _p in (str(SCRIPTS_DIR), str(W18_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)


def _load_mod(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


import calibration_suite as cs  # noqa: E402
import run_d4_terwilliger as w18_run  # noqa: E402
import terwilliger_sdp as ts  # noqa: E402

aa = _load_mod("alpha_anat_c3", CHUNK1_ANAT_PATH)
ayf = _load_mod("alpha_yfield_c3", CHUNK2_YFIELD_PATH)


def load_code_file(path: Path) -> list[tuple[int, ...]]:
    with open(path, "r", encoding="utf-8") as f:
        return [
            tuple(map(int, line.split()))
            for line in f
            if line.strip() and not line.strip().startswith("#")
        ]


def verify_code_independent(pts: list[tuple[int, ...]], q: int, d: int) -> None:
    arr = np.asarray(pts, dtype=np.int32)
    assert len({tuple(p) for p in pts}) == len(pts), "Duplicate vertices"
    for i in range(len(pts)):
        diff = (arr[i + 1 :] - arr[i]) % q
        if len(diff) == 0:
            continue
        dist = np.minimum(diff, q - diff)
        assert np.all(dist.max(axis=1) >= 2), f"Conflict at vertex {i}"


# ---------------------------------------------------------------------------
# 1. Exact Physical-Space Operator Bundle & Unitary Adjoint Verification
# ---------------------------------------------------------------------------
def build_admm_problem(
    q: int,
    d: int,
    rho: float,
    eff_only: bool = False,
    include_t_ge_0: bool = True,
    include_edge3_zero: bool = True,
    include_t_le_p: bool = False,
    include_rlt_11x: bool = False,
    include_clq3: bool = True,
    include_y_dnn: bool = False,
    include_A1: bool = False,
    fix_phi1_ee0: bool = False,
    data: dict[str, Any] | None = None,
    vg: np.ndarray | None = None,
    phv: np.ndarray | None = None,
    workers: int = -1,
    verbose: bool = False,
) -> dict[str, Any]:
    """Build exact B_d-symmetrized ADMM operator bundle for P_d(rho).

    All Fourier operators are scaled by N so that:
      sum_b deg(b) (N A_{m0,b})^T (N A_{m0,b}) = diag(m_v)   EXACTLY,
      sum_b deg(b) (N A_{m1,b})^T (N A_{m1,b}) = diag_t + dense(n_p x n_p) EXACTLY.

    Physical operators (all normalized by / c = N / sigma):
      - W_0(z) = (N / sigma) L_x(x_0)(z) = N * irfftn(T_hat(z))
               = E[x_0 x_u x_v] / c   (t_ge_0, edge3=0, optional t_le_p/rlt_11x)
      - W_1(z) = (N / sigma) L_x(1 - y_0)(z)
               = (N / sigma) p(u - v) - sum_{s in {0,1}^d} W_0(u+s, v+s)
               = E[x_u x_v (1 - y_0)] / c   (clq3_pos, all N x N pairs!)
      - Optional y-field physical matrices (all / c):
        - H_xyy_c(z) = E[x_0 y_u y_v] / c
        - W_x0_y1my(z) = P_{y0}(u) - H_xyy(u, v) = E[x_0 y_u (1 - y_v)] / c >= 0
        - W_x0_1my1my(z) = 1 - P_{y0}(u) - P_{y0}(v) + H_xyy(u, v) >= 0
        - W_1my_y0(z) = E[(1 - y_u)(1 - y_v) y_0] / c >= 0  (contains y3_100!)
        - W_1my_1my0(z) = E[(1 - y_u)(1 - y_v)(1 - y_0)] / c >= 0 (contains y3_111!)
    """
    t0 = time.perf_counter()
    if data is None:
        data = w18_run.build_fast_terwilliger_data(
            q, d, rho, eff_only=eff_only, use_clique_localizer=True, verbose=verbose
        )
    if vg is None or phv is None:
        vg, phv = aa.build_fourier_triple_vid_map(data)

    N = data["N"]
    sigma = data["sigma"]
    cval = sigma / N
    inv_c = N / sigma
    half = q // 2
    n_vars = data["n_vars"]
    n_p = data["n_p_vars"]
    lin = data["lin"]

    # Map indices: -1 -> n_vars (const sigma), -2 -> n_vars + 1 (zero)
    shape_2d = (q,) * (2 * d)
    half_last = half + 1
    rshape = (q,) * (2 * d - 1) + (half_last,)
    vg_nd = vg.reshape(shape_2d)
    vg_half = vg_nd[..., :half_last]
    v_remap_half = np.where(vg_half >= 0, vg_half, np.where(vg_half == -1, n_vars, n_vars + 1)).ravel()
    v_remap_full = np.where(vg >= 0, vg, np.where(vg == -1, n_vars, n_vars + 1)).ravel()

    # Exact multiplicity weights for rfftn inner product (odd q: k=0 -> 1, k>=1 -> 2)
    mult_1d = np.full(half_last, 2.0, dtype=float)
    mult_1d[0] = 1.0
    mult_half = np.broadcast_to(mult_1d, rshape).ravel()
    mult_half_nd = np.broadcast_to(mult_1d, rshape)

    # Full orbit counts m_v = #{(xi1, xi2) : vg[xi1, xi2] == v}
    m_v = np.bincount(v_remap_full, minlength=n_vars + 2)[:n_vars].astype(float)

    # Precompute 1D cube multipliers f_cube(xi) = prod_j (1 + exp(-2pi i xi_j / q))
    # and phi_cube(eta) = prod_j (1 + exp(+2pi i eta_j / q)) = conj(f_cube(eta))
    ang = 2.0 * math.pi * np.arange(q) / q
    f1 = 1.0 + np.exp(-1j * ang)
    V_arr = np.asarray(data["info"]["V"], dtype=np.int32)
    f_cube = np.ones(N, dtype=np.complex128)
    for j in range(d):
        f_cube *= f1[V_arr[:, j]]
    phi_cube = np.conj(f_cube)
    phi_cube_sq = (np.abs(phi_cube) ** 2)

    # Precompute xi1 + xi2 index table on the rfft half-grid!
    pows = np.array([q ** (d - 1 - j) for j in range(d)], dtype=np.int32)
    xi_all = V_arr  # (N, d)
    # Reshape half-grid indices as (N, N_half) where N_half = q**(d-1) * half_last
    N_half = (q ** (d - 1)) * half_last
    xi2_half_mask = xi_all[:, -1] < half_last
    xi2_half_idx = np.flatnonzero(xi2_half_mask)
    assert len(xi2_half_idx) == N_half
    xi2_half = xi_all[xi2_half_idx]  # (N_half, d)

    # phi_cube(xi1 + xi2) on (N, N_half):
    eta_half = np.zeros((N, N_half), dtype=np.int32)
    for j in range(d):
        eta_half += ((xi_all[:, j][:, None] + xi2_half[:, j][None, :]) % q) * int(pows[j])
    phi_sum_half = phi_cube[eta_half]  # complex128, (N, N_half)
    phi_sum_sq_half = (phi_sum_half.real ** 2 + phi_sum_half.imag ** 2)

    # Diagonal p_hat entries where xi1 + xi2 == 0 on (N, N_half)
    neg_v = np.array([(((-V_arr[i]) % q) @ pows) for i in range(N)], dtype=np.int32)
    diag_r = neg_v[xi2_half_idx]  # xi1 = -xi2
    diag_c = np.arange(N_half, dtype=np.int32)
    diag_pvid = phv[diag_r]  # var id (-1 const, -2 zero, >=0 p_var)
    diag_pos_mask = diag_pvid >= 0
    diag_r_pos = diag_r[diag_pos_mask]
    diag_c_pos = diag_c[diag_pos_mask]
    diag_v_pos = diag_pvid[diag_pos_mask]

    # Constant contribution to H_1 from xi1 + xi2 == 0 at xi1 = 0 (const sigma)
    diag_const_mask = diag_pvid == -1
    diag_r_const = diag_r[diag_const_mask]
    diag_c_const = diag_c[diag_const_mask]

    # Compute exact weight array for H_1 normal operator:
    # For W_1 = (N/sigma) P - F_ly(z):
    #   On any entry (xi1, xi2) with xi1 + xi2 != 0: H_1 = -phi_cube(xi1+xi2) * t_hat
    #   On xi1 + xi2 == 0: H_1 = (N/sigma - 2^d) * p_hat(xi1)!
    # Notice: EVERY p_hat(xi1) lives in a disjoint orbit from t_orbs, AND on xi1+xi2==0
    # the coefficient is (inv_c - 2^d) instead of (-2^d)!
    # Wait — what about xi1 = 0 or xi2 = 0 (where t_hat also equals p_hat)?
    # There xi1+xi2 = xi2 (or xi1) != 0, so coeff is -phi_cube(xi2) (or -phi_cube(xi1))!
    # Therefore F_1^* F_1 IS STILL 100% DIAGONAL on ALL n_vars variables!!
    # Let's compute its exact diagonal d_W1 directly!
    mult_mat = np.broadcast_to(mult_1d, (N,) + (q,) * (d - 1) + (half_last,)).reshape(N, N_half)
    coeff_sq_h1 = phi_sum_sq_half.copy()
    # Replace on xi1 + xi2 == 0:
    coeff_sq_h1[diag_r, diag_c] = (inv_c - float(2 ** d)) ** 2
    d_W1 = np.bincount(
        v_remap_half, weights=(mult_mat * coeff_sq_h1).ravel(), minlength=n_vars + 2
    )[:n_vars].astype(float)

    # Also build H_1 linear multiplier matrix (complex) with exact diagonal replacement
    H1_mult = -phi_sum_half.copy()
    H1_mult[diag_r, diag_c] = inv_c - float(2 ** d)
    # Wait: double check H1_mult at xi1=0, xi2=0!
    # At (0, 0): t_hat = sigma, p_hat = sigma, phi_cube(0) = 2^d.
    # H_1[0, 0] = (N/sigma)*sigma - 2^d * sigma = (inv_c - 2^d) * sigma. Matches!

    # Physical-space edge masks (for S_0)
    is_edge_1d = np.all(np.minimum(V_arr, q - V_arr) <= 1, axis=1)
    is_edge_1d[0] = False
    edge_idx_1d = np.flatnonzero(is_edge_1d)
    # Shift-minus table: diff_idx[u, v] = idx((u - v) % q)
    # Needed for edge3_mask and t_le_p / rlt_11x!
    shift_minus = np.zeros((N, N), dtype=np.int32)
    shift_plus = np.zeros((N, N), dtype=np.int32)
    for j in range(d):
        vj = V_arr[:, j]
        pw = int(pows[j])
        shift_minus += ((vj[:, None] - vj[None, :]) % q) * pw
        shift_plus += ((vj[:, None] + vj[None, :]) % q) * pw

    edge3_mask = is_edge_1d[:, None] | is_edge_1d[None, :] | is_edge_1d[shift_minus]

    # Exact scaled PSD block operators: M_k_s = N * (A_k z + c_k)
    blocks_s = []
    G0_diag = np.zeros(n_vars, dtype=float)
    G1_full_pp = np.zeros((n_p, n_p), dtype=float)
    G1_diag_t = np.zeros(n_vars - n_p, dtype=float)
    g1_rhs_const = np.zeros(n_vars, dtype=float)
    for bd in data["blocks"]:
        deg = float(bd["deg"])
        A0_s = (N * bd["A_m0"]).tocsc()
        c0_s = N * bd["c_m0"].astype(float)
        A1_s = (N * bd["A_m1"]).tocsc()
        c1_s = N * bd["c_m1"].astype(float)
        sr, sc, s_sc = w18_run.svec_col_major_indices(bd["size"])
        blocks_s.append(
            {
                "size": bd["size"],
                "deg": deg,
                "n_svec": bd["n_svec"],
                "A0": A0_s,
                "A0T": A0_s.T.tocsc(),
                "c0": c0_s,
                "A1": A1_s,
                "A1T": A1_s.T.tocsc(),
                "c1": c1_s,
                "sr": sr,
                "sc": sc,
                "s_sc": s_sc,
                "inv_s_sc": 1.0 / s_sc,
                "triu_r": sr,
                "triu_c": sc,
            }
        )
        # Accumulate exact Gram matrices
        G0_diag += deg * np.asarray(A0_s.multiply(A0_s).sum(axis=0)).ravel()
        A1_p = A1_s[:, :n_p].toarray()
        G1_full_pp += deg * (A1_p.T @ A1_p)
        G1_diag_t += deg * np.asarray(A1_s[:, n_p:].multiply(A1_s[:, n_p:]).sum(axis=0)).ravel()
        g1_rhs_const += deg * (A1_s.T @ c1_s)

    # Verify exact block-diagonal Gram identities!
    assert np.max(np.abs(G0_diag - m_v)) < 1e-8 * max(1.0, m_v.max()), "G0_diag != m_v!"

    # Optional y-field Fourier operators (all N x N physical matrices / c)
    # Using exact cube-convolution multipliers in rfftn half-space:
    #   H_xyy: f_cube(xi1) * f_cube(xi2) * t_hat(xi1, xi2)
    #   T_yyy: f_cube(xi1) * f_cube(xi2) * phi_cube(xi1+xi2) * t_hat(xi1, xi2)
    #   P_y0(u): delta_{xi2=0} * f_cube(xi1) * p_hat(xi1)
    #   E_yy(u): delta_{xi2=0} * |f_cube(xi1)|^2 * p_hat(xi1)
    #   E_yy(u-v): delta_{xi1+xi2=0} * |f_cube(xi1)|^2 * p_hat(xi1)
    #   const: delta_{xi1=xi2=0}
    y_ops: dict[str, Any] = {}
    if include_y_dnn:
        f1_full = f_cube[:, None]
        f2_half = f_cube[xi2_half_idx][None, :]
        fc_sq = (f_cube.real ** 2 + f_cube.imag ** 2)
        # Note: idx where xi2 == 0 is col 0; idx where xi1 == 0 is row 0!
        # For x0_y1my(u, v) = P_y0(u) - H_xyy(u, v) >= 0:
        #   In rfftn space:
        #     if xi2 == 0: f_cube(xi1) * p_hat(xi1) - f_cube(xi1)*2*t_hat(xi1,0)
        #                  = -f_cube(xi1) * p_hat(xi1)  (since t_hat(xi1,0)=p_hat(xi1) and f_cube(0)=2^d!)
        #     wait: check P_y0(u) = (1/N) sum_xi f_cube(xi) p_hat(xi) e^{2pi i xi.u/q}
        #           = (1/N) sum_{xi1, xi2=0} (N * (1/sigma) * f_cube(xi1) p_hat(xi1)) e^{2pi i xi1.u/q}
        #     Since W_0 uses N * irfftn(T_hat) = (1/N) sum T_hat e^{...}, YES! Scale is inv_c = N/sigma!
        M_xyy = f1_full * f2_half
        M_yyy = M_xyy * phi_sum_half

        # Build exact half-grid multipliers & constant offsets for:
        #   1) W_x0_y1my = P_y0(u) - H_xyy(u, v)
        #   2) W_x0_1my1my = 1 - P_y0(u) - P_y0(v) + H_xyy(u, v)
        #   3) W_1my_y0 = 2^d - Eyy(u) - Eyy(v) + T_yyy(u, v)
        #   4) W_1my_1my0 = (inv_c - 3*2^d) + Eyy(u) + Eyy(v) + Eyy(u-v) - T_yyy(u, v)
        M_x0_y1my = -M_xyy.copy()
        M_x0_y1my[:, 0] += inv_c * f_cube  # xi2 == 0 term: P_y0(u)

        M_x0_1my1my = M_xyy.copy()
        M_x0_1my1my[:, 0] -= inv_c * f_cube  # -P_y0(u)
        M_x0_1my1my[0, :] -= inv_c * f_cube[xi2_half_idx]  # -P_y0(v)
        # +1 (in s_phys units) -> +inv_c (in W=s_phys/c units) -> H[0,0] += N * inv_c
        c_x0_1my1my = float(N * inv_c)

        M_1my_y0 = M_yyy.copy()
        M_1my_y0[:, 0] -= inv_c * fc_sq  # -Eyy(u)
        M_1my_y0[0, :] -= inv_c * fc_sq[xi2_half_idx]  # -Eyy(v)
        c_1my_y0 = float(N * inv_c * (2 ** d))

        M_1my_1my0 = -M_yyy.copy()
        M_1my_1my0[:, 0] += inv_c * fc_sq  # +Eyy(u)
        M_1my_1my0[0, :] += inv_c * fc_sq[xi2_half_idx]  # +Eyy(v)
        M_1my_1my0[diag_r, diag_c] += inv_c * fc_sq[diag_r]  # +Eyy(u-v)
        c_1my_1my0 = float(N * inv_c * (inv_c - 3.0 * (2 ** d)))

        for nm, Mk, ck in (
            ("x0_y1my", M_x0_y1my, 0.0),
            ("x0_1my1my", M_x0_1my1my, c_x0_1my1my),
            ("1my_y0", M_1my_y0, c_1my_y0),
            ("1my_1my0", M_1my_1my0, c_1my_1my0),
        ):
            sq = Mk.real ** 2 + Mk.imag ** 2
            dg = np.bincount(v_remap_half, weights=(mult_mat * sq).ravel(), minlength=n_vars + 2)[:n_vars].astype(float)
            rhs_c = np.zeros(n_vars, dtype=float)
            # Constant offset only hits (0,0) which has v = -1 (no variable dependence!)
            # Check: M[0,0] * sigma + ck does not depend on z.
            y_ops[nm] = {"M": Mk, "c00": ck, "diag": dg, "rhs_c": rhs_c}

    # Linear constraints: A_lin z <= b_lin
    A_lin_rows = [lin["A_ub_2pt"].astype(float)]
    b_lin_rows = [lin["b_ub_2pt"].astype(float)]
    lin_tags = list(lin["tags_2pt"])
    n_lin_2pt = len(lin["b_ub_2pt"])

    # Exact Phi=1, E_edge=0 equalities (expressed as two inequalities for simplicity,
    # OR handled as exact equality cone {s = 0}!)
    eq_rows = []
    eq_rhs = []
    if fix_phi1_ee0:
        # phi_c @ z + phi_const = 1
        eq_rows.append(lin["phi_c"].copy())
        eq_rhs.append(1.0 - float(lin["phi_const"]))
        # ee_c @ z + ee_const = 0
        eq_rows.append(lin["ee_c"].copy())
        eq_rhs.append(-float(lin["ee_const"]))
    A_eq = np.asarray(eq_rows, dtype=float) if eq_rows else np.zeros((0, n_vars), dtype=float)
    b_eq = np.asarray(eq_rhs, dtype=float) if eq_rhs else np.zeros(0, dtype=float)

    # Optional 1D Axiom A1 (10 rows touching t_vars too!)
    A1_mat = np.zeros((0, n_vars), dtype=float)
    b1_vec = np.zeros(0, dtype=float)
    a1_tags: list[str] = []
    if include_A1:
        A1_mat, b1_vec, a1_tags = ayf.build_A1_rows(data, vg)
        # Scale each row of A1 to unit row norm for well-conditioned ADMM!
        r_norms = np.maximum(np.linalg.norm(A1_mat, axis=1), 1e-12)
        A1_mat = A1_mat / r_norms[:, None]
        b1_vec = b1_vec / r_norms

    A_lin_2pt = lin["A_ub_2pt"].astype(float)
    b_lin_2pt = lin["b_ub_2pt"].astype(float)
    # Row-normalize A_lin_2pt (remember A_lin_2pt only touches n_p columns!)
    assert np.max(np.abs(A_lin_2pt[:, n_p:])) == 0.0, "A_ub_2pt unexpectedly touches t_vars!"
    lin_rn = np.maximum(np.linalg.norm(A_lin_2pt, axis=1), 1e-12)
    A_lin_2pt_s = A_lin_2pt / lin_rn[:, None]
    b_lin_2pt_s = b_lin_2pt / lin_rn

    # Also store row-normalized A_eq (touches only n_p!)
    if len(b_eq) > 0:
        assert np.max(np.abs(A_eq[:, n_p:])) == 0.0, "A_eq unexpectedly touches t_vars!"
        eq_rn = np.maximum(np.linalg.norm(A_eq, axis=1), 1e-12)
        A_eq_s = A_eq / eq_rn[:, None]
        b_eq_s = b_eq / eq_rn
    else:
        A_eq_s = A_eq
        b_eq_s = b_eq

    # Physical 2-pt / 3-pt orbit metadata (useful for reporting & active-set extraction)
    return {
        "q": q,
        "d": d,
        "N": N,
        "rho": float(rho),
        "sigma": float(sigma),
        "c": float(cval),
        "inv_c": float(inv_c),
        "half": half,
        "half_last": half_last,
        "rshape": rshape,
        "shape_2d": shape_2d,
        "N_half": N_half,
        "n_vars": n_vars,
        "n_p": n_p,
        "data": data,
        "vg": vg,
        "phv": phv,
        "v_remap_half": v_remap_half,
        "v_remap_full": v_remap_full,
        "mult_mat": mult_mat,
        "mult_half": mult_half,
        "m_v": m_v,
        "blocks_s": blocks_s,
        "G0_diag": G0_diag,
        "G1_full_pp": G1_full_pp,
        "G1_diag_t": G1_diag_t,
        "g1_rhs_const": g1_rhs_const,
        "H1_mult": H1_mult,
        "d_W1": d_W1,
        "y_ops": y_ops,
        "edge3_mask": edge3_mask,
        "shift_minus": shift_minus,
        "shift_plus": shift_plus,
        "A_lin_2pt_s": A_lin_2pt_s,
        "b_lin_2pt_s": b_lin_2pt_s,
        "A_lin_2pt_raw": A_lin_2pt,
        "b_lin_2pt_raw": b_lin_2pt,
        "lin_rn": lin_rn,
        "A_eq_s": A_eq_s,
        "b_eq_s": b_eq_s,
        "A_eq_raw": A_eq,
        "b_eq_raw": b_eq,
        "A1_s": A1_mat,
        "b1_s": b1_vec,
        "a1_tags": a1_tags,
        "include_t_ge_0": include_t_ge_0,
        "include_edge3_zero": include_edge3_zero,
        "include_t_le_p": include_t_le_p,
        "include_rlt_11x": include_rlt_11x,
        "include_clq3": include_clq3,
        "include_y_dnn": include_y_dnn,
        "include_A1": include_A1,
        "fix_phi1_ee0": fix_phi1_ee0,
        "workers": workers,
        "build_time_s": time.perf_counter() - t0,
    }


# ---------------------------------------------------------------------------
# 2. Fast Forward & Exact Adjoint Operators
# ---------------------------------------------------------------------------
def fwd_rfft_map(prob: dict[str, Any], z: np.ndarray, M_mult: np.ndarray | None, c00: float = 0.0) -> np.ndarray:
    """Compute real (N, N) matrix W = N * irfftn(H(z)) where H = M_mult * T_hat(z) + c00 * e_{0,0}."""
    n_vars = prob["n_vars"]
    sigma = prob["sigma"]
    N = prob["N"]
    vals = np.empty(n_vars + 2, dtype=float)
    vals[:n_vars] = z
    vals[n_vars] = sigma
    vals[n_vars + 1] = 0.0
    H = vals[prob["v_remap_half"]].reshape(prob["N"], prob["N_half"])
    if M_mult is not None:
        H = M_mult * H
    else:
        H = H.astype(np.complex128, copy=True)
    if c00 != 0.0:
        H[0, 0] += c00
    W = sfft.irfftn(
        H.reshape(prob["rshape"]),
        s=prob["shape_2d"],
        axes=tuple(range(2 * prob["d"])),
        workers=prob["workers"],
    )
    return (N * W).reshape(N, N)


def adj_rfft_map(prob: dict[str, Any], Y: np.ndarray, M_mult: np.ndarray | None) -> np.ndarray:
    """Exact adjoint F^*(Y) satisfying <F(z) - F(0), Y> = <z, F^*(Y)> for ALL z, Y."""
    N = prob["N"]
    n_vars = prob["n_vars"]
    H = sfft.rfftn(Y.reshape(prob["shape_2d"]), workers=prob["workers"]).reshape(N, prob["N_half"]) / N
    if M_mult is not None:
        w = (prob["mult_mat"] * (M_mult.real * H.real + M_mult.imag * H.imag)).ravel()
    else:
        w = (prob["mult_mat"] * H.real).ravel()
    return np.bincount(prob["v_remap_half"], weights=w, minlength=n_vars + 2)[:n_vars]


def verify_all_adjoints(prob: dict[str, Any], seed: int = 42) -> dict[str, float]:
    """Verify <F(z) - F(0), Y> = <z, F^*(Y)> to < 1e-13 for EVERY operator!"""
    rng = np.random.default_rng(seed)
    z = rng.standard_normal(prob["n_vars"])
    z_zero = np.zeros(prob["n_vars"])
    N = prob["N"]
    errs: dict[str, float] = {}

    def check(name: str, fwd_fn, adj_fn):
        Y = rng.standard_normal((N, N))
        Fz = fwd_fn(z) - fwd_fn(z_zero)
        lhs = float(np.sum(Fz * Y))
        rhs = float(np.dot(z, adj_fn(Y)))
        rel = abs(lhs - rhs) / max(1.0, abs(lhs), abs(rhs))
        errs[name] = rel
        assert rel < 1e-13, f"Adjoint mismatch on {name}: lhs={lhs}, rhs={rhs}, rel={rel:.3e}"

    check("W0_S0", lambda v: fwd_rfft_map(prob, v, None, 0.0), lambda Y: adj_rfft_map(prob, Y, None))
    check(
        "W1_Lx1my",
        lambda v: fwd_rfft_map(prob, v, prob["H1_mult"], 0.0),
        lambda Y: adj_rfft_map(prob, Y, prob["H1_mult"]),
    )
    for nm, op in prob["y_ops"].items():
        check(
            f"y_{nm}",
            lambda v, _op=op: fwd_rfft_map(prob, v, _op["M"], _op["c00"]),
            lambda Y, _op=op: adj_rfft_map(prob, Y, _op["M"]),
        )

    # Also verify exact diagonal Gram for W0, W1, and y_ops using random z!
    for nm, M_m, dg in (
        [("W0_Gram", None, prob["m_v"]), ("W1_Gram", prob["H1_mult"], prob["d_W1"])]
        + [(f"y_{k}_Gram", op["M"], op["diag"]) for k, op in prob["y_ops"].items()]
    ):
        Fz = fwd_rfft_map(prob, z, M_m, 0.0) - fwd_rfft_map(prob, z_zero, M_m, 0.0)
        adj = adj_rfft_map(prob, Fz, M_m)
        ref = dg * z
        rel = float(np.max(np.abs(adj - ref)) / max(1.0, np.max(np.abs(ref))))
        errs[nm] = rel
        assert rel < 1e-12, f"Gram mismatch on {nm}: rel={rel:.3e}"

    # Verify PSD blocks sum_b deg(b) A0^T (A0 z) == m_v * z and A1^T (A1 z)
    acc0 = np.zeros(prob["n_vars"])
    acc1 = np.zeros(prob["n_vars"])
    for bs in prob["blocks_s"]:
        acc0 += bs["deg"] * (bs["A0T"] @ (bs["A0"] @ z))
        acc1 += bs["deg"] * (bs["A1T"] @ (bs["A1"] @ z))
    e_g0 = float(np.max(np.abs(acc0 - prob["m_v"] * z)) / max(1.0, np.max(np.abs(prob["m_v"] * z))))
    n_p = prob["n_p"]
    ref1 = np.empty(prob["n_vars"])
    ref1[:n_p] = prob["G1_full_pp"] @ z[:n_p]
    ref1[n_p:] = prob["G1_diag_t"] * z[n_p:]
    e_g1 = float(np.max(np.abs(acc1 - ref1)) / max(1.0, np.max(np.abs(ref1))))
    errs["M0_Gram"] = e_g0
    errs["M1_Gram"] = e_g1
    assert e_g0 < 1e-12 and e_g1 < 1e-12, f"PSD Gram mismatch: {e_g0}, {e_g1}"
    return errs


# ---------------------------------------------------------------------------
# 3. Projection onto PSD Cone (in CLARABEL svec coords) & Physical Cone
# ---------------------------------------------------------------------------
def proj_psd_svec(v: np.ndarray, m_b: int, sr: np.ndarray, sc: np.ndarray, s_sc: np.ndarray, inv_s_sc: np.ndarray) -> tuple[np.ndarray, float]:
    """Exact Frobenius projection of symmetric matrix (in svec coords) onto S_+^{m_b}.
    Returns (v_proj, min_eig_before_proj).
    """
    M = np.zeros((m_b, m_b), dtype=float)
    vals = v * inv_s_sc
    M[sr, sc] = vals
    M[sc, sr] = vals
    evals, evecs = np.linalg.eigh(M)
    min_ev = float(evals[0])
    if min_ev >= 0.0:
        return v.copy(), min_ev
    pos = np.maximum(0.0, evals)
    nz = pos > 0.0
    if not np.any(nz):
        return np.zeros_like(v), min_ev
    Mp = (evecs[:, nz] * pos[nz]) @ evecs[:, nz].T
    Mp = 0.5 * (Mp + Mp.T)
    return Mp[sr, sc] * s_sc, min_ev


def _build_z_solve(
    prob: dict[str, Any],
    w_m0: float,
    w_m1: float,
    w_w0: float,
    w_w1: float,
    w_y: float,
    w_lin: float,
    w_eq: float,
    w_a1: float,
) -> dict[str, Any]:
    """Precompute exact O(n_vars + n_p^3 + n_A1^2 * n_vars) solver for:
       (D + [P_pp, 0; 0, 0] + w_a1 * A1^T A1) z = rhs
    using Cholesky on n_p x n_p and Sherman-Morrison-Woodbury on A1 (rank <= 10)!
    """
    n_vars = prob["n_vars"]
    n_p = prob["n_p"]

    D = w_m0 * prob["G0_diag"]
    if prob["include_t_ge_0"] or prob["include_edge3_zero"]:
        D = D + w_w0 * prob["m_v"]
    if prob["include_clq3"]:
        D = D + w_w1 * prob["d_W1"]
    if prob["include_y_dnn"]:
        for op in prob["y_ops"].values():
            D = D + w_y * op["diag"]

    # Dense n_p x n_p block from M1, A_lin_2pt, A_eq
    H_pp = np.diag(D[:n_p]) + w_m1 * prob["G1_full_pp"]
    if w_lin > 0.0 and len(prob["b_lin_2pt_s"]) > 0:
        Ap = prob["A_lin_2pt_s"][:, :n_p]
        H_pp += w_lin * (Ap.T @ Ap)
    if w_eq > 0.0 and len(prob["b_eq_s"]) > 0:
        Ae = prob["A_eq_s"][:, :n_p]
        H_pp += w_eq * (Ae.T @ Ae)
    # Regularize tiny numerical zero if any
    H_pp = 0.5 * (H_pp + H_pp.T)
    cho_pp = sla.cho_factor(H_pp)

    # Diagonal on t_vars
    D_t = D[n_p:] + w_m1 * prob["G1_diag_t"]
    inv_D_t = 1.0 / D_t

    def apply_H0_inv(rhs: np.ndarray) -> np.ndarray:
        out = np.empty_like(rhs)
        out[:n_p] = sla.cho_solve(cho_pp, rhs[:n_p])
        out[n_p:] = rhs[n_p:] * inv_D_t
        return out

    # Woodbury for A1 (m <= 10 rows):
    # (H0 + w_a1 * A1^T A1)^{-1} = H0^{-1} - H0^{-1} A1^T (I/w_a1 + A1 H0^{-1} A1^T)^{-1} A1 H0^{-1}
    use_smw = (prob["include_A1"] and w_a1 > 0.0 and len(prob["b1_s"]) > 0)
    if use_smw:
        A1 = prob["A1_s"]
        m1 = A1.shape[0]
        # H0^{-1} A1^T (shape n_vars x m1)
        HA1T = np.column_stack([apply_H0_inv(A1[i]) for i in range(m1)])
        S_smw = (1.0 / w_a1) * np.eye(m1) + (A1 @ HA1T)
        S_smw = 0.5 * (S_smw + S_smw.T)
        cho_smw = sla.cho_factor(S_smw)

        def solve(rhs: np.ndarray) -> np.ndarray:
            y0 = apply_H0_inv(rhs)
            t = sla.cho_solve(cho_smw, A1 @ y0)
            return y0 - HA1T @ t
    else:
        solve = apply_H0_inv

    return {
        "solve": solve,
        "w_m0": w_m0,
        "w_m1": w_m1,
        "w_w0": w_w0,
        "w_w1": w_w1,
        "w_y": w_y,
        "w_lin": w_lin,
        "w_eq": w_eq,
        "w_a1": w_a1,
    }


def eval_full_state(prob: dict[str, Any], z: np.ndarray) -> dict[str, Any]:
    """Independently audit ALL Fourier PSD blocks, 2-pt linear constraints,
    Phi/Psi/E_edge, physical W_0 (t_ge_0, edge3), physical W_1 (clq3_pos),
    and all y-field / A1 inequalities on a candidate vector z."""
    data = prob["data"]
    lin = data["lin"]
    N = prob["N"]
    # 1. Objectives & 2-pt linear
    phi = float(lin["phi_c"] @ z + lin["phi_const"])
    psi = float(lin["psi_c"] @ z + lin["psi_const"])
    ee = float(lin["ee_c"] @ z + lin["ee_const"])
    lin_slacks = prob["b_lin_2pt_raw"] - prob["A_lin_2pt_raw"] @ z
    min_lin_slack = float(lin_slacks.min()) if len(lin_slacks) else 0.0
    max_eq_viol = float(np.max(np.abs(prob["A_eq_raw"] @ z - prob["b_eq_raw"]))) if len(prob["b_eq_raw"]) else 0.0

    # 2. Fourier PSD blocks (original unscaled scale = block_s / N)
    min_m0 = float("inf")
    min_m1 = float("inf")
    for bs in prob["blocks_s"]:
        s0 = (bs["A0"] @ z + bs["c0"]) / N
        s1 = (bs["A1"] @ z + bs["c1"]) / N
        _, e0 = proj_psd_svec(s0, bs["size"], bs["sr"], bs["sc"], bs["s_sc"], bs["inv_s_sc"])
        _, e1 = proj_psd_svec(s1, bs["size"], bs["sr"], bs["sc"], bs["s_sc"], bs["inv_s_sc"])
        min_m0 = min(min_m0, e0)
        min_m1 = min(min_m1, e1)

    # 3. Physical s_phys = L_x(x_0) / c = c * W0
    cval = prob["c"]
    W0 = fwd_rfft_map(prob, z, None, 0.0) * cval
    edge_mask = prob["edge3_mask"]
    min_t_valid = float(W0[~edge_mask].min())
    max_abs_edge3 = float(np.max(np.abs(W0[edge_mask]))) if np.any(edge_mask) else 0.0
    n_t_neg = int(np.sum((~edge_mask) & (W0 < -1e-7)))
    n_t_neg_1e5 = int(np.sum((~edge_mask) & (W0 < -1e-5)))

    # 4. Physical W_1 = L_x(1 - y_0) / c = clq3_pos
    W1 = fwd_rfft_map(prob, z, prob["H1_mult"], 0.0) * cval
    min_clq3 = float(W1.min())
    n_clq3_neg = int(np.sum(W1 < -1e-7))

    # 5. Physical p(u) (exact 2-pt marginal from P_inv!) and t_le_p / rlt_11x
    p_phys_orb = lin["P_inv"] @ z + lin["p_inv_const"]
    p_phys = p_phys_orb[data["info"]["v_orb2"]]
    max_s0_minus_p = float(np.max(np.abs(W0[0, :] - p_phys)))
    sm = prob["shift_minus"]
    # t_le_p: p(u) - W0[u,v] >= 0
    min_t_le_p = float((p_phys[:, None] - W0).min())
    # rlt_11x: 1 - p(u) - p(u-v) + W0[u,v] >= 0
    min_rlt_11x = float((1.0 - p_phys[:, None] - p_phys[sm] + W0).min())

    # 6. y-field inequalities (via exact cube sums on W0!)
    H_xyy, T_yyy = ayf.compute_T_yyy(W0, prob["q"], prob["d"])
    _, _, _, neg_cube_idx, _ = ayf.build_shift_tables(prob["q"], prob["d"])
    P_y0 = p_phys[prob["shift_plus"][:, neg_cube_idx]].sum(axis=1)
    Ey_c = float(2 ** prob["d"])
    diff_counts: dict[int, int] = defaultdict(int)
    for s in neg_cube_idx:
        for t in neg_cube_idx:
            diff_counts[int(sm[t, s])] += 1
    d_idxs = np.array(list(diff_counts.keys()), dtype=np.int32)
    d_wts = np.array(list(diff_counts.values()), dtype=float)
    Eyy_c = (p_phys[prob["shift_plus"][:, d_idxs]] * d_wts[None, :]).sum(axis=1)

    min_x0_y1my = float((P_y0[:, None] - H_xyy).min())
    min_x0_1my1my = float((1.0 - P_y0[:, None] - P_y0[None, :] + H_xyy).min())
    min_y3_100 = float((Ey_c - Eyy_c[:, None] - Eyy_c[None, :] + T_yyy).min())
    min_y3_111 = float(((prob["inv_c"] - 3.0 * Ey_c) + Eyy_c[:, None] + Eyy_c[None, :] + Eyy_c[sm] - T_yyy).min())

    # Cross-check y_ops Fourier maps against exact cube-sum matrices (report max err; exact when s0==p)
    max_y_op_err = 0.0
    if prob["y_ops"]:
        direct_y = {
            "x0_y1my": P_y0[:, None] - H_xyy,
            "x0_1my1my": 1.0 - P_y0[:, None] - P_y0[None, :] + H_xyy,
            "1my_y0": Ey_c - Eyy_c[:, None] - Eyy_c[None, :] + T_yyy,
            "1my_1my0": (prob["inv_c"] - 3.0 * Ey_c) + Eyy_c[:, None] + Eyy_c[None, :] + Eyy_c[sm] - T_yyy,
        }
        for nm, mat_ref in direct_y.items():
            if nm not in prob["y_ops"]:
                continue
            op = prob["y_ops"][nm]
            mat_f = fwd_rfft_map(prob, z, op["M"], op["c00"]) * cval
            err = float(np.max(np.abs(mat_f - mat_ref)))
            max_y_op_err = max(max_y_op_err, err)

    # 7. Axiom A1 slack (normalized rows if built, else raw)
    min_a1_slack = float((prob["b1_s"] - prob["A1_s"] @ z).min()) if len(prob["b1_s"]) else 0.0

    return {
        "Phi": phi,
        "Psi": psi,
        "E_edge": ee,
        "min_p_phys": float(p_phys.min()),
        "max_p_phys": float(p_phys.max()),
        "min_lin_slack": min_lin_slack,
        "max_eq_viol": max_eq_viol,
        "min_m0_eig": min_m0,
        "min_m1_eig": min_m1,
        "min_t_ge_0": min_t_valid,
        "max_abs_edge3": max_abs_edge3,
        "n_t_neg_1e7": n_t_neg,
        "n_t_neg_1e5": n_t_neg_1e5,
        "min_clq3_pos": min_clq3,
        "n_clq3_neg_1e7": n_clq3_neg,
        "min_t_le_p": min_t_le_p,
        "min_rlt_11x": min_rlt_11x,
        "min_x0_y1my": min_x0_y1my,
        "min_x0_1my1my": min_x0_1my1my,
        "min_y3_100": min_y3_100,
        "min_y3_111": min_y3_111,
        "min_a1_slack": min_a1_slack,
        "max_s0_minus_p": max_s0_minus_p,
        "max_y_op_err": max_y_op_err,
    }


# ---------------------------------------------------------------------------
# 4. Product-Space Over-Relaxed ADMM Solver (+ Infeasibility Farkas Detection)
# ---------------------------------------------------------------------------
def solve_admm_dnn(
    prob: dict[str, Any],
    objective: str = "feas",  # "feas", "min_E_edge", "max_Phi"
    max_iter: int = 1500,
    tol_primal: float = 1e-6,
    tol_dual: float = 1e-6,
    alpha_relax: float = 1.6,
    z_init: np.ndarray | None = None,
    w_m0: float = 1.0,
    w_m1: float = 1.0,
    w_w0: float = 1.0,
    w_w1: float = 0.05,
    w_y: float = 0.05,
    w_lin: float = 1.0,
    w_eq: float = 4.0,
    w_a1: float = 2.0,
    obj_scale: float = 0.0,
    rho_step: float = 1.0,
    adapt_rho: bool = True,
    log_every: int = 50,
    verbose: bool = True,
) -> dict[str, Any]:
    """Over-relaxed consensus ADMM solving:
        min  q^T z
        s.t. M^{(0)}_b(z) in S_+^{m_b},  M^{(1)}_b(z) in S_+^{m_b},
             W_0(z) in K_0  (R_+ with edge3=0),
             W_1(z) in R_+,
             y-field matrices in R_+  (optional),
             A_lin z <= b_lin,  A_eq z = b_eq,  A_1 z <= b_1  (optional).

    Tracks primal & dual residuals AND the Farkas certificate score:
        sep = <c, y_dual>,  stat = ||L^*(y_dual)||_inf / ||y_dual||_2.
    For infeasible conic programs (especially when objective='feas'), ADMM
    dual variables converge to the minimum-norm separating hyperplane (Boyd/O'Donoghue)!
    """
    t0 = time.perf_counter()
    n_vars = prob["n_vars"]
    n_p = prob["n_p"]
    lin = prob["data"]["lin"]

    if objective == "feas":
        q_obj = np.zeros(n_vars, dtype=float)
        obj_const = 0.0
        sign = 1.0
    elif objective == "min_E_edge":
        q_obj = lin["ee_c"].copy()
        obj_const = float(lin["ee_const"])
        sign = 1.0
    elif objective == "max_Phi":
        q_obj = -lin["phi_c"].copy()
        obj_const = float(lin["phi_const"])
        sign = -1.0
    else:
        raise ValueError(f"Unknown objective: {objective}")

    # Effective objective weight in scaled ADMM: q_eff = (obj_scale / rho_step) * q_obj
    # NOTE: For pure optimization (min_E_edge / max_Phi), auto-pick sensible obj_scale if 0
    if objective != "feas" and obj_scale == 0.0:
        q_norm = float(np.linalg.norm(q_obj))
        obj_scale = 1.0 / max(q_norm, 1e-12) * math.sqrt(float(np.median(prob["m_v"])))

    # Normalize penalty weights relative to global rho_step (keep ratios fixed for cached Cholesky!)
    z_solver = _build_z_solve(prob, w_m0, w_m1, w_w0, w_w1, w_y, w_lin, w_eq, w_a1)
    solve_z = z_solver["solve"]

    z = np.zeros(n_vars, dtype=float) if z_init is None else z_init.copy()

    # Initialize auxiliary projections (s_k) and scaled duals (u_k)
    # Convention: A_k z + c_k = s_k,  s_k in K_k,  scaled dual u_k (actual dual y_k = rho_step * w_k * u_k)
    # Wait: for optimality, L^T (rho_step * w * u) + q = 0!
    # Wait: let's store u_k in unscaled-for-projection form:
    #   z = argmin  (obj_scale / rho_step) q^T z + (1/2) sum_k w_k ||A_k z + c_k - s_k + u_k||^2
    #   s_k = proj_{K_k}( alpha*(A_k z + c_k) + (1-alpha)*s_k_prev + u_k )
    #   u_k = u_k + alpha*(A_k z + c_k) + (1-alpha)*s_k_prev - s_k
    # Check true dual variable:
    #   y_k = rho_step * w_k * u_k  in K_k^*  (wait: since s_k = proj_K(v), v - s_k in -K^*,
    #   so u_k = v - s_k in -K^*! Thus actual dual in K^* is y_k = -rho_step * w_k * u_k >= 0!)
    # Check stationarity: sum_k A_k^T (w_k * (A_k z + c_k - s_k + u_k)) + (obj_scale / rho_step) q = 0
    # At convergence (A_k z + c_k = s_k):
    #   sum_k A_k^T (w_k u_k) + (obj_scale / rho_step) q = 0  ==>  sum_k A_k^T (-y_k) + obj_scale * q = 0
    #   ==>  sum_k A_k^T y_k = obj_scale * q  ==>  <c_k, y_k> = <c_k, y_k> >= -<z, sum A_k^T y_k> = -obj_scale * q^T z!
    # WAIT: check sign of Farkas!
    # If feasible z exists with A_k z + c_k in K_k and y_k in K_k^*:
    #   0 <= sum_k <A_k z + c_k, y_k> = <z, sum_k A_k^T y_k> + sum_k <c_k, y_k>!
    # So if q=0 (feasibility) and sum_k A_k^T y_k = 0 and sum_k <c_k, y_k> < 0 => INFEASIBLE!
    # And for optimization, sum_k A_k^T y_k = obj_scale * q => q^T z >= -(1/obj_scale) sum_k <c_k, y_k>!!
    # Check! Exact match!

    s_m0 = [bs["A0"] @ z + bs["c0"] for bs in prob["blocks_s"]]
    u_m0 = [np.zeros_like(s) for s in s_m0]
    s_m1 = [bs["A1"] @ z + bs["c1"] for bs in prob["blocks_s"]]
    u_m1 = [np.zeros_like(s) for s in s_m1]

    use_w0 = prob["include_t_ge_0"] or prob["include_edge3_zero"]
    if use_w0:
        s_w0 = fwd_rfft_map(prob, z, None, 0.0)
        u_w0 = np.zeros_like(s_w0)
    use_w1 = prob["include_clq3"]
    if use_w1:
        s_w1 = fwd_rfft_map(prob, z, prob["H1_mult"], 0.0)
        u_w1 = np.zeros_like(s_w1)
    use_y = prob["include_y_dnn"] and len(prob["y_ops"]) > 0
    if use_y:
        y_names = list(prob["y_ops"].keys())
        s_y = {nm: fwd_rfft_map(prob, z, prob["y_ops"][nm]["M"], prob["y_ops"][nm]["c00"]) for nm in y_names}
        u_y = {nm: np.zeros_like(s_y[nm]) for nm in y_names}
    else:
        y_names = []

    use_lin = len(prob["b_lin_2pt_s"]) > 0
    if use_lin:
        s_lin = prob["b_lin_2pt_s"] - prob["A_lin_2pt_s"] @ z
        u_lin = np.zeros_like(s_lin)
    use_eq = len(prob["b_eq_s"]) > 0
    if use_eq:
        s_eq = np.zeros(len(prob["b_eq_s"]), dtype=float)
        u_eq = np.zeros_like(s_eq)
    use_a1 = prob["include_A1"] and len(prob["b1_s"]) > 0
    if use_a1:
        s_a1 = prob["b1_s"] - prob["A1_s"] @ z
        u_a1 = np.zeros_like(s_a1)

    edge3_mask = prob["edge3_mask"]
    blocks_s = prob["blocks_s"]
    sqrt_m_v = np.sqrt(np.maximum(prob["m_v"], 1.0))

    # Track constant terms c_k for exact Farkas separation computation: <c, y>
    # Note: for A_k z + c_k in K_k:
    #   - M0: c_k = bs["c0"] (with block weight deg)
    #   - M1: c_k = bs["c1"] (with block weight deg)
    #   - W0: c_k = sigma / N^2 * N = sigma / N? Check!
    #         W0(z) = N * irfftn(T_hat(z)) where T_hat[0,0] = sigma!
    #         So W0(0) = (sigma / N) * ones(N, N) identically!
    #   - W1: W1(0) = (inv_c - 2^d) * (sigma / N) * ones(N, N) = (1 - 2^d c) * ones(N, N) identically!
    #   - y_k: y_k(0) = (M[0,0] * sigma + c00) / N * ones(N, N) identically!
    #   - lin: A_k = -A_lin, c_k = b_lin!
    #   - eq:  A_k = -A_eq,  c_k = b_eq!
    #   - a1:  A_k = -A1,    c_k = b1!
    c_w0_val = prob["sigma"] / prob["N"]
    c_w1_val = 1.0 - (2.0 ** prob["d"]) * c_w0_val
    c_y_vals = {
        nm: float((prob["y_ops"][nm]["M"][0, 0].real * prob["sigma"] + prob["y_ops"][nm]["c00"]) / prob["N"])
        for nm in y_names
    }

    history = []
    status = "max_iter"
    best_z = z.copy()
    best_pres = float("inf")
    infeas_streak = 0
    cur_rho = float(rho_step)
    inv_alpha = 1.0 - alpha_relax

    # Precompute constant parts of z-update RHS
    rhs_const_base = -w_m1 * prob["g1_rhs_const"]
    if use_lin:
        rhs_const_base = rhs_const_base.copy()
        rhs_const_base[:n_p] += w_lin * (prob["A_lin_2pt_s"][:, :n_p].T @ prob["b_lin_2pt_s"])
    if use_eq:
        rhs_const_base = rhs_const_base.copy()
        rhs_const_base[:n_p] += w_eq * (prob["A_eq_s"][:, :n_p].T @ prob["b_eq_s"])
    if use_a1:
        rhs_const_base = rhs_const_base + w_a1 * (prob["A1_s"].T @ prob["b1_s"])

    # Also compute exact c_y0/c_w0 linear contributions? Those are 0 because <A_k, 1> = 0!
    # (Already verified c0_dot = 0 and c1_dot_t = 0; W0/W1 constant is DC entry only!)

    for it in range(1, max_iter + 1):
        # 1. z-update: rhs = -(obj_scale/cur_rho) q + sum_k w_k A_k^T (s_k - u_k - c_k)
        rhs = rhs_const_base.copy()
        if objective != "feas":
            rhs -= (obj_scale / cur_rho) * q_obj

        for bi, bs in enumerate(blocks_s):
            wd = w_m0 * bs["deg"]
            rhs += wd * (bs["A0T"] @ (s_m0[bi] - u_m0[bi]))
            wd1 = w_m1 * bs["deg"]
            rhs += wd1 * (bs["A1T"] @ (s_m1[bi] - u_m1[bi]))
        if use_w0:
            rhs += w_w0 * adj_rfft_map(prob, s_w0 - u_w0, None)
        if use_w1:
            rhs += w_w1 * adj_rfft_map(prob, s_w1 - u_w1, prob["H1_mult"])
        if use_y:
            for nm in y_names:
                rhs += w_y * adj_rfft_map(prob, s_y[nm] - u_y[nm], prob["y_ops"][nm]["M"])
        if use_lin:
            rhs[:n_p] -= w_lin * (prob["A_lin_2pt_s"][:, :n_p].T @ (s_lin - u_lin))
        if use_eq:
            rhs[:n_p] -= w_eq * (prob["A_eq_s"][:, :n_p].T @ (s_eq - u_eq))
        if use_a1:
            rhs -= w_a1 * (prob["A1_s"].T @ (s_a1 - u_a1))

        z = solve_z(rhs)

        # 2. s-update (cone projections with over-relaxation) & 3. u-update (dual ascent)
        p_res_sq = 0.0
        d_res_sq = 0.0
        min_ev0 = float("inf")
        min_ev1 = float("inf")
        # Track dual norm & Farkas separation for infeasibility detection
        sep_num = 0.0
        y_norm_sq = 0.0

        # M0 & M1 blocks
        for bi, bs in enumerate(blocks_s):
            wd0 = w_m0 * bs["deg"]
            ax0 = bs["A0"] @ z + bs["c0"]
            s0_old = s_m0[bi]
            v0 = alpha_relax * ax0 + inv_alpha * s0_old + u_m0[bi]
            s0_new, ev0 = proj_psd_svec(v0, bs["size"], bs["sr"], bs["sc"], bs["s_sc"], bs["inv_s_sc"])
            u0_new = v0 - s0_new
            r0 = ax0 - s0_new
            p_res_sq += wd0 * float(np.dot(r0, r0))
            ds0 = s0_new - s0_old
            d_res_sq += wd0 * float(np.dot(ds0, ds0))
            s_m0[bi] = s0_new
            u_m0[bi] = u0_new
            min_ev0 = min(min_ev0, ev0)
            y_norm_sq += (wd0 ** 2) * float(np.dot(u0_new, u0_new))
            sep_num += wd0 * float(np.dot(bs["c0"], -u0_new))

            wd1 = w_m1 * bs["deg"]
            ax1 = bs["A1"] @ z + bs["c1"]
            s1_old = s_m1[bi]
            v1 = alpha_relax * ax1 + inv_alpha * s1_old + u_m1[bi]
            s1_new, ev1 = proj_psd_svec(v1, bs["size"], bs["sr"], bs["sc"], bs["s_sc"], bs["inv_s_sc"])
            u1_new = v1 - s1_new
            r1 = ax1 - s1_new
            p_res_sq += wd1 * float(np.dot(r1, r1))
            ds1 = s1_new - s1_old
            d_res_sq += wd1 * float(np.dot(ds1, ds1))
            s_m1[bi] = s1_new
            u_m1[bi] = u1_new
            min_ev1 = min(min_ev1, ev1)
            y_norm_sq += (wd1 ** 2) * float(np.dot(u1_new, u1_new))
            sep_num += wd1 * float(np.dot(bs["c1"], -u1_new))

        # W0 (t_ge_0 + edge3=0)
        if use_w0:
            aw0 = fwd_rfft_map(prob, z, None, 0.0)
            vw0 = alpha_relax * aw0 + inv_alpha * s_w0 + u_w0
            if prob["include_t_ge_0"]:
                sw0_new = np.maximum(0.0, vw0)
            else:
                sw0_new = vw0.copy()
            if prob["include_edge3_zero"]:
                sw0_new[edge3_mask] = 0.0
            uw0_new = vw0 - sw0_new
            rw0 = aw0 - sw0_new
            p_res_sq += w_w0 * float(np.sum(rw0 * rw0))
            dsw0 = sw0_new - s_w0
            d_res_sq += w_w0 * float(np.sum(dsw0 * dsw0))
            s_w0 = sw0_new
            u_w0 = uw0_new
            y_norm_sq += (w_w0 ** 2) * float(np.sum(uw0_new * uw0_new))
            sep_num += w_w0 * c_w0_val * float(np.sum(-uw0_new))

        # W1 (clq3_pos)
        if use_w1:
            aw1 = fwd_rfft_map(prob, z, prob["H1_mult"], 0.0)
            vw1 = alpha_relax * aw1 + inv_alpha * s_w1 + u_w1
            sw1_new = np.maximum(0.0, vw1)
            uw1_new = vw1 - sw1_new
            rw1 = aw1 - sw1_new
            p_res_sq += w_w1 * float(np.sum(rw1 * rw1))
            dsw1 = sw1_new - s_w1
            d_res_sq += w_w1 * float(np.sum(dsw1 * dsw1))
            s_w1 = sw1_new
            u_w1 = uw1_new
            y_norm_sq += (w_w1 ** 2) * float(np.sum(uw1_new * uw1_new))
            sep_num += w_w1 * c_w1_val * float(np.sum(-uw1_new))

        # Optional y-field DNN
        if use_y:
            for nm in y_names:
                op = prob["y_ops"][nm]
                awy = fwd_rfft_map(prob, z, op["M"], op["c00"])
                vwy = alpha_relax * awy + inv_alpha * s_y[nm] + u_y[nm]
                swy_new = np.maximum(0.0, vwy)
                uwy_new = vwy - swy_new
                rwy = awy - swy_new
                p_res_sq += w_y * float(np.sum(rwy * rwy))
                dswy = swy_new - s_y[nm]
                d_res_sq += w_y * float(np.sum(dswy * dswy))
                s_y[nm] = swy_new
                u_y[nm] = uwy_new
                y_norm_sq += (w_y ** 2) * float(np.sum(uwy_new * uwy_new))
                sep_num += w_y * c_y_vals[nm] * float(np.sum(-uwy_new))

        # Linear 2-pt
        if use_lin:
            al = prob["b_lin_2pt_s"] - prob["A_lin_2pt_s"] @ z
            vl = alpha_relax * al + inv_alpha * s_lin + u_lin
            sl_new = np.maximum(0.0, vl)
            ul_new = vl - sl_new
            rl = al - sl_new
            p_res_sq += w_lin * float(np.dot(rl, rl))
            dsl = sl_new - s_lin
            d_res_sq += w_lin * float(np.dot(dsl, dsl))
            s_lin = sl_new
            u_lin = ul_new
            y_norm_sq += (w_lin ** 2) * float(np.dot(ul_new, ul_new))
            sep_num += w_lin * float(np.dot(prob["b_lin_2pt_s"], -ul_new))

        # Equality Phi=1, E_edge=0 (s_eq == 0 identically!)
        if use_eq:
            ae = prob["b_eq_s"] - prob["A_eq_s"] @ z
            ve = alpha_relax * ae + u_eq
            ue_new = ve  # proj onto {0} is 0
            p_res_sq += w_eq * float(np.dot(ae, ae))
            s_eq[:] = 0.0
            u_eq = ue_new
            y_norm_sq += (w_eq ** 2) * float(np.dot(ue_new, ue_new))
            sep_num += w_eq * float(np.dot(prob["b_eq_s"], -ue_new))

        # Optional 1D Axiom A1
        if use_a1:
            aa1 = prob["b1_s"] - prob["A1_s"] @ z
            va1 = alpha_relax * aa1 + inv_alpha * s_a1 + u_a1
            sa1_new = np.maximum(0.0, va1)
            ua1_new = va1 - sa1_new
            ra1 = aa1 - sa1_new
            p_res_sq += w_a1 * float(np.dot(ra1, ra1))
            dsa1 = sa1_new - s_a1
            d_res_sq += w_a1 * float(np.dot(dsa1, dsa1))
            s_a1 = sa1_new
            u_a1 = ua1_new
            y_norm_sq += (w_a1 ** 2) * float(np.dot(ua1_new, ua1_new))
            sep_num += w_a1 * float(np.dot(prob["b1_s"], -ua1_new))

        pres = math.sqrt(p_res_sq)
        dres = math.sqrt(d_res_sq)
        # Scale-normalized residuals for convergence check
        z_norm = max(1.0, float(np.linalg.norm(z * sqrt_m_v)))
        p_rel = pres / z_norm
        d_rel = dres / max(1.0, math.sqrt(y_norm_sq) / max(1.0, math.sqrt(w_m0)))

        if p_rel < best_pres:
            best_pres = p_rel
            best_z = z.copy()

        do_log = (it == 1 or it % log_every == 0 or it == max_iter)
        if p_rel <= tol_primal and d_rel <= tol_dual:
            status = "feasible" if objective == "feas" else "optimal"
            do_log = True

        # Check Farkas infeasibility every 25 iterations (cheap!) when objective == "feas"
        farkas_stat = None
        farkas_sep = None
        if do_log or (it % 25 == 0 and objective == "feas"):
            y_norm = max(1e-30, math.sqrt(y_norm_sq))
            farkas_sep = sep_num / y_norm
            # Compute dual stationarity residual L^*(y) / ||y|| only on log/check steps!
            if farkas_sep < -1e-4 or do_log:
                stat_vec = np.zeros(n_vars, dtype=float)
                for bi, bs in enumerate(blocks_s):
                    stat_vec += (w_m0 * bs["deg"]) * (bs["A0T"] @ (-u_m0[bi]))
                    stat_vec += (w_m1 * bs["deg"]) * (bs["A1T"] @ (-u_m1[bi]))
                if use_w0:
                    stat_vec += w_w0 * adj_rfft_map(prob, -u_w0, None)
                if use_w1:
                    stat_vec += w_w1 * adj_rfft_map(prob, -u_w1, prob["H1_mult"])
                if use_y:
                    for nm in y_names:
                        stat_vec += w_y * adj_rfft_map(prob, -u_y[nm], prob["y_ops"][nm]["M"])
                if use_lin:
                    stat_vec[:n_p] -= w_lin * (prob["A_lin_2pt_s"][:, :n_p].T @ (-u_lin))
                if use_eq:
                    stat_vec[:n_p] -= w_eq * (prob["A_eq_s"][:, :n_p].T @ (-u_eq))
                if use_a1:
                    stat_vec -= w_a1 * (prob["A1_s"].T @ (-u_a1))
                farkas_stat = float(np.linalg.norm(stat_vec) / y_norm)
                if objective == "feas" and farkas_sep < -1e-4 and farkas_stat < 1e-4:
                    infeas_streak += 1
                    if infeas_streak >= 2:
                        status = "infeasible_signal"
                        do_log = True
                else:
                    infeas_streak = 0

        if do_log:
            obj_val = sign * float(q_obj @ z) + obj_const
            phi_v = float(lin["phi_c"] @ z + lin["phi_const"])
            ee_v = float(lin["ee_c"] @ z + lin["ee_const"])
            rec = {
                "it": it,
                "t_s": round(time.perf_counter() - t0, 2),
                "p_rel": p_rel,
                "d_rel": d_rel,
                "pres": pres,
                "dres": dres,
                "obj": obj_val,
                "Phi": phi_v,
                "E_edge": ee_v,
                "farkas_sep": farkas_sep,
                "farkas_stat": farkas_stat,
                "rho_step": cur_rho,
            }
            history.append(rec)
            if verbose:
                fs = f"{farkas_sep:+.2e}" if farkas_sep is not None else "n/a"
                ft = f"{farkas_stat:.2e}" if farkas_stat is not None else "n/a"
                print(
                    f"  [it {it:4d} {rec['t_s']:6.1f}s] p_rel={p_rel:.2e} d_rel={d_rel:.2e} "
                    f"Phi={phi_v:.6f} E={ee_v:.6f} sep={fs} stat={ft} ({status})",
                    flush=True,
                )

        if status in ("feasible", "optimal", "infeasible_signal"):
            break

        # Adaptive global scalar rho_step (only affects objective scaling in optimization mode;
        # does NOT invalidate cached Cholesky factorization!)
        if adapt_rho and objective != "feas" and it % 50 == 0:
            if p_rel > 10.0 * d_rel:
                cur_rho = min(cur_rho * 1.5, 1e4)
            elif d_rel > 10.0 * p_rel:
                cur_rho = max(cur_rho / 1.5, 1e-4)

    # Full independent audit of final z (and best_z if not converged)
    z_out = z if status in ("feasible", "optimal") else best_z
    audit = eval_full_state(prob, z_out)

    # Package dual weights on W0 and W1 (physical space) if infeasibility was signaled
    dual_info = None
    if status == "infeasible_signal" or (farkas_sep is not None and farkas_sep < -1e-4):
        dual_info = {
            "farkas_sep": farkas_sep,
            "farkas_stat": farkas_stat,
            "w0_dual_max": float(np.max(-u_w0)) if use_w0 else 0.0,
            "w1_dual_max": float(np.max(-u_w1)) if use_w1 else 0.0,
            "w0_dual_nnz": int(np.sum((-u_w0) > 1e-6)) if use_w0 else 0,
            "w1_dual_nnz": int(np.sum((-u_w1) > 1e-6)) if use_w1 else 0,
        }

    out = {
        "status": status,
        "iterations": it,
        "solve_time_s": time.perf_counter() - t0,
        "objective": objective,
        "final_p_rel": history[-1]["p_rel"] if history else None,
        "final_d_rel": history[-1]["d_rel"] if history else None,
        "best_p_rel": best_pres,
        "audit": audit,
        "dual_info": dual_info,
        "history_tail": history[-6:],
        "z": z_out,
    }
    if status == "infeasible_signal":
        out["u_w0"] = -u_w0 if use_w0 else None
        out["u_w1"] = -u_w1 if use_w1 else None
        out["u_y"] = {nm: -u_y[nm] for nm in y_names} if use_y else None
        out["u_m0"] = [-u for u in u_m0]
        out["u_m1"] = [-u for u in u_m1]
        out["u_lin"] = -u_lin if use_lin else None
        out["u_eq"] = -u_eq if use_eq else None
        out["u_a1"] = -u_a1 if use_a1 else None
    return out


# ---------------------------------------------------------------------------
# 5. Rigorous Active-Set CLARABEL Farkas Certificate Extractor & Verifier
# ---------------------------------------------------------------------------
def make_bd_canonicalizer(q: int, d: int):
    perms = list(itertools.permutations(range(d)))
    signs = list(itertools.product((1, -1), repeat=d))
    bd_elems = [(p, s) for p in perms for s in signs]
    pows = [q ** (d - 1 - j) for j in range(d)]

    def canon_pair(u: tuple[int, ...], v: tuple[int, ...], flip_y_u: bool, flip_y_v: bool) -> tuple[int, int]:
        best = None
        for p, s in bd_elems:
            gu = 0
            gv = 0
            for j in range(d):
                uj = u[p[j]]
                vj = v[p[j]]
                if s[j] == -1:
                    uj = ((1 - uj) if flip_y_u else (-uj)) % q
                    vj = ((1 - vj) if flip_y_v else (-vj)) % q
                gu += uj * pows[j]
                gv += vj * pows[j]
            cand = (gu, gv)
            if best is None or cand < best:
                best = cand
        assert best is not None
        return best

    def k_bd(u, v):
        return canon_pair(u, v, False, False)

    def k_swap_uv(u, v):
        a = k_bd(u, v)
        b = k_bd(v, u)
        return a if a <= b else b

    def k_s3(u, v):
        w = tuple((v[j] - u[j]) % q for j in range(d))
        nu = tuple((-u[j]) % q for j in range(d))
        nv = tuple((-v[j]) % q for j in range(d))
        nw = tuple((u[j] - v[j]) % q for j in range(d))
        return min(k_swap_uv(u, v), k_swap_uv(nu, w), k_swap_uv(nv, nw))

    def k_bd_yy(u, v):
        return canon_pair(u, v, True, True)

    def k_swap_yy(u, v):
        a = k_bd_yy(u, v)
        b = k_bd_yy(v, u)
        return a if a <= b else b

    def k_bd_xy(v, w):
        return canon_pair(v, w, False, True)

    return k_bd, k_swap_uv, k_s3, k_bd_yy, k_swap_yy, k_bd_xy


def rescale_terwilliger_data(data_ref: dict[str, Any], new_rho: float) -> dict[str, Any]:
    """EXACT O(nnz) rescaling of a built Terwilliger SDP data dict to `new_rho`
    without rebuilding Schur-Weyl blocks (saves ~60s per rho at d=4!)."""
    q = data_ref["q"]
    d = data_ref["d"]
    N = data_ref["N"]
    sigma_ref = data_ref["sigma"]
    sigma_new = float(new_rho ** d)
    s_ratio = sigma_new / sigma_ref
    inv_sr = 1.0 / s_ratio
    c_new = sigma_new / N
    info = data_ref["info"]
    half = info["half"]
    orb2_id = info["orb2_id"]

    new_blocks = []
    for bd in data_ref["blocks"]:
        A0 = bd["A_m0"]
        c0 = bd["c_m0"] * s_ratio
        Ax_ref = bd["A_x"]
        cx = bd["cx_vec"]
        Ax_new = Ax_ref * inv_sr
        # c_ly_ref = cx - c_m1_ref  =>  c_m1_new = cx - s_ratio * (cx - c_m1_ref)
        c_m1_new = cx - s_ratio * (cx - bd["c_m1"])
        # A_ly_ref = Ax_ref - A_m1_ref  =>  A_m1_new = Ax_new - (Ax_ref - A_m1_ref)
        A_m1_new = (bd["A_m1"] + (inv_sr - 1.0) * Ax_ref).tocsc()
        nb = dict(bd)
        nb["A_m0"] = A0
        nb["c_m0"] = c0
        nb["A_x"] = Ax_new
        nb["cx_vec"] = cx
        nb["A_m1"] = A_m1_new
        nb["c_m1"] = c_m1_new
        new_blocks.append(nb)

    dummy = {
        "q": q,
        "d": d,
        "N": N,
        "rho": float(new_rho),
        "sigma": sigma_new,
        "c": c_new,
        "theta": data_ref["theta"],
        "eff_only": data_ref["eff_only"],
        "info": info,
        "p_var_idx": data_ref["p_var_idx"],
        "n_p_vars": data_ref["n_p_vars"],
        "n_vars": data_ref["n_vars"],
        "orb2_of": lambda xi: orb2_id[tuple(sorted(x if x <= half else q - x for x in xi))],
    }
    lin_new = ts._build_objectives_and_linear_constraints(dummy)
    out = dict(data_ref)
    out["rho"] = float(new_rho)
    out["sigma"] = sigma_new
    out["c"] = c_new
    out["blocks"] = new_blocks
    out["lin"] = lin_new
    return out


def extract_and_verify_farkas_clarabel(
    prob: dict[str, Any],
    admm_res: dict[str, Any],
    top_k_t: int = 200,
    top_k_clq: int = 200,
    top_k_y: int = 100,
    verbose: bool = True,
) -> dict[str, Any]:
    """Given an ADMM infeasibility signal, extract the top physical-space orbits
    carrying positive dual weight (-u_w0, -u_w1, -u_y), build exact sparse cut
    rows in z-space, and ask CLARABEL to produce a machine-precision primal
    infeasibility (dual Farkas) certificate!

    Then INDEPENDENTLY verifies the certificate (eigvalsh on EVERY block,
    entrywise nonnegativity on EVERY dual scalar, stationarity ||A^T y||_inf,
    and strict separation b^T y < 0)!
    """
    t0 = time.perf_counter()
    data = prob["data"]
    q, d, N, sigma = prob["q"], prob["d"], prob["N"], prob["sigma"]
    n_vars = prob["n_vars"]
    edge_mask = prob["edge3_mask"]

    A_eq_list: list[np.ndarray] = []
    b_eq_list: list[float] = []
    eq_tag_list: list[str] = []
    A_cut_list: list[np.ndarray] = []
    b_cut_list: list[float] = []
    tag_list: list[str] = []

    # In CLARABEL standard form A x + s = b:
    #   ZeroConeT (equality):  a_r @ z + c_r = 0  ==>  -a_r @ z + s = c_r, s == 0
    #   NonnegativeConeT:      a_r @ z + c_r >= 0 ==>  -a_r @ z + s = c_r, s >= 0
    def add_ge0_row(a_r: np.ndarray, c_r: float, tag: str):
        A_cut_list.append(-a_r)
        b_cut_list.append(float(c_r))
        tag_list.append(tag)

    def add_eq0_row(a_r: np.ndarray, c_r: float, tag: str):
        A_eq_list.append(-a_r)
        b_eq_list.append(float(c_r))
        eq_tag_list.append(tag)

    # Always include Phi=1, E_edge=0 if fix_phi1_ee0
    if prob["fix_phi1_ee0"]:
        for i in range(len(prob["b_eq_raw"])):
            # A_eq_raw @ z = b_eq_raw  ==>  A_eq_raw @ z - b_eq_raw = 0
            add_eq0_row(prob["A_eq_raw"][i], -float(prob["b_eq_raw"][i]), f"eq_{i}")

    # Always include A1 if enabled
    if prob["include_A1"] and len(prob["b1_s"]) > 0:
        for i in range(len(prob["b1_s"])):
            # A1_s @ z <= b1_s  ==>  -A1_s @ z + b1_s >= 0
            add_ge0_row(-prob["A1_s"][i], float(prob["b1_s"][i]), prob["a1_tags"][i])

    # Build lightweight B_d canonicalizers for deduplicating physical orbits
    k_bd, k_swap_uv, k_s3, k_bd_yy, k_swap_yy, k_bd_xy = make_bd_canonicalizer(q, d)
    V = data["info"]["V"]

    def harvest_matrix_cuts(
        name: str,
        dual_mat: np.ndarray | None,
        M_mult: np.ndarray | None,
        c00_const: float,
        key_fn,
        cap: int,
        skip_mask: np.ndarray | None = None,
        allow_eq_mask: np.ndarray | None = None,
    ) -> int:
        if dual_mat is None or cap <= 0:
            return 0
        seen: set[Any] = set()
        added = 0
        # For inequality >= 0, dual weight > 0 identifies binding violated entries.
        # For equality (edge3=0), |dual_mat| > 0 identifies binding forbidden entries!
        score = np.abs(dual_mat) if allow_eq_mask is not None else dual_mat
        if skip_mask is not None:
            score = np.where(skip_mask, -1.0, score)
        flat_idx = np.argsort(score.ravel())[::-1]
        c_val = (sigma / N) if M_mult is None else float(
            (M_mult[0, 0].real * sigma + c00_const) / N
        )
        for fi in flat_idx:
            sc_v = float(score.ravel()[fi])
            if sc_v <= 1e-8:
                break
            r_i, c_i = divmod(int(fi), N)
            key = key_fn(V[r_i], V[c_i])
            if key in seen:
                continue
            seen.add(key)
            # Fast exact row via single-entry adjoint (WAIT: exact FFT of 1-hot takes 100ms at d=4;
            # instead compute row analytically in 0.1 ms using cos/sin dot product? Wait —
            # even better: use exact vectorized sum over the orbit or direct phase dot product!)
            E = np.zeros((N, N), dtype=float)
            E[r_i, c_i] = 1.0
            a_r = adj_rfft_map(prob, E, M_mult)
            if allow_eq_mask is not None and allow_eq_mask[r_i, c_i]:
                add_eq0_row(a_r, c_val, f"{name}_eq")
            else:
                add_ge0_row(a_r, c_val, name)
            added += 1
            if added >= cap:
                break
        return added

    # For speed at d=4, harvest W0 using exact fast cosine row builder instead of calling FFT per row!
    def harvest_w0_fast(dual_mat: np.ndarray | None, cap: int, only_eq: bool) -> int:
        if dual_mat is None or cap <= 0:
            return 0
        seen: set[Any] = set()
        V_arr = np.asarray(V, dtype=np.int32)
        N_half = prob["N_half"]
        half_last = prob["half_last"]
        xi2_h = V_arr[V_arr[:, -1] < half_last]  # (N_half, d)
        mult_m = prob["mult_mat"]
        v_rem = prob["v_remap_half"]
        c_w0 = sigma / N
        if only_eq:
            score = np.where(edge_mask, np.abs(dual_mat), -1.0)
            name = "edge3_eq"
        else:
            score = np.where(~edge_mask, dual_mat, -1.0)
            name = "t_ge_0"
        # Pick top candidates by score (pre-slice top 50000 for speed)
        flat = score.ravel()
        top_n = min(len(flat), max(cap * 300, 10000))
        cand_idx = np.argpartition(flat, -top_n)[-top_n:]
        cand_idx = cand_idx[np.argsort(flat[cand_idx])[::-1]]
        added = 0
        for fi in cand_idx:
            if flat[fi] <= 1e-8:
                break
            r_i, c_i = divmod(int(fi), N)
            key = k_s3(V[r_i], V[c_i])
            if key in seen:
                continue
            seen.add(key)
            # Exact adjoint of e_{r_i, c_i}: (1/N) * mult * cos(2pi (xi1.u + xi2.v)/q)
            ph1 = (V_arr @ V_arr[r_i]) % q  # (N,)
            ph2 = (xi2_h @ V_arr[c_i]) % q  # (N_half,)
            cos_tab = np.cos(2.0 * math.pi * np.arange(q) / q)
            w = (mult_m * cos_tab[(ph1[:, None] + ph2[None, :]) % q]).ravel() / N
            a_r = np.bincount(v_rem, weights=w, minlength=n_vars + 2)[:n_vars]
            if only_eq:
                add_eq0_row(a_r, c_w0, name)
            else:
                add_ge0_row(a_r, c_w0, name)
            added += 1
            if added >= cap:
                break
        return added

    def harvest_mult_fast(name: str, dual_mat: np.ndarray | None, M_mult: np.ndarray, c00: float, key_fn, cap: int) -> int:
        if dual_mat is None or cap <= 0:
            return 0
        seen: set[Any] = set()
        V_arr = np.asarray(V, dtype=np.int32)
        half_last = prob["half_last"]
        xi2_h = V_arr[V_arr[:, -1] < half_last]
        mult_m = prob["mult_mat"]
        v_rem = prob["v_remap_half"]
        c_val = float((M_mult[0, 0].real * sigma + c00) / N)
        cos_tab = np.cos(2.0 * math.pi * np.arange(q) / q)
        sin_tab = -np.sin(2.0 * math.pi * np.arange(q) / q)  # H = rfft(e_{u,v}) = exp(-2pi i (xi1.u+xi2.v)/q)/N
        flat = dual_mat.ravel()
        top_n = min(len(flat), max(cap * 300, 10000))
        cand_idx = np.argpartition(flat, -top_n)[-top_n:]
        cand_idx = cand_idx[np.argsort(flat[cand_idx])[::-1]]
        Mr, Mi = M_mult.real, M_mult.imag
        added = 0
        for fi in cand_idx:
            if flat[fi] <= 1e-8:
                break
            r_i, c_i = divmod(int(fi), N)
            key = key_fn(V[r_i], V[c_i])
            if key in seen:
                continue
            seen.add(key)
            ph = (V_arr @ V_arr[r_i])[:, None] + (xi2_h @ V_arr[c_i])[None, :]
            ph %= q
            hr = cos_tab[ph]
            hi = sin_tab[ph]
            w = (mult_m * (Mr * hr + Mi * hi)).ravel() / N
            a_r = np.bincount(v_rem, weights=w, minlength=n_vars + 2)[:n_vars]
            add_ge0_row(a_r, c_val, name)
            added += 1
            if added >= cap:
                break
        return added

    n_edge3 = harvest_w0_fast(admm_res.get("u_w0"), cap=min(top_k_t, 50), only_eq=True) if prob["include_edge3_zero"] else 0
    n_t = harvest_w0_fast(admm_res.get("u_w0"), cap=top_k_t, only_eq=False) if prob["include_t_ge_0"] else 0
    n_clq = harvest_mult_fast("clq3_pos", admm_res.get("u_w1"), prob["H1_mult"], 0.0, k_bd_xy, top_k_clq) if prob["include_clq3"] else 0
    n_y_added = {}
    if prob["include_y_dnn"] and admm_res.get("u_y") is not None:
        key_map = {
            "x0_y1my": k_bd_yy,
            "x0_1my1my": k_swap_yy,
            "1my_y0": k_swap_uv,
            "1my_1my0": k_s3,
        }
        for nm, um in admm_res["u_y"].items():
            op = prob["y_ops"][nm]
            n_y_added[nm] = harvest_mult_fast(nm, um, op["M"], op["c00"], key_map[nm], top_k_y)

    if verbose:
        print(
            f"  [Farkas] Harvested active cuts: eq={len(b_eq_list)} (edge3={n_edge3}), t_ge_0={n_t}, clq3={n_clq}, y={n_y_added}, ineq={len(b_cut_list)}",
            flush=True,
        )

    # Assemble CLARABEL feasibility SDP with ZeroConeT equalities + NonnegativeConeT + PSD + Ruiz-10 scaling
    A_parts = []
    b_parts = []
    cones = []
    m_eq = len(b_eq_list)
    if m_eq > 0:
        A_parts.append(sparse.csc_matrix(np.asarray(A_eq_list, dtype=float)))
        b_parts.append(np.asarray(b_eq_list, dtype=float))
        cones.append(clarabel.ZeroConeT(m_eq))

    A_ub_parts = [sparse.csc_matrix(prob["A_lin_2pt_raw"])]
    b_ub_parts = [prob["b_lin_2pt_raw"].astype(float)]
    if A_cut_list:
        A_ub_parts.append(sparse.csc_matrix(np.asarray(A_cut_list, dtype=float)))
        b_ub_parts.append(np.asarray(b_cut_list, dtype=float))
    A_ub_sp = sparse.vstack(A_ub_parts, format="csc")
    b_ub = np.concatenate(b_ub_parts)
    m_ineq = len(b_ub)
    A_parts.append(A_ub_sp)
    b_parts.append(b_ub)
    cones.append(clarabel.NonnegativeConeT(m_ineq))
    m_lin = m_eq + m_ineq

    block_slices: list[tuple[str, int, int, int]] = []
    offset = m_lin
    for bd in data["blocks"]:
        ns = bd["n_svec"]
        A_parts.append((-bd["A_m0"]).tocsc())
        b_parts.append(bd["c_m0"].astype(float))
        cones.append(clarabel.PSDTriangleConeT(bd["size"]))
        block_slices.append(("m0", bd["size"], offset, offset + ns))
        offset += ns
        A_parts.append((-bd["A_m1"]).tocsc())
        b_parts.append(bd["c_m1"].astype(float))
        cones.append(clarabel.PSDTriangleConeT(bd["size"]))
        block_slices.append(("m1", bd["size"], offset, offset + ns))
        offset += ns

    A_full = sparse.vstack(A_parts, format="csc")
    b_full = np.concatenate(b_parts)
    q_zero = np.zeros(n_vars, dtype=float)
    q_s, A_s, b_s, Dx, Dr_lin, D_blks, _ = aa.compute_symmetric_ruiz_congruence(
        q_zero, A_full, b_full, m_lin, block_slices, n_iters=10
    )
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = 1e-9
    settings.tol_gap_rel = 1e-9
    settings.tol_feas = 1e-9
    settings.max_iter = 200
    P_zero = sparse.csc_matrix((n_vars, n_vars))
    sol = clarabel.DefaultSolver(P_zero, q_s, A_s, b_s, cones, settings).solve()
    raw_status = str(sol.status)

    result: dict[str, Any] = {
        "clarabel_status": raw_status,
        "n_eq_cuts": m_eq,
        "n_ineq_cuts": len(b_cut_list),
        "n_active_cuts": m_eq + len(b_cut_list),
        "cut_counts": {"edge3": n_edge3, "t_ge_0": n_t, "clq3": n_clq, "y": n_y_added},
        "solve_time_s": time.perf_counter() - t0,
    }
    if "PrimalInfeasible" in raw_status:
        # Unscale Farkas dual certificate y_t back to ORIGINAL coordinates!
        y_t = np.asarray(sol.z, dtype=float)
        Dr_full = np.ones(A_full.shape[0], dtype=float)
        Dr_full[:m_lin] = Dr_lin
        for bi, (_kind, m_b, i0, i1) in enumerate(block_slices):
            sr, sc, _ = w18_run.svec_col_major_indices(m_b)
            db = D_blks[bi]
            Dr_full[i0:i1] = db[sr] * db[sc]
        y = Dr_full * y_t
        # Normalize so b^T y = -1.0 (exact proof: for any feasible z, 0 <= y^T(b - A z) = b^T y - (A^T y)^T z = -1!)
        by = float(b_full @ y)
        scale = -1.0 / by if by < 0 else 1.0
        y = y * scale
        by = float(b_full @ y)
        aty_inf = float(np.max(np.abs(A_full.T @ y)))
        # ZeroConeT duals are FREE in sign; NonnegativeConeT duals must be >= 0!
        min_y_ineq = float(np.min(y[m_eq:m_lin]))
        min_y_psd = float("inf")
        for _kind, m_b, i0, i1 in block_slices:
            Zd = w18_run.smat_from_svec_col(y[i0:i1], m_b)
            min_y_psd = min(min_y_psd, float(np.linalg.eigvalsh(Zd)[0]))
        certified = (by < -0.99 and aty_inf < 1e-7 and min_y_ineq >= -1e-9 and min_y_psd >= -1e-9)
        result["farkas_certified"] = bool(certified)
        result["b_dot_y"] = by
        result["AT_y_inf"] = aty_inf
        result["min_y_ineq"] = min_y_ineq
        result["min_y_psd_eig"] = min_y_psd
        by_tag: dict[str, float] = defaultdict(float)
        for yc, tg in zip(y[:m_eq], eq_tag_list):
            if abs(yc) > 1e-9:
                by_tag[tg] += abs(float(yc))
        y_cuts = y[m_eq + len(prob["b_lin_2pt_raw"]):m_lin]
        for yc, tg in zip(y_cuts, tag_list):
            if yc > 1e-9:
                by_tag[tg] += float(yc)
        result["dual_weight_by_cut_type"] = {k: round(v, 6) for k, v in sorted(by_tag.items(), key=lambda kv: -kv[1])}
        if verbose:
            print(
                f"  [Farkas CERTIFIED={certified}] b^T y={by:.6f} ||A^T y||_inf={aty_inf:.2e} "
                f"min_y_ineq={min_y_ineq:.2e} min_y_psd={min_y_psd:.2e} | weights={result['dual_weight_by_cut_type']}",
                flush=True,
            )
    return result


# ---------------------------------------------------------------------------
# 6. Helper: Verify Real Witnesses Directly Against Every Physical Constraint
# ---------------------------------------------------------------------------
def verify_witness_in_problem(label: str, pts: list[tuple[int, ...]], q: int, d: int) -> dict[str, Any]:
    verify_code_independent(pts, q, d)
    M = len(pts)
    rho = M ** (1.0 / d)
    data = w18_run.build_fast_terwilliger_data(q, d, rho, eff_only=False, use_clique_localizer=True)
    vg, phv = aa.build_fourier_triple_vid_map(data)
    z = aa.code_to_bd_fourier_vector(pts, data)
    prob = build_admm_problem(
        q, d, rho,
        eff_only=False,
        include_t_ge_0=True,
        include_edge3_zero=True,
        include_clq3=True,
        include_y_dnn=True,
        include_A1=(q == 7),
        fix_phi1_ee0=True,
        data=data, vg=vg, phv=phv,
    )
    adj_errs = verify_all_adjoints(prob)
    aud = eval_full_state(prob, z)
    # Check ALL inequalities >= -1e-11
    checks = {
        "min_lin_slack": aud["min_lin_slack"],
        "min_m0_eig": aud["min_m0_eig"],
        "min_m1_eig": aud["min_m1_eig"],
        "min_t_ge_0": aud["min_t_ge_0"],
        "min_clq3_pos": aud["min_clq3_pos"],
        "min_t_le_p": aud["min_t_le_p"],
        "min_rlt_11x": aud["min_rlt_11x"],
        "min_x0_y1my": aud["min_x0_y1my"],
        "min_x0_1my1my": aud["min_x0_1my1my"],
        "min_y3_100": aud["min_y3_100"],
        "min_y3_111": aud["min_y3_111"],
        "min_a1_slack": aud["min_a1_slack"],
    }
    worst = min(checks.values())
    assert worst >= -1e-11, f"{label} failed soundness: worst={worst}, checks={checks}"
    assert aud["max_abs_edge3"] <= 1e-11, f"{label} edge3 nonzero: {aud['max_abs_edge3']}"
    assert aud["max_eq_viol"] <= 1e-11, f"{label} eq viol: {aud['max_eq_viol']}"
    print(
        f"  [WITNESS OK] {label:16s} (q={q},d={d},M={M},rho={rho:.6f}): "
        f"worst_slack={worst:+.2e} edge3={aud['max_abs_edge3']:.2e} max_adj_err={max(adj_errs.values()):.2e}",
        flush=True,
    )
    return {"label": label, "q": q, "d": d, "M": M, "rho": rho, "max_adj_err": max(adj_errs.values()), "worst_slack": worst, "audit": aud}


def strip_admm(r: dict[str, Any]) -> dict[str, Any]:
    drop = {"z", "u_w0", "u_w1", "u_y", "u_m0", "u_m1", "u_lin", "u_eq", "u_a1"}
    return {k: v for k, v in r.items() if k not in drop}


# ---------------------------------------------------------------------------
# 7. Phases: calibrate | p4_base | p4_sweep | all
# ---------------------------------------------------------------------------
def run_calibrations() -> dict[str, Any]:
    print("\n=== PHASE 1: MANDATORY CALIBRATIONS & ADJOINT VERIFICATIONS ===", flush=True)
    out: dict[str, Any] = {}

    # 1A. Real witness verification (zero violations of EVERY constraint!)
    wits = {}
    c5_2_pts = [(t, (2 * t) % 5) for t in range(5)]
    wits["C5_2_M5"] = verify_witness_in_problem("C5_2_M5", c5_2_pts, 5, 2)
    wits["C5_4_kf_M25"] = verify_witness_in_problem("C5_4_kf_M25", cs.c5_nonlinear_keyed_flat_4d(), 5, 4)
    wits["C7_3_M33"] = verify_witness_in_problem("C7_3_M33", load_code_file(SEED_D3_M33), 7, 3)
    wits["C7_4_M108"] = verify_witness_in_problem("C7_4_M108", load_code_file(SEED_D4_M108), 7, 4)
    out["witness_checks"] = wits

    # 1B. ADMM feasibility calibration on C5^2(sqrt(5)), C5^4_kf(sqrt(5)), C7^4(108^{1/4})
    admm_cal = {}
    for lbl, q, d, rho, eff in (
        ("C5_2_sqrt5", 5, 2, math.sqrt(5.0), True),
        ("C5_2_2p30_infeas", 5, 2, 2.30, False),
    ):
        print(f"\n  -- ADMM calibration: {lbl} --", flush=True)
        prob = build_admm_problem(
            q, d, rho, eff_only=eff,
            include_t_ge_0=True, include_edge3_zero=True, include_clq3=True,
            include_y_dnn=True, include_A1=False, fix_phi1_ee0=True,
        )
        verify_all_adjoints(prob)
        r = solve_admm_dnn(prob, objective="feas", max_iter=1500, tol_primal=1e-6, tol_dual=1e-6, log_every=200)
        entry = strip_admm(r)
        if r["status"] == "infeasible_signal":
            entry["farkas"] = extract_and_verify_farkas_clarabel(prob, r)
        admm_cal[lbl] = entry

    # 1C. Cross-check ADMM vs CLARABEL on C_7^2(3.30) and C_7^3(3.30) (base min_E_edge + A1 feas!)
    print("\n  -- Cross-check: C_7^2(3.30) base min_E_edge (ADMM vs CLARABEL) --", flush=True)
    prob_d2 = build_admm_problem(
        7, 2, 3.30, eff_only=False,
        include_t_ge_0=False, include_edge3_zero=False, include_clq3=False,
        include_y_dnn=False, include_A1=False, fix_phi1_ee0=False,
    )
    cl_d2 = aa.solve_clarabel_ruiz(prob_d2["data"], "min_E_edge", ruiz_iters=10, tol=1e-9)
    ad_d2 = solve_admm_dnn(prob_d2, objective="min_E_edge", max_iter=2000, tol_primal=1e-6, tol_dual=1e-6, log_every=400)
    print(f"    C7^2(3.30) min_E: CLARABEL={cl_d2['E_edge']:.8f} | ADMM={ad_d2['audit']['E_edge']:.8f} | diff={abs(cl_d2['E_edge']-ad_d2['audit']['E_edge']):.2e}", flush=True)
    admm_cal["C7_2_330_base_minE"] = {"clarabel_E": cl_d2["E_edge"], "admm": strip_admm(ad_d2)}

    print("\n  -- Cross-check: C_7^2(3.30) + full DNN (feas Phi=1, E=0) --", flush=True)
    prob_d2_dnn = build_admm_problem(
        7, 2, 3.30, eff_only=False,
        include_t_ge_0=True, include_edge3_zero=True, include_clq3=True,
        include_y_dnn=True, include_A1=True, fix_phi1_ee0=True,
    )
    ad_d2_dnn = solve_admm_dnn(prob_d2_dnn, objective="feas", max_iter=1500, tol_primal=1e-6, tol_dual=1e-6, log_every=200)
    e_d2_dnn = strip_admm(ad_d2_dnn)
    if ad_d2_dnn["status"] == "infeasible_signal":
        e_d2_dnn["farkas"] = extract_and_verify_farkas_clarabel(prob_d2_dnn, ad_d2_dnn)
    admm_cal["C7_2_330_fullDNN_feas"] = e_d2_dnn

    print("\n  -- Cross-check: C_7^3(3.30) base min_E_edge (ADMM vs CLARABEL) --", flush=True)
    prob_d3 = build_admm_problem(
        7, 3, 3.30, eff_only=False,
        include_t_ge_0=False, include_edge3_zero=False, include_clq3=False,
        include_y_dnn=False, include_A1=False, fix_phi1_ee0=False,
    )
    cl_d3 = aa.solve_clarabel_ruiz(prob_d3["data"], "min_E_edge", ruiz_iters=10, tol=1e-9)
    ad_d3 = solve_admm_dnn(prob_d3, objective="min_E_edge", max_iter=2000, tol_primal=1e-5, tol_dual=1e-5, log_every=400)
    print(f"    C7^3(3.30) min_E: CLARABEL={cl_d3['E_edge']:.8f} | ADMM={ad_d3['audit']['E_edge']:.8f} | diff={abs(cl_d3['E_edge']-ad_d3['audit']['E_edge']):.2e}", flush=True)
    admm_cal["C7_3_330_base_minE"] = {"clarabel_E": cl_d3["E_edge"], "admm": strip_admm(ad_d3)}

    print("\n  -- Cross-check: C_7^3(3.30) + A1 (feas Phi=1, E=0 — known INFEASIBLE in chunk2!) --", flush=True)
    prob_d3_a1 = build_admm_problem(
        7, 3, 3.30, eff_only=False,
        include_t_ge_0=False, include_edge3_zero=False, include_clq3=False,
        include_y_dnn=False, include_A1=True, fix_phi1_ee0=True,
    )
    ad_d3_a1 = solve_admm_dnn(prob_d3_a1, objective="feas", max_iter=1500, tol_primal=1e-6, tol_dual=1e-6, log_every=200)
    e_d3_a1 = strip_admm(ad_d3_a1)
    if ad_d3_a1["status"] == "infeasible_signal":
        e_d3_a1["farkas"] = extract_and_verify_farkas_clarabel(prob_d3_a1, ad_d3_a1)
    admm_cal["C7_3_330_A1_feas"] = e_d3_a1

    print("\n  -- Cross-check: C_7^3(3.30) + full DNN (no A1, vs chunk2 0.116782) --", flush=True)
    prob_d3_dnn = build_admm_problem(
        7, 3, 3.30, eff_only=False,
        include_t_ge_0=True, include_edge3_zero=True, include_clq3=True,
        include_y_dnn=False, include_A1=False, fix_phi1_ee0=True,
    )
    ad_d3_dnn = solve_admm_dnn(prob_d3_dnn, objective="feas", max_iter=1500, tol_primal=1e-6, tol_dual=1e-6, log_every=200)
    e_d3_dnn = strip_admm(ad_d3_dnn)
    if ad_d3_dnn["status"] == "infeasible_signal":
        e_d3_dnn["farkas"] = extract_and_verify_farkas_clarabel(prob_d3_dnn, ad_d3_dnn)
    admm_cal["C7_3_330_DNN_noA1_feas"] = e_d3_dnn

    out["admm_calibrations"] = admm_cal
    return out


def run_p4_330_suite(d4_ref: dict[str, Any] | None = None, vg: np.ndarray | None = None, phv: np.ndarray | None = None) -> tuple[dict[str, Any], dict[str, Any], np.ndarray, np.ndarray]:
    print("\n=== PHASE 2: P_4(3.30) FULL PHYSICAL-SPACE DNN ADMM SUITE ===", flush=True)
    if d4_ref is None:
        t_b = time.perf_counter()
        d4_ref = w18_run.build_fast_terwilliger_data(7, 4, 3.30, eff_only=False, use_clique_localizer=True, verbose=True)
        vg, phv = aa.build_fourier_triple_vid_map(d4_ref)
        print(f"  Built P_4(3.30) reference in {time.perf_counter()-t_b:.1f}s (vars={d4_ref['n_vars']})", flush=True)

    # First verify exact rescaling helper at d=2!
    d2_a = w18_run.build_fast_terwilliger_data(7, 2, 3.30, eff_only=False, use_clique_localizer=True)
    d2_b = rescale_terwilliger_data(d2_a, 3.25)
    d2_c = w18_run.build_fast_terwilliger_data(7, 2, 3.25, eff_only=False, use_clique_localizer=True)
    for bi in range(len(d2_b["blocks"])):
        e_a1 = np.max(np.abs((d2_b["blocks"][bi]["A_m1"] - d2_c["blocks"][bi]["A_m1"]).data)) if (d2_b["blocks"][bi]["A_m1"] - d2_c["blocks"][bi]["A_m1"]).nnz else 0.0
        e_c1 = np.max(np.abs(d2_b["blocks"][bi]["c_m1"] - d2_c["blocks"][bi]["c_m1"]))
        e_c0 = np.max(np.abs(d2_b["blocks"][bi]["c_m0"] - d2_c["blocks"][bi]["c_m0"]))
        assert max(e_a1, e_c1, e_c0) < 1e-12, f"Rescale mismatch: {e_a1}, {e_c1}, {e_c0}"
    assert np.max(np.abs(d2_b["lin"]["b_ub_2pt"] - d2_c["lin"]["b_ub_2pt"])) < 1e-12
    print("  [OK] rescale_terwilliger_data verified to < 1e-12 on C_7^2 (3.30 -> 3.25)!", flush=True)

    configs = [
        ("P4_330_tge0_only",   dict(include_t_ge_0=True,  include_edge3_zero=False, include_clq3=False, include_y_dnn=False, include_A1=False, fix_phi1_ee0=True), 1200),
        ("P4_330_tge0_edge3",  dict(include_t_ge_0=True,  include_edge3_zero=True,  include_clq3=False, include_y_dnn=False, include_A1=False, fix_phi1_ee0=True), 1200),
        ("P4_330_Lx_DNN",      dict(include_t_ge_0=True,  include_edge3_zero=True,  include_clq3=True,  include_y_dnn=False, include_A1=False, fix_phi1_ee0=True), 1200),
        ("P4_330_Lx_DNN_A1",   dict(include_t_ge_0=True,  include_edge3_zero=True,  include_clq3=True,  include_y_dnn=False, include_A1=True,  fix_phi1_ee0=True), 1200),
        ("P4_330_FULL_DNN_A1", dict(include_t_ge_0=True,  include_edge3_zero=True,  include_clq3=True,  include_y_dnn=True,  include_A1=True,  fix_phi1_ee0=True), 900),
    ]
    out: dict[str, Any] = {}
    z_cache: dict[str, np.ndarray] = {}
    for name, kw, m_it in configs:
        print(f"\n  === Running {name} (max_iter={m_it}) ===", flush=True)
        prob = build_admm_problem(7, 4, 3.30, eff_only=False, data=d4_ref, vg=vg, phv=phv, **kw)
        adj_e = verify_all_adjoints(prob) if name in ("P4_330_FULL_DNN_A1", "P4_330_Lx_DNN") else {}
        r = solve_admm_dnn(
            prob, objective="feas", max_iter=m_it, tol_primal=1e-6, tol_dual=1e-6,
            w_m0=1.0, w_m1=1.0, w_w0=1.0, w_w1=0.05, w_y=0.02, w_lin=1.0, w_eq=4.0, w_a1=2.0,
            log_every=50,
        )
        entry = strip_admm(r)
        entry["config"] = kw
        if adj_e:
            entry["max_adj_err"] = max(adj_e.values())
        if r["status"] == "infeasible_signal":
            # Save dual-selected active-set Farkas verification!
            entry["farkas"] = extract_and_verify_farkas_clarabel(prob, r, top_k_t=250, top_k_clq=250, top_k_y=120)
        z_cache[name] = r["z"]
        out[name] = entry
        # Persist incrementally!
        _save_partial("p4_330", out)

    np.savez_compressed(OUT_DIR / "p4_330_admm_z.npz", **z_cache)
    return out, d4_ref, vg, phv


def run_p4_sweep(d4_ref: dict[str, Any] | None = None, vg: np.ndarray | None = None, phv: np.ndarray | None = None) -> dict[str, Any]:
    print("\n=== PHASE 3: P_4(rho) SWEEP (vartheta, 3.30, 3.28, 3.25) ===", flush=True)
    if d4_ref is None:
        t_b = time.perf_counter()
        d4_ref = w18_run.build_fast_terwilliger_data(7, 4, 3.30, eff_only=False, use_clique_localizer=True, verbose=True)
        vg, phv = aa.build_fourier_triple_vid_map(d4_ref)
        print(f"  Built P_4(3.30) reference in {time.perf_counter()-t_b:.1f}s", flush=True)

    theta7 = float(ts.vartheta_cycle(7))
    out: dict[str, Any] = {}
    z_cache: dict[str, np.ndarray] = {}
    for lbl, rho in (
        ("vartheta", theta7),
        ("3p28", 3.28),
        ("3p25", 3.25),
    ):
        print(f"\n  === Sweep P_4({lbl}, rho={rho:.6f}) — Lx_DNN (t_ge_0 + edge3=0 + clq3_pos) ===", flush=True)
        d_rho = rescale_terwilliger_data(d4_ref, rho)
        prob = build_admm_problem(
            7, 4, rho, eff_only=False, data=d_rho, vg=vg, phv=phv,
            include_t_ge_0=True, include_edge3_zero=True, include_clq3=True,
            include_y_dnn=False, include_A1=False, fix_phi1_ee0=True,
        )
        r = solve_admm_dnn(
            prob, objective="feas", max_iter=1200, tol_primal=1e-6, tol_dual=1e-6,
            w_m0=1.0, w_m1=1.0, w_w0=1.0, w_w1=0.05, w_lin=1.0, w_eq=4.0,
            log_every=50,
        )
        entry = strip_admm(r)
        entry["rho"] = rho
        if r["status"] == "infeasible_signal":
            entry["farkas"] = extract_and_verify_farkas_clarabel(prob, r, top_k_t=250, top_k_clq=250, top_k_y=0)
        z_cache[f"{lbl}_Lx_DNN"] = r["z"]
        out[f"{lbl}_Lx_DNN"] = entry
        _save_partial("p4_sweep", out)

        print(f"\n  === Sweep P_4({lbl}, rho={rho:.6f}) — FULL_DNN_A1 ===", flush=True)
        prob_f = build_admm_problem(
            7, 4, rho, eff_only=False, data=d_rho, vg=vg, phv=phv,
            include_t_ge_0=True, include_edge3_zero=True, include_clq3=True,
            include_y_dnn=True, include_A1=True, fix_phi1_ee0=True,
        )
        rf = solve_admm_dnn(
            prob_f, objective="feas", max_iter=900, tol_primal=1e-6, tol_dual=1e-6,
            w_m0=1.0, w_m1=1.0, w_w0=1.0, w_w1=0.05, w_y=0.02, w_lin=1.0, w_eq=4.0, w_a1=2.0,
            log_every=50,
        )
        ef = strip_admm(rf)
        ef["rho"] = rho
        if rf["status"] == "infeasible_signal":
            ef["farkas"] = extract_and_verify_farkas_clarabel(prob_f, rf, top_k_t=250, top_k_clq=250, top_k_y=120)
        z_cache[f"{lbl}_FULL_DNN_A1"] = rf["z"]
        out[f"{lbl}_FULL_DNN_A1"] = ef
        _save_partial("p4_sweep", out)

    np.savez_compressed(OUT_DIR / "p4_sweep_admm_z.npz", **z_cache)
    return out


def _save_partial(key: str, val: Any) -> None:
    cur: dict[str, Any] = {}
    if RESULTS_PATH.exists():
        with open(RESULTS_PATH, "r", encoding="utf-8") as f:
            try:
                cur = json.load(f)
            except json.JSONDecodeError:
                cur = {}
    cur[key] = val
    with open(RESULTS_PATH, "w", encoding="utf-8") as f:
        json.dump(cur, f, indent=2)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--phase", default="calibrate", choices=["calibrate", "p4_330", "p4_sweep", "all"])
    args = ap.parse_args()

    d4_ref = vg = phv = None
    if args.phase in ("calibrate", "all"):
        cal = run_calibrations()
        _save_partial("calibrations", cal)
        print(f"\nSaved calibrations to {RESULTS_PATH}", flush=True)

    if args.phase in ("p4_330", "all"):
        p4_330, d4_ref, vg, phv = run_p4_330_suite(d4_ref, vg, phv)
        _save_partial("p4_330", p4_330)
        print(f"\nSaved p4_330 to {RESULTS_PATH}", flush=True)

    if args.phase in ("p4_sweep", "all"):
        p4_sw = run_p4_sweep(d4_ref, vg, phv)
        _save_partial("p4_sweep", p4_sw)
        print(f"\nSaved p4_sweep to {RESULTS_PATH}", flush=True)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
