#!/usr/bin/env python3
"""Chair A1 (Adversarial Red-Team Auditor) — Convocation 7 Zero-Shared-Code Probe Suite.

Independently tests every proposal (T1-1, T1-2, T2-1, T2-2, T3-1, T3-2, T4-1, T4-2)
and bonus theorem (Prop T1-0 / Thm T4-B, Thm T1-2b, T2-1a, T2-2a, Thm T3-1a, Thm BT-Parseval)
from Round 1 memos 00..04.

Local macOS single-threaded hygiene: N <= 500 dense float64, zero multiprocessing.
"""

from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog, minimize

ROOT = Path(__file__).resolve().parents[4]
CAMPAIGN = Path(__file__).resolve().parents[1]
OUT_JSON = Path(__file__).resolve().with_suffix(".json")

sys.path.insert(0, str(ROOT / "scripts"))
import calibration_suite as cal  # noqa: E402

# ---------- Constants ----------
U1_5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
VT_5 = 5.0 / (1.0 + 2.0 * U1_5)
U1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_7 = 7.0 / (1.0 + 2.0 * U1_7)
F0_7 = (VT_7 ** 2) / 7.0
VBAR_7 = 1.0 + 2.0 * U1_7
W7 = np.array(
    [(1.0 + 2.0 * U1_7 * math.cos(2.0 * math.pi * k / 7.0)) / VBAR_7 for k in range(7)],
    dtype=np.float64,
)
W7[3] = W7[4] = 0.0
W5 = np.array(
    [(1.0 + 2.0 * U1_5 * math.cos(2.0 * math.pi * k / 5.0)) / (1.0 + 2.0 * U1_5) for k in range(5)],
    dtype=np.float64,
)
W5[2] = W5[3] = 0.0

TOL_SOLVER = "CLARABEL"


def load_ground_truth():
    p26 = ROOT / "research/08_open_exploration/2026-12-24_move26-h9-h12-non-vartheta-pinch-and-bn-renyi2-stationary-scaling/move26a_h9_h12_invariants_wick_out.json"
    d26 = json.loads(p26.read_text())
    graphs = {k: np.array(v["A"], dtype=np.int8) for k, v in d26["structure"].items()}

    p24 = ROOT / "research/08_open_exploration/2026-12-24_move24-routeb-bt-towers-and-s1-p2star-symmetrized-u1face/move24a_routeb_bt_towers_wick_out.json"
    d24 = json.loads(p24.read_text())

    p29 = ROOT / "research/08_open_exploration/2026-12-24_move29-u1-boundary-energy-mu-floor-and-h9-power-schrijver-anatomy/move29a_u1_boundary_energy_and_min_mu_wick_out.json"
    d29 = json.loads(p29.read_text())

    certs = ROOT / "external/c7_proof_bundle/certificates"
    ind_sets = {}
    for k, fname in [(2, "witness_k2_10.json"), (3, "witness_k3_33.json"), (4, "witness_k4_108.json"), (5, "witness_k5_367.json")]:
        d = json.loads((certs / fname).read_text())
        ind_sets[k] = np.array(d["words"], dtype=np.int64)

    return graphs, d26["structure"], d24, d29, ind_sets


def strong_power(A: np.ndarray, k: int) -> np.ndarray:
    out = A.copy()
    for _ in range(k - 1):
        I1 = np.eye(out.shape[0], dtype=np.int8)
        I2 = np.eye(A.shape[0], dtype=np.int8)
        out = (np.kron(out + I1, A + I2) - np.eye(out.shape[0] * A.shape[0], dtype=np.int8) > 0).astype(np.int8)
    return out


def solve_vt_primal(A: np.ndarray, schrijver: bool = False, extra_edges: list[tuple[int, int]] | None = None):
    n = A.shape[0]
    Aeff = A.copy()
    if extra_edges:
        for i, j in extra_edges:
            Aeff[i, j] = Aeff[j, i] = 1
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    ei, ej = np.where(np.triu(Aeff, k=1) == 1)
    if len(ei) > 0:
        cons.append(X[ei, ej] == 0.0)
    if schrijver:
        cons.append(X >= 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=TOL_SOLVER, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    return float(prob.value), np.asarray(X.value, dtype=np.float64)


def solve_vt_dual(A: np.ndarray, schrijver: bool = False):
    n = A.shape[0]
    J = np.ones((n, n), dtype=np.float64)
    Y = cp.Variable((n, n), symmetric=True)
    t = cp.Variable()
    cons = [Y >> J, cp.diag(Y) == t]
    ni, nj = np.where(np.triu(1 - A - np.eye(n, dtype=np.int8), k=1) == 1)
    if len(ni) > 0:
        if schrijver:
            cons.append(Y[ni, nj] <= 0.0)
        else:
            cons.append(Y[ni, nj] == 0.0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=TOL_SOLVER, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    return float(prob.value), np.asarray(Y.value, dtype=np.float64)


# ==============================================================================
# PROBE 1: Bonus 1 (Prop T1-0 == Thm T4-B)
# ==============================================================================
def probe_bonus1_t1_0_t4_b(graphs: dict[str, np.ndarray]) -> dict:
    _, G27 = cal.build_g27()
    test_graphs = {
        "C_5": graphs["C_5"],
        "C_7": graphs["C_7"],
        "Cbar_7": graphs["Cbar_7"],
        "H_8": graphs["H_8"],
        "H_9": graphs["H_9"],
        "P29_12": graphs["P29_12"],
        "P37_12": graphs["P37_12"],
        "H_12b": graphs["H_12b"],
        "H_12": graphs["H_12"],
        "G_27": G27,
    }
    rows = {}
    for name, A in test_graphs.items():
        n = A.shape[0]
        vt, _ = solve_vt_primal(A, schrijver=False)
        vtp, _ = solve_vt_primal(A, schrijver=True)
        ei, ej = np.where(np.triu(A, k=1) == 1)

        # Real sandwich: -Z <= X <= Z
        X = cp.Variable((n, n), symmetric=True)
        Z = cp.Variable((n, n), symmetric=True)
        cons = [X >> 0, Z >> 0, cp.trace(Z) == 1.0, Z - X >> 0, Z + X >> 0]
        # Wait: Move 30B is entrywise -Z <= X <= Z (NOT PSD Z - X >= 0). Test BOTH!
        cons_entry = [X >> 0, Z >> 0, cp.trace(Z) == 1.0, X <= Z, -Z <= X]
        if len(ei) > 0:
            cons_entry.append(Z[ei, ej] == 0.0)
            cons_entry.append(X[ei, ej] == 0.0)
        p_sand = cp.Problem(cp.Maximize(cp.sum(X)), cons_entry)
        p_sand.solve(solver=TOL_SOLVER, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        vt_sand = float(p_sand.value)

        # Complex Hermitian hsand: |X_ij| <= Z_ij (Z Hermitian PSD, tr(Z)=1, Z|_E=0)
        # Note |X_ij| <= Z_ij forces Im(Z_ij)=0 and Re(Z_ij)>=0 for all (i,j)!
        if n <= 12:
            Xr = cp.Variable((n, n), symmetric=True)
            Xi = cp.Variable((n, n))  # skew-symmetric
            Zr = cp.Variable((n, n), symmetric=True)
            Zi = cp.Variable((n, n))  # skew-symmetric
            Xblock = cp.bmat([[Xr, -Xi], [Xi, Xr]])
            Zblock = cp.bmat([[Zr, -Zi], [Zi, Zr]])
            cons_h = [
                Xi == -Xi.T,
                Zi == -Zi.T,
                Xblock >> 0,
                Zblock >> 0,
                cp.trace(Zr) == 1.0,
                Zi == 0.0,  # forced by Z_ij >= |X_ij| in R
            ]
            if len(ei) > 0:
                cons_h.append(Zr[ei, ej] == 0.0)
                cons_h.append(Xr[ei, ej] == 0.0)
                cons_h.append(Xi[ei, ej] == 0.0)
            for i in range(n):
                for j in range(i, n):
                    if A[i, j] == 0:
                        cons_h.append(cp.SOC(Zr[i, j], cp.vstack([Xr[i, j], Xi[i, j]])))
            p_hsand = cp.Problem(cp.Maximize(cp.sum(Xr)), cons_h)
            p_hsand.solve(solver=TOL_SOLVER, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
            vt_hsand = float(p_hsand.value)
        else:
            vt_hsand = None

        # T4-B absdom: |X_-| <= X_+, tr(X_+) = tr(X_-) = 1
        Xm = cp.Variable((n, n), symmetric=True)
        Xp = cp.Variable((n, n), symmetric=True)
        cons_abs = [Xm >> 0, Xp >> 0, cp.trace(Xm) == 1.0, cp.trace(Xp) == 1.0, Xm <= Xp, -Xp <= Xm]
        if len(ei) > 0:
            cons_abs.append(Xm[ei, ej] == 0.0)
            cons_abs.append(Xp[ei, ej] == 0.0)
        p_abs = cp.Problem(cp.Maximize(cp.sum(Xm)), cons_abs)
        p_abs.solve(solver=TOL_SOLVER, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        vt_absdom = float(p_abs.value)

        # Extra subtlety check: PSD order (-Z << X << Z) WITH Z >= 0 dropped?
        # Wait: -Z << X << Z with tr(Z)=1, Z|_E=0 does NOT force Z >= 0! Test on H_9!
        vt_psd_dom = None
        if name in ("H_9", "P29_12"):
            X2 = cp.Variable((n, n), symmetric=True)
            Z2 = cp.Variable((n, n), symmetric=True)
            c2 = [X2 >> 0, Z2 >> 0, cp.trace(Z2) == 1.0, Z2 - X2 >> 0, Z2 + X2 >> 0]
            if len(ei) > 0:
                c2.append(Z2[ei, ej] == 0.0)
                c2.append(X2[ei, ej] == 0.0)
            p2 = cp.Problem(cp.Maximize(cp.sum(X2)), c2)
            p2.solve(solver=TOL_SOLVER, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
            vt_psd_dom = float(p2.value)

        rows[name] = {
            "vt": vt,
            "vt_prime": vtp,
            "vt_sand": vt_sand,
            "vt_hsand": vt_hsand,
            "vt_absdom": vt_absdom,
            "max_diff": max(abs(vt_sand - vtp), abs(vt_absdom - vtp), (abs(vt_hsand - vtp) if vt_hsand is not None else 0.0)),
            "vt_psd_dom_no_entrywise": vt_psd_dom,
        }
    return rows


# ==============================================================================
# PROBE 2: T1-1 (beta-criticality barrier, odd-F1, beta_eff(H_9^2; F_1))
# ==============================================================================
def probe_t1_1(graphs: dict[str, np.ndarray]) -> dict:
    res = {}
    # 1. tau_1(H) == vt(H) & beta_crit
    tau_table = {}
    for name in ["H_8", "P29_12", "P37_12", "H_9", "H_12b", "H_12"]:
        A = graphs[name]
        n = A.shape[0]
        J = np.ones((n, n), dtype=np.float64)
        vt, X0 = solve_vt_primal(A, schrijver=False)
        vtp, _ = solve_vt_primal(A, schrijver=True)
        # tau_1: min lambda_max(J + T + R + D_R)
        R = cp.Variable((n, n), symmetric=True)
        T = cp.Variable((n, n), symmetric=True)
        t = cp.Variable()
        ei, ej = np.where(np.triu(A, k=1) == 1)
        ni, nj = np.where(np.triu(1 - A - np.eye(n, dtype=np.int8), k=1) == 1)
        cons = [t * np.eye(n) - (J + T + R + cp.diag(cp.sum(R, axis=1))) >> 0, cp.diag(T) == 0.0, cp.diag(R) == 0.0]
        if len(ei) > 0:
            cons.append(R[ei, ej] == 0.0)
        if len(ni) > 0:
            cons.append(T[ni, nj] == 0.0)
            cons.append(R[ni, nj] >= 0.0)
        p = cp.Problem(cp.Minimize(t), cons)
        p.solve(solver=TOL_SOLVER, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
        tau1 = float(p.value)
        tau_table[name] = {"vt": vt, "vt_prime": vtp, "tau1": tau1, "vt_minus_tau1": vt - tau1}
    res["tau1_table"] = tau_table

    # 2. H_9 X_0 anatomy & P_{X_0} E_{14} P_{X_0}
    A9 = graphs["H_9"]
    vt9, X0 = solve_vt_primal(A9, schrijver=False)
    evals, evecs = np.linalg.eigh(X0)
    pos_idx = evals > 1e-8
    P = evecs[:, pos_idx] @ evecs[:, pos_idx].T
    E14 = np.zeros((9, 9), dtype=np.float64)
    E14[1, 4] = E14[4, 1] = 1.0
    proj_eigs = np.sort(np.linalg.eigvalsh(P @ E14 @ P))
    nz_proj_eigs = proj_eigs[np.abs(proj_eigs) > 1e-7]
    sqrtX = evecs[:, pos_idx] @ np.diag(np.sqrt(evals[pos_idx])) @ evecs[:, pos_idx].T
    xex_eigs = np.sort(np.linalg.eigvalsh(sqrtX @ E14 @ sqrtX))
    nz_xex = xex_eigs[np.abs(xex_eigs) > 1e-7]
    beta_crit = float(-2.0 * X0[1, 4] / (X0[1, 1] + X0[4, 4]))
    res["H9_X0"] = {
        "rank": int(np.sum(pos_idx)),
        "X0_14": float(X0[1, 4]),
        "X0_11": float(X0[1, 1]),
        "X0_44": float(X0[4, 4]),
        "tr_X0_E14": float(np.trace(X0 @ E14)),
        "PX0_E14_PX0_nz_eigs": nz_proj_eigs.tolist(),
        "sqrtX_E14_sqrtX_nz_eigs": nz_xex.tolist(),
        "beta_crit": beta_crit,
    }

    # Check H_9^1 single-F_1 primal masking
    W1 = X0.copy()
    W1[1, 4] = W1[4, 1] = 0.0
    ew1 = np.linalg.eigvalsh(W1)
    res["H9_primal_mask_k1"] = {
        "min_eig": float(np.min(ew1)),
        "nuc_norm": float(np.sum(np.abs(ew1))),
        "sum": float(np.sum(W1)),
        "sum_over_nuc": float(np.sum(W1) / np.sum(np.abs(ew1))),
    }

    # 3. H_9^2 (81x81): exact vt', vt(H_9^2 + single-F1), vt(H_9^2 + odd-F1)
    A9_2 = strong_power(A9, 2)
    single_F1 = []
    odd_F1 = []
    f1_set = {(1, 4), (4, 1)}
    for u1 in range(9):
        for u2 in range(9):
            u = u1 * 9 + u2
            for w1 in range(9):
                for w2 in range(9):
                    w = w1 * 9 + w2
                    if w <= u or A9_2[u, w] == 1:
                        continue
                    c = int((u1, w1) in f1_set) + int((u2, w2) in f1_set)
                    if c == 1:
                        single_F1.append((u, w))
                    if c % 2 == 1:
                        odd_F1.append((u, w))
    # Note single_F1 == odd_F1 for k=2!
    vtp_9_2, _ = solve_vt_primal(A9_2, schrijver=True)
    vt_9_2_sgl, _ = solve_vt_primal(A9_2, schrijver=False, extra_edges=single_F1)
    # Check if there are any non-edge pairs with c == 2
    f1_2_pairs = []
    for u1 in range(9):
        for u2 in range(9):
            u = u1 * 9 + u2
            for w1 in range(9):
                for w2 in range(9):
                    w = w1 * 9 + w2
                    if w <= u or A9_2[u, w] == 1:
                        continue
                    if (u1, w1) in f1_set and (u2, w2) in f1_set:
                        f1_2_pairs.append((u, w))
    res["H9_sq_F1"] = {
        "n_single_F1": len(single_F1),
        "n_odd_F1": len(odd_F1),
        "n_double_F1": len(f1_2_pairs),
        "vt_prime_rt": math.sqrt(vtp_9_2),
        "vt_sgl_rt": math.sqrt(vt_9_2_sgl),
        "vt_9": vt9,
        "gap_vt_prime": vt9 - math.sqrt(vtp_9_2),
        "gap_vt_sgl": vt9 - math.sqrt(vt_9_2_sgl),
    }

    # 4. Exact beta_eff(H_9^2; F_1):
    # Optimal single-copy Q_1 from dual of H_9: Q_1 >= J, Q_1 >= 0, Q_1[1,4] = -alpha, Q_1_ii = vt'(H_9)
    # Actually in Schrijver dual, Y_p^* = Q_1 has Q_1[1,4] = -alpha, Q_1_ii = vt', Q_1[non-edges \ F1] = 0.
    vtp9, Yp9 = solve_vt_dual(A9, schrijver=True)
    alpha9 = float(-Yp9[1, 4])
    # Exact check: find min beta such that there exists S_2 >= 0 supported on E(H_9^2) U Diag U F_1^2
    # with (S_2)_{F_1^2} <= -alpha^2, and (S_2)_{uu} <= beta * alpha * t for u with m(u) in {1,2}?
    # More faithfully (per T1-1 §1.3): Q_2 = Q_1^{ox 2} + S_2 with S_2 >= 0, (S_2)_{F_1^2} <= -alpha^2,
    # (S_2)_{non-edges \ F_1^2} <= 0, minimizing max_u (S_2)_{uu} / (m(u) * alpha * vtp9)
    # AND also allowing arbitrary S_2 >= 0 with all H_9^2 edge entries free, minimizing max_u (Q_2)_{uu}!
    Q1_ox2 = np.kron(Yp9, Yp9)
    n2 = 81
    S2 = cp.Variable((n2, n2), symmetric=True)
    lam_diag = cp.Variable()
    cons_s2 = [S2 >> 0]
    ni2, nj2 = np.where(np.triu(1 - A9_2 - np.eye(n2, dtype=np.int8), k=1) == 1)
    for u, w in zip(ni2.tolist(), nj2.tolist()):
        cons_s2.append(Q1_ox2[u, w] + S2[u, w] <= 0.0)
    cons_s2.append(cp.diag(Q1_ox2 + S2) <= lam_diag)
    p_s2 = cp.Problem(cp.Minimize(lam_diag), cons_s2)
    p_s2.solve(solver=TOL_SOLVER, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    lam_min_Q2 = float(p_s2.value)
    S2_val = np.asarray(S2.value, dtype=np.float64)

    # Also compute exact 4x4 Cauchy-Schwarz restriction on {(1,1),(4,4),(1,4),(4,1)}
    # On those 4 verts, Q_1^{ox 2} has off-diag +alpha^2 on (1,1)-(4,4) and (1,4)-(4,1).
    # For S_2 >= 0 with S_2[(1,1),(4,4)] <= -alpha^2, AM-GM gives S_2[11,11] + S_2[44,44] >= 2*alpha^2 => avg >= alpha^2.
    # For m(u)=2, (t + beta*alpha)^2 - t^2 = 2*beta*alpha*t + beta^2*alpha^2 >= alpha^2.
    # Solve quadratic: beta_eff = (-t + sqrt(t^2 + alpha^2)) / alpha (wait, vs diagonal cost = alpha^2!).
    # Wait: what is the T1-1 definition of beta_eff per unit of alpha?
    # Diagonal added on m=2 vertices is (S2)_uu = c_diag; per T1-1 §1.1:
    # (Q1_ii + delta)^2 - Q1_ii^2 vs alpha^2; in fact for S2 >= 0 on {1,4}^2 alone:
    # S2[u,u] >= alpha^2 (so beta_eff = S2_diag / (2 * alpha * vtp9) or S2_diag / alpha^2)!
    # Check both!
    idx_14sq = [1 * 9 + 1, 4 * 9 + 4, 1 * 9 + 4, 4 * 9 + 1]
    s2_14_diag = [float(S2_val[i, i]) for i in idx_14sq]
    s2_other_diag = max(float(S2_val[i, i]) for i in range(n2) if i not in idx_14sq)
    # Also compute the exact formula in T1-1 §1.1 item 2 at m=2:
    # (t + (1-beta)alpha)^2 + (t - (1+beta)alpha)^2 <= 2 t^2
    # <=> (t - beta*alpha)^2 + alpha^2 <= t^2
    # <=> beta_req = (t - sqrt(t^2 - alpha^2)) / alpha!
    # Wait: what about 2*beta*alpha*t >= alpha^2 => beta = alpha / (2*t)!!
    t_val = vtp9
    beta_cs_exact = (t_val - math.sqrt(t_val ** 2 - alpha9 ** 2)) / alpha9
    beta_s2_ratio_m2 = float(max(s2_14_diag)) / (alpha9 ** 2)
    beta_s2_diag_over_2at = float(max(s2_14_diag)) / (2.0 * alpha9 * t_val)

    # Check exact tau_beta(H_9) with Q_1(alpha) fixed: min beta so Q_1(alpha) + beta*alpha*D_F1 >= J?
    # And check the TRUE signless-Laplacian-style Q_2 = Q_1(alpha)^{ox 2} + S_2 with S_2 >= 0
    # forcing (Q_2)_{F_1^2} = 0 and Q_2|_{non-edges} <= 0, minimizing max_u (S_2)_{uu} / alpha^2
    # AND minimizing lam_diag = max_u (Q_2)_{uu} subject to Q_2 >= J!
    # Notice: Q_1^{ox 2} >= J^{ox 2} already, so S_2 >= 0 automatically keeps Q_2 >= J^{ox 2}.
    # Compare lam_min_Q2^{1/2} to vt'(H_9^2)^{1/2} and vt(H_9)!
    # Check what happens if we optimize alpha freely (t = tau_beta(H_9), Q_1(alpha) with all E free):
    # Also verify exact algebraic bug/truth of T1-1 §1.1 item 2 formula:
    # With diagonal (t - beta*alpha)^m, multiplier is ((t + (1-beta)a)^m + (t - (1+beta)a)^m)/2.
    # Test at beta = 0.5, 0.9, 1.0, m = 2, 4, 10, 100!
    mult_checks = {}
    for beta in [0.5, 0.607123, 0.9, 0.99, 1.0]:
        vals = {}
        for m_exp in [2, 4, 10, 50]:
            ratio = 0.5 * (((t_val + (1.0 - beta) * alpha9) / t_val) ** m_exp + ((t_val - (1.0 + beta) * alpha9) / t_val) ** m_exp)
            vals[str(m_exp)] = ratio
        mult_checks[str(beta)] = vals

    res["beta_eff_H9_sq"] = {
        "vtp9": vtp9,
        "alpha9": alpha9,
        "lam_min_Q2_rt": math.sqrt(lam_min_Q2),
        "lam_min_Q2": lam_min_Q2,
        "vt9_sq": vt9 ** 2,
        "lam_min_Q2_minus_vt9_sq": lam_min_Q2 - vt9 ** 2,
        "s2_14_diag": s2_14_diag,
        "s2_other_max_diag": s2_other_diag,
        "beta_s2_ratio_over_alpha_sq": beta_s2_ratio_m2,
        "beta_s2_ratio_over_2at": beta_s2_diag_over_2at,
        "beta_cs_exact_from_t_minus_ba": beta_cs_exact,
        "T1_1_item2_multiplier_check": mult_checks,
    }
    return res


# ==============================================================================
# PROBE 3: T1-2 (Thm T1-2b & Psi_loc / V_d with r_1 = r_6 > 0)
# ==============================================================================
def solve_vt_fixed_diag(A: np.ndarray, r: np.ndarray, schrijver: bool = False):
    n = A.shape[0]
    mask = r > 1e-14
    idx = np.where(mask)[0]
    Asub = A[np.ix_(idx, idx)]
    rsub = r[idx]
    m = len(idx)
    W = cp.Variable((m, m), symmetric=True)
    cons = [W >> 0, cp.diag(W) == rsub]
    ei, ej = np.where(np.triu(Asub, k=1) == 1)
    if len(ei) > 0:
        cons.append(W[ei, ej] == 0.0)
    if schrijver:
        cons.append(W >= 0.0)
    p = cp.Problem(cp.Maximize(cp.sum(W)), cons)
    p.solve(solver=TOL_SOLVER, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    return float(p.value)


def solve_vt_fixed_diag_dual(A: np.ndarray, r: np.ndarray):
    n = A.shape[0]
    idx = np.where(r > 1e-14)[0]
    Asub = A[np.ix_(idx, idx)]
    rsub = r[idx]
    m = len(idx)
    J = np.ones((m, m), dtype=np.float64)
    d = cp.Variable(m)
    T = cp.Variable((m, m), symmetric=True)
    ni, nj = np.where(np.triu(1 - Asub - np.eye(m, dtype=np.int8), k=1) == 1)
    cons = [cp.diag(d) - J - T >> 0, cp.diag(T) == 0.0]
    if len(ni) > 0:
        cons.append(T[ni, nj] == 0.0)
    p = cp.Problem(cp.Minimize(rsub @ d), cons)
    p.solve(solver=TOL_SOLVER, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    return float(p.value)


def probe_t1_2(graphs: dict[str, np.ndarray]) -> dict:
    res = {}
    A7 = graphs["C_7"]
    vt7, X7 = solve_vt_primal(A7, schrijver=False)
    r7 = X7[0, :] / np.sum(X7[0, :])
    vt_r7_p = solve_vt_fixed_diag(A7, r7, schrijver=False)
    vt_r7_d = solve_vt_fixed_diag_dual(A7, r7)
    A7_2 = strong_power(A7, 2)
    r7_2 = np.kron(r7, r7)
    vt_r7_2_p = solve_vt_fixed_diag(A7_2, r7_2, schrijver=False)

    # Check r_d^o = (vt^d * r7^{ox d} - delta_0)/(vt^d - 1) on Nbar(0) for d=1,2
    nbar1 = np.array([v for v in range(7) if v != 0 and A7[0, v] == 0])
    r1_o = (vt7 * r7 - np.eye(7)[0]) / (vt7 - 1.0)
    vt_nbar1 = solve_vt_fixed_diag(A7[np.ix_(nbar1, nbar1)], r1_o[nbar1], schrijver=True)
    nbar2 = np.array([v for v in range(49) if v != 0 and A7_2[0, v] == 0])
    r2_o = (vt7 ** 2 * r7_2 - np.eye(49)[0]) / (vt7 ** 2 - 1.0)
    vt_nbar2 = solve_vt_fixed_diag(A7_2[np.ix_(nbar2, nbar2)], r2_o[nbar2], schrijver=True)

    res["Thm_T1_2b"] = {
        "r7": r7.tolist(),
        "vt_r7_primal": vt_r7_p,
        "vt_r7_dual": vt_r7_d,
        "vt_r7_2_primal": vt_r7_2_p,
        "vt_r7_sq": vt_r7_p ** 2,
        "mult_err": abs(vt_r7_2_p - vt_r7_p ** 2),
        "d1_Psi_loc": 1.0 + vt_nbar1,
        "d1_T1_2b_UB": 1.0 + (vt7 / (vt7 - 1.0)) * vt_r7_p,
        "d2_Psi_loc": 1.0 + vt_nbar2,
        "d2_T1_2b_UB": 1.0 + (vt7 ** 2 / (vt7 ** 2 - 1.0)) * (vt_r7_p ** 2),
    }

    # Check calibration table
    _, G27 = cal.build_g27()
    calib = {}
    for name, A in [("C_5", graphs["C_5"]), ("C_7", A7), ("Cbar_7", graphs["Cbar_7"]), ("H_9", graphs["H_9"]), ("G_27", G27)]:
        vt, X0 = solve_vt_primal(A, schrijver=False)
        n = A.shape[0]
        vtrs = []
        nbar_vtp = []
        for u in range(n):
            ru_raw = X0[u, :]
            ru_pos = np.maximum(ru_raw, 0.0)
            ru = ru_pos / np.sum(ru_pos)
            vtrs.append(solve_vt_fixed_diag(A, ru, schrijver=False))
            nb = np.array([v for v in range(n) if v != u and A[u, v] == 0])
            if len(nb) > 0:
                vp_nb, _ = solve_vt_primal(A[np.ix_(nb, nb)], schrijver=True)
                nbar_vtp.append(1.0 + vp_nb)
        calib[name] = {
            "vt": vt,
            "min_vt_ru": min(vtrs),
            "max_vt_ru": max(vtrs),
            "min_1_plus_vtp_nbar": min(nbar_vtp) if nbar_vtp else None,
            "max_1_plus_vtp_nbar": max(nbar_vtp) if nbar_vtp else None,
        }
    res["calibration"] = calib

    # KILL-SHOT TEST 1: How fast does vt(C_7; (1-eps)*r7 + eps*u_{1,6}) jump back to vt(C_7)?
    eps_sweep = []
    u16 = np.zeros(7); u16[1] = u16[6] = 0.5
    u_unif = np.ones(7) / 7.0
    for eps in [0.0, 1e-4, 1e-3, 1e-2, 0.05, 0.1, 0.2, 0.3]:
        r_m = (1.0 - eps) * r7 + eps * u16
        r_u = (1.0 - eps) * r7 + eps * u_unif
        eps_sweep.append({
            "eps": eps,
            "vt_r7_plus_u16": solve_vt_fixed_diag(A7, r_m, schrijver=False),
            "vt_r7_plus_unif": solve_vt_fixed_diag(A7, r_u, schrijver=False),
        })
    res["r16_sensitivity_C7"] = eps_sweep

    # KILL-SHOT TEST 2: Exact V_2(C_7) allowing r_1 = r_6 > 0 on M_a-feasible symmetric rows!
    # Wait: maximize min(1/r_0, 1 + vt'(C_7^2[Nbar(0)]; r^o)) over circulant PSD M_a!
    # On C_7^2 (49v), M_a = circulant with first row q = k * r (q_0 = 1, q_v = 0 on N(0), q >= 0, sum q = k, M_a >= 0).
    # Equivalently, r in Delta(Z_7^2), r_0 = 1/k, r|_{N(0)} = 0, rhat >= 0!
    # Since vt'(C_7^2[Nbar(0)]; r^o) is concave in r, V_2(C_7) is a single convex SDP in (r, W)!!
    # Check: r_0 = 1/k => k = 1/r_0, so maximizing k s.t. k-1 <= vt'(Nbar(0); r^o) is:
    # Let q = k * r = (1, q_1, ..., q_48) with q >= 0, q|_{N(0)} = 0, qhat >= 0, sum q = k,
    # and W >= 0 (PSD, diag = q[Nbar(0)], W|_{E} = 0, sum W >= (k-1)^2? Wait!
    # Exact: G_1 = diag(q[Nbar(0)]) + (k-2) T >= 0 => W = (k-1) * (G_1/k? NO, sum_v q_v = k-1)!
    # So sum(W) = (k-1) * (k-1) = (k-1)^2!! Divide by (k-1): let W' = ((k-1) * G_1/q_0)!
    # Actually: diag(G_1) = q[Nbar(0)] (trace = k-1), sum(G_1) = (k-1) + (k-2)(k-1) = (k-1)^2!
    # By homogeneity of vt'(H; r), vt'(Nbar(0); q[Nbar(0)]/(k-1)) >= k-1 <=> max{sum(W) : W>=0, W_ij>=0, W|_E=0, diag(W)=q[Nbar(0)]} >= (k-1)^2!
    # Wait: for fixed k, is that convex in (q, W)? YES! It's an exact SDP feasibility problem in (q, W)!!
    # Binary search k in [9.5, 11.0069]!
    def feasible_V2(k: float) -> tuple[bool, float, np.ndarray | None]:
        # q in R^{49} symmetric under D_7 x D_7? Use full B_2 symmetry (swap coords + negate coords)!
        coords = [(i, j) for i in range(7) for j in range(7)]
        q = cp.Variable(49, nonneg=True)
        cons = [q[0] == 1.0, cp.sum(q) == k]
        # N(0) = {(i,j) != (0,0) : i in {0,1,6} and j in {0,1,6}}
        n0 = [idx for idx, (i, j) in enumerate(coords) if idx != 0 and i in (0, 1, 6) and j in (0, 1, 6)]
        for idx in n0:
            cons.append(q[idx] == 0.0)
        # M_a circulant PSD <=> 2D DFT of q >= 0!
        F2 = np.zeros((49, 49), dtype=np.float64)
        for a in range(49):
            ia, ja = coords[a]
            for b in range(49):
                ib, jb = coords[b]
                F2[a, b] = math.cos(2.0 * math.pi * (ia * ib + ja * jb) / 7.0)
        # Enforce full B_2 symmetry on q so DFT is real and tiny!
        def canon_b2(i, j):
            c = min(i, (7 - i) % 7)
            d = min(j, (7 - j) % 7)
            return (min(c, d), max(c, d))
        rep = {}
        for idx, (i, j) in enumerate(coords):
            key = canon_b2(i, j)
            if key not in rep:
                rep[key] = idx
            else:
                cons.append(q[idx] == q[rep[key]])
        cons.append(F2 @ q >= -1e-10)
        # W on Nbar(0) (40 verts)
        nb = [idx for idx in range(49) if idx != 0 and idx not in n0]
        m = len(nb)
        Asub = A7_2[np.ix_(nb, nb)]
        W = cp.Variable((m, m), symmetric=True)
        cons.extend([W >> 0, W >= 0.0, cp.diag(W) == q[nb]])
        ei, ej = np.where(np.triu(Asub, k=1) == 1)
        if len(ei) > 0:
            cons.append(W[ei, ej] == 0.0)
        p = cp.Problem(cp.Maximize(cp.sum(W)), cons)
        p.solve(solver=TOL_SOLVER, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
        if p.status not in ("optimal", "optimal_inaccurate") or p.value is None:
            return False, float("-inf"), None
        return float(p.value) >= (k - 1.0) ** 2 - 1e-6, float(p.value), np.asarray(q.value, dtype=np.float64)

    # Also test WITHOUT the W constraint: max M_a-feasible k AND its marginal vt(C_7; bar_r)!
    # Wait: for M_a-feasible k on C_7^2, maximize sum q = k -> exact vt'(C_7^2) = 11.006916!
    # So binary search V_2(C_7):
    lo, hi = 9.5, 10.95
    best_q = None
    best_sumW = None
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        ok, sw, qv = feasible_V2(mid)
        if ok:
            lo = mid
            best_q = qv
            best_sumW = sw
        else:
            hi = mid
    # Compute 1-coord marginal of best_q on Nbar(0)
    r_bar = np.zeros(7)
    r_full_bar = np.zeros(7)
    if best_q is not None:
        r_opt = best_q / np.sum(best_q)
        for i in range(7):
            for j in range(7):
                r_full_bar[i] += r_opt[i * 7 + j]
                if not (i == 0 and j == 0):
                    r_bar[i] += best_q[i * 7 + j] / (np.sum(best_q) - 1.0)
    # Also compute max vt(C_7; r_full_bar) over M_a-feasible r on C_7^2 at k=10.9, 10.8, 10.6, 10.3!
    res["V2_C7_exact"] = {
        "V2_C7": lo,
        "V2_C7_rt": math.sqrt(lo),
        "core_NPA2_ref": 10.302820,
        "one_plus_vtp_nbar0_ref": 10.633271,
        "vt_C7_sq_ref": vt7 ** 2,
        "best_sumW": best_sumW,
        "target_k_minus_1_sq": (lo - 1.0) ** 2,
        "r_full_bar": r_full_bar.tolist(),
        "r_nbar_bar": r_bar.tolist(),
        "r_full_bar_1_plus_6": float(r_full_bar[1] + r_full_bar[6]),
        "vt_C7_at_r_full_bar": solve_vt_fixed_diag(A7, r_full_bar, schrijver=False) if best_q is not None else None,
        "vt_C7_at_r_nbar_bar": solve_vt_fixed_diag(A7, r_bar, schrijver=False) if best_q is not None else None,
    }

    # Check M_a-feasible k=10.99 on C_7^2: how much r_1+r_6 is forced?
    q_var = cp.Variable(49, nonneg=True)
    coords = [(i, j) for i in range(7) for j in range(7)]
    n0 = [idx for idx, (i, j) in enumerate(coords) if idx != 0 and i in (0, 1, 6) and j in (0, 1, 6)]
    F2 = np.array([[math.cos(2.0 * math.pi * (ia * ib + ja * jb) / 7.0) for ib, jb in coords] for ia, ja in coords])
    q_16 = []
    for k_test in [10.3, 10.6, 10.8, 10.95, 11.0]:
        cons = [q_var[0] == 1.0, cp.sum(q_var) == k_test, F2 @ q_var >= -1e-10]
        for idx in n0:
            cons.append(q_var[idx] == 0.0)
        # Maximize r_full_bar[1] + r_full_bar[6]
        idx16 = [idx for idx, (i, j) in enumerate(coords) if i in (1, 6)]
        p_max = cp.Problem(cp.Maximize(cp.sum(q_var[idx16]) / k_test), cons)
        p_max.solve(solver=TOL_SOLVER, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        # And compute vt(C_7; bar_r) at the maximizer!
        if p_max.status in ("optimal", "optimal_inaccurate"):
            qv = np.asarray(q_var.value, dtype=np.float64) / k_test
            rb = np.array([sum(qv[i * 7 + j] for j in range(7)) for i in range(7)])
            rb = 0.5 * (rb + rb[[0, 6, 5, 4, 3, 2, 1]])
            vt_rb = solve_vt_fixed_diag(A7, rb, schrijver=False)
            q_16.append({"k": k_test, "max_r1_plus_r6": float(p_max.value), "vt_C7_at_max_r16": vt_rb})
        else:
            q_16.append({"k": k_test, "status": p_max.status})
    res["Ma_C7_2_max_r16"] = q_16

    # Check V_2(C_7) control on C_5^2 (should return EXACTLY 5.0!)
    A5 = graphs["C_5"]
    A5_2 = strong_power(A5, 2)
    coords5 = [(i, j) for i in range(5) for j in range(5)]
    n0_5 = [idx for idx, (i, j) in enumerate(coords5) if idx != 0 and i in (0, 1, 4) and j in (0, 1, 4)]
    nb_5 = [idx for idx in range(25) if idx != 0 and idx not in n0_5]
    q5 = cp.Variable(25, nonneg=True)
    W5_v = cp.Variable((len(nb_5), len(nb_5)), symmetric=True)
    F5 = np.array([[math.cos(2.0 * math.pi * (ia * ib + ja * jb) / 5.0) for ib, jb in coords5] for ia, ja in coords5])
    c5 = [q5[0] == 1.0, cp.sum(q5) == 5.0, F5 @ q5 >= -1e-10, W5_v >> 0, W5_v >= 0.0, cp.diag(W5_v) == q5[nb_5]]
    for idx in n0_5:
        c5.append(q5[idx] == 0.0)
    ei5, ej5 = np.where(np.triu(A5_2[np.ix_(nb_5, nb_5)], k=1) == 1)
    if len(ei5) > 0:
        c5.append(W5_v[ei5, ej5] == 0.0)
    p5 = cp.Problem(cp.Maximize(cp.sum(W5_v)), c5)
    p5.solve(solver=TOL_SOLVER, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    res["V2_C5_control_sumW_at_k5"] = {"sumW": float(p5.value), "target": 16.0, "ok": float(p5.value) >= 16.0 - 1e-6}
    return res


# ==============================================================================
# PROBE 4: T2-1 (variance-defect, Chebyshev-Toeplitz, weakest lemma T2-1b*)
# ==============================================================================
def probe_t2_1(d29: dict) -> dict:
    res = {}
    rng = np.random.default_rng(20261224)

    # 1. Verify C_2 bound on Z_5 and Z_7 over 20,000 random distributions each
    c2_checks = {}
    for q in [5, 7]:
        m = q // 2
        u1 = 1.0 / (2.0 * math.cos(math.pi / q))
        vt = q / (1.0 + 2.0 * u1)
        c2_claim = 1.0 + vt / q
        a = np.arange(q)
        chi_m = np.exp(-2j * np.pi * m * a / q)
        chi_2m = np.exp(-2j * np.pi * (2 * m) * a / q)
        max_ratio = 0.0
        # Mix Dirichlet + sparse 2-point + near-delta distributions
        for trial in range(15000):
            if trial < 5000:
                mu = rng.dirichlet(np.ones(q) * (0.2 + 2.0 * rng.random()))
            elif trial < 10000:
                i, j = rng.choice(q, size=2, replace=False)
                t = rng.random()
                mu = np.zeros(q); mu[i] = t; mu[j] = 1.0 - t
            else:
                mu = rng.dirichlet(np.ones(q) * 0.05)
            ph1 = np.dot(mu, chi_m)
            ph2 = np.dot(mu, chi_2m)
            r = abs(ph1)
            if r < 1e-12:
                continue
            z2 = (ph1 / r) ** 2
            lhs = abs(ph2 - r * z2)
            e = 1.0 - r * r
            if e > 1e-12:
                ratio = lhs / e
                if ratio > max_ratio:
                    max_ratio = ratio
        # Also exact 1/2 (delta_0 + delta_2)
        mu_ex = np.zeros(q); mu_ex[0] = 0.5; mu_ex[2] = 0.5
        ph1 = np.dot(mu_ex, chi_m); ph2 = np.dot(mu_ex, chi_2m); r = abs(ph1)
        ratio_ex = abs(ph2 - r * (ph1 / r) ** 2) / (1.0 - r * r)
        c2_checks[f"Z_{q}"] = {
            "max_ratio_15k": float(max_ratio),
            "ratio_at_half_0_2": float(ratio_ex),
            "claimed_1_plus_vt_over_q": float(c2_claim),
            "exceeds_claim": bool(max_ratio > c2_claim + 1e-9),
            "exceeds_1_5": bool(max_ratio > 1.5 + 1e-9),
        }
    res["C2_random_stress"] = c2_checks

    # 2. Verify T2-1a on C5_2_I5, C7_1_p1, C7_2_p2*, C7_3_H3
    def eval_t21(p_flat: np.ndarray, q: int, n: int, j: int = 0) -> dict:
        m = q // 2
        u1 = 1.0 / (2.0 * math.cos(math.pi / q))
        vt = q / (1.0 + 2.0 * u1)
        p = p_flat.reshape((q,) * n)
        p_neg = np.sum(p, axis=j)
        # A_{u_1} eigenvalues on Z_q
        lam1 = np.array([(vt / q) * (1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * k / q)) for k in range(q)])
        lam1[m] = lam1[q - m] = 0.0
        lam_prod = np.array(1.0)
        for _ in range(n - 1):
            lam_prod = np.multiply.outer(lam_prod, lam1)
        lam_prod = lam_prod.reshape((q,) * (n - 1))

        def u1_norm_sq(g: np.ndarray) -> float:
            gh = np.fft.fftn(g)
            return float(np.sum(lam_prod * (gh.real ** 2 + gh.imag ** 2)))

        a = np.arange(q)
        chi_m = np.exp(-2j * np.pi * m * a / q)
        c_m = np.tensordot(p, chi_m, axes=([j], [0]))
        amp = np.abs(c_m)
        z = np.where(amp > 1e-14, c_m / np.maximum(amp, 1e-14), 0.0j)
        # E_cond
        e_cond = float(np.sum(np.where(p_neg > 1e-14, (amp ** 2) / np.maximum(p_neg, 1e-14), 0.0)))
        g_amp = u1_norm_sq(amp)
        rhos = [u1_norm_sq(amp * (z ** r)) / g_amp for r in range(m + 1)]
        T = np.array([[rhos[abs(r - s)] for s in range(m + 1)] for r in range(m + 1)])
        t_min_eig = float(np.min(np.linalg.eigvalsh(T)))
        ub_rho1_t21a = math.sqrt(0.5 + 2.0 * max(0.0, 1.0 - e_cond) / g_amp)
        ub_rho1_from_rho2 = math.sqrt(0.5 * (1.0 + max(0.0, rhos[2]))) if m >= 2 else None
        return {
            "E_cond": e_cond,
            "Gamma_amp": g_amp,
            "rho1": rhos[1],
            "rho2": rhos[2] if m >= 2 else None,
            "sqrt_1p_rho2_over_2": ub_rho1_from_rho2,
            "T2_1a_UB": ub_rho1_t21a,
            "T2_1a_holds": rhos[1] <= ub_rho1_t21a + 1e-10,
            "T_min_eig": t_min_eig,
        }

    # Build exact C5_2_I5, C7_1_p1, C7_2_p2*, C7_3_H3
    p_c5_2 = np.zeros((5, 5)); [p_c5_2.__setitem__((t, (2 * t) % 5), 0.2) for t in range(5)]
    rec_c7_1 = d29["unrestricted_min_mu"]["C7_1"]
    p_c7_1 = np.array(rec_c7_1["p_star"], dtype=np.float64)
    rec_c7_2 = d29["unrestricted_min_mu"]["C7_2"]
    p_c7_2 = np.array(rec_c7_2["p_star"], dtype=np.float64)
    # S = <(1,2,3)>, S_perp = {(x,y,z) : x+2y+3z = 0 mod 7}, so z = -3^{-1}(x+2y) = 2(x+2y) mod 7!
    p_c7_3_h3 = np.zeros((7, 7, 7))
    for a in range(7):
        for b in range(7):
            p_c7_3_h3[a, b, (2 * a + 4 * b) % 7] = 1.0 / 49.0
    ph_h3 = np.fft.fftn(p_c7_3_h3)
    b0_err_h3 = max(abs(ph_h3[i, j, k]) for i in range(7) for j in range(7) for k in range(7) if (i, j, k) != (0, 0, 0) and min(i, 7 - i) < 3 and min(j, 7 - j) < 3 and min(k, 7 - k) < 3)
    assert b0_err_h3 < 1e-14, f"H_3 b0_err={b0_err_h3}"

    res["T2_1a_laws"] = {
        "C5_2_I5": eval_t21(p_c5_2.ravel(), 5, 2, 0),
        "C7_1_p1": eval_t21(p_c7_1, 7, 1, 0),
        "C7_2_p2star": eval_t21(p_c7_2, 7, 2, 0),
        "C7_3_H3": eval_t21(p_c7_3_h3.ravel(), 7, 3, 2),
    }

    # 3. ATTACK WEAKEST LEMMA T2-1b* WITH NON-FLAT p_{-j} in P_2 on C_7^3!
    # E_cond,j = 1 => p(x_{-j}, a) = p_{-j}(x_{-j}) * delta_{a = f(x_{-j})}
    # Constraints for p in P_3:
    #   (i) p_{-j} >= 0, sum p_{-j} = 1, p_{-j} in P_2 (B_0^{(2)} \ {0} = 0)
    #   (ii) phat(p_{-j} * z^k)|_{B_0^{(2)}} = 0 for k = 1, 2 (since chi_1, chi_2 in B_0^{(1)}\{0},
    #        and chi_3 = z, chi_6 = z^2, chi_5 = z^4, chi_4 = z^6, chi_2 = z^3 -> need k=1,2 in B_0^{(1)}
    #        i.e. chi_k(f) for k in {1, 2}: actually chi_1 = z^{-2} = z^5 = conj(z^2), chi_2 = z^3!
    #        So BOTH ||p_{-j} z^2||_{u1} = 0 AND ||p_{-j} z^3||_{u1} = 0 (since B_0^{(2)} is symmetric)!
    # We test MANY nonlinear f: Z_7^2 -> Z_7 and solve EXACT feasibility + maximize Gamma_j!
    coords2 = [(i, j) for i in range(7) for j in range(7)]
    b0_2 = [(i, j) for (i, j) in coords2 if min(i, 7 - i) < 3 and min(j, 7 - j) < 3]
    b0_2_nz = [x for x in b0_2 if x != (0, 0)]
    lam1_7 = np.array([(VT_7 / 7.0) * (1.0 + 2.0 * U1_7 * math.cos(2.0 * math.pi * k / 7.0)) for k in range(7)])
    lam1_7[3] = lam1_7[4] = 0.0
    lam2_7 = np.outer(lam1_7, lam1_7)

    # Precompute 2D DFT matrix (49 x 49) on B_0^{(2)}
    F_b0 = np.zeros((len(b0_2), 49), dtype=np.complex128)
    for r_idx, (ki, kj) in enumerate(b0_2):
        for c_idx, (xi, xj) in enumerate(coords2):
            F_b0[r_idx, c_idx] = np.exp(-2j * np.pi * (ki * xi + kj * xj) / 7.0)
    F_b0_nz = F_b0[1:, :]  # excludes (0,0)

    def eval_f_nonflat_lp(f_vec: np.ndarray, p_fixed: np.ndarray | None = None):
        # z = omega_7^{-3 f}
        z = np.exp(-2j * np.pi * 3.0 * f_vec / 7.0)
        z2 = z ** 2
        z3 = z ** 3
        if p_fixed is not None:
            e2 = float(np.sum(lam2_7[tuple(zip(*b0_2))] * (np.abs(F_b0 @ (p_fixed * z2)) ** 2)))
            e3 = float(np.sum(lam2_7[tuple(zip(*b0_2))] * (np.abs(F_b0 @ (p_fixed * z3)) ** 2)))
            g1 = float(np.sum(lam2_7[tuple(zip(*b0_2))] * (np.abs(F_b0 @ (p_fixed * z)) ** 2)))
            return e2 + e3, g1
        # Check if there exists ANY p_{-j} in P_2 satisfying exact (F_b0 @ (p_{-j} z^k)) = 0 for k=2,3!
        # Real linear equality system A_eq p = b_eq
        rows = [np.ones(49)]
        rhs = [1.0]
        # p_{-j} in P_2
        for mat in (F_b0_nz, F_b0 * z2[None, :], F_b0 * z3[None, :]):
            rows.append(mat.real)
            rhs.extend([0.0] * mat.shape[0])
            rows.append(mat.imag)
            rhs.extend([0.0] * mat.shape[0])
        A_eq = np.vstack(rows)
        b_eq = np.array(rhs, dtype=np.float64)
        # First check feasibility with c = 0
        lp = linprog(np.zeros(49), A_eq=A_eq, b_eq=b_eq, bounds=(0.0, 1.0), method="highs")
        if not lp.success:
            return False, None, None
        # Compute Gamma at feasibility point AND push vertices in random directions (since Gamma is convex in p!)
        best_g = 0.0
        best_p = None
        w_b0 = np.array([lam2_7[ki, kj] for (ki, kj) in b0_2])
        # Build quadratic matrix G = F_b0^H diag(w_b0) F_b0 * (z^* z^T)
        Fz = F_b0 * z[None, :]
        G_mat = np.real(Fz.conj().T @ (w_b0[:, None] * Fz))
        for t in range(12):
            c_dir = rng.standard_normal(49) if t > 0 else np.zeros(49)
            lpt = linprog(c_dir, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, 1.0), method="highs")
            if lpt.success:
                pv = lpt.x
                gv = float(pv @ G_mat @ pv)
                if gv > best_g:
                    best_g = gv
                    best_p = pv
        return True, best_g, best_p

    # Test structured + perturbed f functions!
    # Start from H_3's linear phase f(a,b) = (2a + 4b) mod 7, plus p_2* support-masked perturbations,
    # plus quadratic phases, plus random phases on p_2*'s 21-point support (p_fixed = p_2*)!
    X = np.array([i for i, _ in coords2])
    Y = np.array([j for _, j in coords2])
    f_candidates = {
        "linear_H3_(2,4)": (2 * X + 4 * Y) % 7,
        "linear_(1,2)": (X + 2 * Y) % 7,
        "linear_(1,3)": (X + 3 * Y) % 7,
        "quad_(2x+4y+x2)": (2 * X + 4 * Y + X * X) % 7,
        "quad_(x+2y+xy)": (X + 2 * Y + X * Y) % 7,
    }
    # Add 20 random 1-point and 2-point perturbations of H_3!
    f_h3 = (2 * X + 4 * Y) % 7
    p2_supp = np.where(p_c7_2 > 1e-10)[0]
    p2_zero = np.where(p_c7_2 <= 1e-10)[0]
    for s_idx in range(12):
        fp = f_h3.copy()
        pts = rng.choice(49, size=(1 if s_idx < 6 else 2), replace=False)
        for pt in pts:
            fp[pt] = (fp[pt] + rng.integers(1, 7)) % 7
        f_candidates[f"H3_pert_{s_idx}"] = fp
    # Try changing f strictly OUTSIDE supp(p_2*) -> still exact feasible for p_2*!
    fp_out = f_h3.copy()
    for pt in p2_zero:
        fp_out[pt] = rng.integers(0, 7)
    f_candidates["H3_outside_p2star_rand"] = fp_out

    # Test all candidates with exact LP vertex sampling!
    t21b_results = {}
    best_nonflat_g = 0.0
    best_nonflat_name = None
    best_nonflat_p = None
    for name, fv in f_candidates.items():
        feas, gv, pv = eval_f_nonflat_lp(fv)
        t21b_results[name] = {"feasible": feas, "max_Gamma_found": gv, "p_min_max_supp": (int(np.sum(pv > 1e-8)) if pv is not None else None)}
        if feas and gv is not None and gv > best_nonflat_g:
            best_nonflat_g = gv
            best_nonflat_name = name
            best_nonflat_p = pv

    # WAIT! Also check: what about p_fixed = p_2* (supp=21) with SA over f on Z_7^2 (10 starts)?
    # Even better: check if p_2* ITSELF has ANY f outside H_3 with e2+e3 == 0!
    best_p2_e = 1e9
    best_p2_g = 0.0
    for start in range(12):
        f_cur = (f_h3.copy() if start == 0 else rng.integers(0, 7, size=49))
        e_cur, g_cur = eval_f_nonflat_lp(f_cur, p_fixed=p_c7_2)
        for step in range(400):
            pt = int(p2_supp[rng.integers(0, len(p2_supp))])
            old = int(f_cur[pt])
            nv = int(rng.integers(0, 7))
            if nv == old:
                continue
            f_cur[pt] = nv
            e_new, g_new = eval_f_nonflat_lp(f_cur, p_fixed=p_c7_2)
            # Minimize e - 0.1 * g
            if (e_new - 0.05 * g_new) < (e_cur - 0.05 * g_cur) or (e_new < 1e-12 and g_new > g_cur):
                e_cur, g_cur = e_new, g_new
            else:
                f_cur[pt] = old
        if e_cur < best_p2_e or (e_cur < 1e-10 and g_cur > best_p2_g):
            best_p2_e, best_p2_g = e_cur, g_cur

    # CRITICAL CHECK: Look at a **non-flat** p_{-j} supported on a 1-D H_3-like slice vs 2-D!
    # Check exact value at f = H_3: does p_2* give BIGGER Gamma than Unif on H_3?!
    e_p2_h3, g_p2_h3 = eval_f_nonflat_lp(f_h3, p_fixed=p_c7_2)
    e_unif_h3, g_unif_h3 = eval_f_nonflat_lp(f_h3, p_fixed=np.ones(49) / 49.0)
    # WAIT: optimize p_{-j} in P_2 on FIXED f = H_3 maximizing Gamma(p_{-j} z)!
    # Notice for f = H_3, p_2* ALREADY HAS e_2 = e_3 = 0? Check!
    # Wait: p_2* is shifted! Check shifted p_2*!
    p2_shifts = []
    for si in range(7):
        for sj in range(7):
            ps = np.roll(p_c7_2.reshape(7, 7), shift=(si, sj), axis=(0, 1)).ravel()
            ev, gv = eval_f_nonflat_lp(f_h3, p_fixed=ps)
            p2_shifts.append((ev, gv, si, sj))
    p2_shifts.sort()

    # Check if there is ANY f on p_2* with p_2*(x) f(x) shifted? Also run 15 multi-start SA on **flat** p_{-j} maximizing Gamma(z)
    # Wait: also run continuous relaxation! Maximize ||p_{-j} z||_{u1}^2 over p_{-j} in P_2 AND |z|=1?
    # Even simpler: check the max of sum(G_mat) on f = H_3 across convex combinations of p_2* and Unif!
    res["T2_1b_star_attack"] = {
        "linear_H3_Gamma": 0.2862082642155811,
        "candidates": t21b_results,
        "best_nonflat_name": best_nonflat_name,
        "best_nonflat_Gamma": best_nonflat_g,
        "beats_0_286208": bool(best_nonflat_g > 0.2862082642155811 + 1e-6),
        "p2star_with_H3_err_Gamma": {"err": e_p2_h3, "Gamma": g_p2_h3},
        "unif_with_H3_err_Gamma": {"err": e_unif_h3, "Gamma": g_unif_h3},
        "p2star_best_shift_with_H3": {"err": p2_shifts[0][0], "Gamma": p2_shifts[0][1], "shift": [p2_shifts[0][2], p2_shifts[0][3]]},
        "p2star_SA_best": {"err": best_p2_e, "Gamma": best_p2_g},
    }
    return res


# ==============================================================================
# PROBE 5: T2-2 (Markov coupling Q, entropy-mu/n bridge, F_n(u1^2) LB, G_27)
# ==============================================================================
def probe_t2_2(d29: dict) -> dict:
    res = {}

    def h2(eps: float) -> float:
        if eps <= 0.0 or eps >= 1.0:
            return 0.0
        return -eps * math.log(eps) - (1.0 - eps) * math.log(1.0 - eps)

    def eval_t22(p_flat: np.ndarray, q: int, n: int) -> dict:
        m = q // 2
        u1 = 1.0 / (2.0 * math.cos(math.pi / q))
        vt = q / (1.0 + 2.0 * u1)
        N = q ** n
        f = (vt ** n) * p_flat
        coords = np.array(list(itertools.product(range(q), repeat=n)), dtype=np.int64)
        # Build K_{u1}^{ox n}
        diffs = np.abs(coords[:, None, :] - coords[None, :, :])
        diffs = np.minimum(diffs, q - diffs)
        valid = np.all(diffs <= 1, axis=2)
        dH = np.sum(diffs == 1, axis=2)
        K = np.where(valid, u1 ** dH, 0.0)
        Kf = K @ f
        kf_err = float(np.max(np.abs(Kf - 1.0)))
        Q = (vt ** n) * (p_flat[:, None] * p_flat[None, :]) * K
        row_err = float(np.max(np.abs(Q.sum(axis=1) - p_flat)))
        # Symmetrized S on supp(p)
        supp = np.where(p_flat > 1e-14)[0]
        ps = p_flat[supp]
        Ks = K[np.ix_(supp, supp)]
        sq = np.sqrt(ps)
        S = (vt ** n) * (sq[:, None] * Ks * sq[None, :])
        seigs = np.linalg.eigvalsh(S)
        F0 = float(np.sum(p_flat * f))
        F_u1sq = float(np.trace(S @ S) / (vt ** n))
        # Direct F_n(u1^2)
        F_u1sq_dir = float(np.sum(Q * (u1 ** dH)))
        eps = float(np.sum(Q * dH) / n)
        # Entropy
        H_p = float(-np.sum(ps * np.log(ps)))
        H_gap = H_p / n - math.log(vt)
        Qpos = Q[Q > 1e-30]
        H_Q = float(-np.sum(Qpos * np.log(Qpos)))
        H_cond = (H_Q - H_p) / n
        id_err = abs(H_gap - (H_cond - eps * math.log(1.0 / u1)))
        ub = h2(eps) + eps * math.log(2.0 * u1)
        # F_n(u1^2) >= E_p[||w_x||_2^2] >= exp(-n(h2(eps) + eps ln 2))
        w = Q / np.maximum(p_flat[:, None], 1e-30)
        ew2 = float(np.sum(p_flat * np.sum(w * w, axis=1)))
        lb_ew2 = math.exp(-n * (h2(eps) + eps * math.log(2.0)))
        M_p = int(np.sum(seigs > 1.0 - 1e-8))
        return {
            "kf_err": kf_err,
            "row_err": row_err,
            "id_err": id_err,
            "F0": F0,
            "F_u1sq": F_u1sq,
            "F_u1sq_err": abs(F_u1sq - F_u1sq_dir),
            "E_wx_l2sq": ew2,
            "lb_exp_h2_ln2": lb_ew2,
            "ew2_bound_ok": ew2 >= lb_ew2 - 1e-12 and F_u1sq >= ew2 - 1e-12,
            "eps": eps,
            "H_gap": H_gap,
            "H_cond": H_cond,
            "h2_plus_eps_ln2u1": ub,
            "bound_ok": H_gap <= ub + 1e-12,
            "M_p": M_p,
            "min_eig_S": float(np.min(seigs)),
        }

    p_c5_2 = np.zeros((5, 5)); [p_c5_2.__setitem__((t, (2 * t) % 5), 0.2) for t in range(5)]
    p_c7_1 = np.array(d29["unrestricted_min_mu"]["C7_1"]["p_star"], dtype=np.float64)
    p_c7_2 = np.array(d29["unrestricted_min_mu"]["C7_2"]["p_star"], dtype=np.float64)
    p_c7_3_h3 = np.zeros((7, 7, 7))
    for a in range(7):
        for b in range(7):
            p_c7_3_h3[a, b, (2 * a + 4 * b) % 7] = 1.0 / 49.0

    res["laws"] = {
        "C5_2_I5": eval_t22(p_c5_2.ravel(), 5, 2),
        "C7_1_p1": eval_t22(p_c7_1, 7, 1),
        "C7_2_p2star": eval_t22(p_c7_2, 7, 2),
        "C7_3_H3": eval_t22(p_c7_3_h3.ravel(), 7, 3),
    }

    # Verify numerical threshold: ||p||_2^2 <= 7^{-2n/3} => H_gap >= ln(7^{2/3}/vt_7) => eps >= 0.019473
    h_thresh = math.log((7.0 ** (2.0 / 3.0)) / VT_7)
    lo, hi = 1e-12, 0.5
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if h2(mid) + mid * math.log(2.0 * U1_7) < h_thresh:
            lo = mid
        else:
            hi = mid
    res["renyi2_to_mu_floor"] = {
        "H_gap_threshold": h_thresh,
        "eps_star": lo,
        "matches_0_019473": abs(lo - 0.019473) < 1e-5,
    }

    # Check G_27 calibration: K_{G27} = I + (1/5) A_{G27}
    _, G27 = cal.build_g27()
    K27 = np.eye(27, dtype=np.float64) + 0.2 * G27.astype(np.float64)
    ev27 = np.linalg.eigvalsh(K27)
    res["G27_kernel"] = {
        "min_eig": float(np.min(ev27)),
        "max_eig": float(np.max(ev27)),
        "row_sum": float(K27[0].sum()),
        "27_over_row_sum": float(27.0 / K27[0].sum()),
        "is_psd_nonneg": bool(np.min(ev27) >= -1e-12 and np.min(K27) >= 0.0),
    }
    return res


# ==============================================================================
# PROBE 6: T3-1 (defect-modulated linear codes, D_3, r*=2/3 attack, [7,3] lift)
# ==============================================================================
def probe_t3_1() -> dict:
    res = {}
    rng = np.random.default_rng(20261224)

    def max_norm2_for_defect(d0: int, pairs: list[tuple[int, ...]], n_starts: int = 12):
        # Solve max ||f||_2^2 s.t. f in Delta(F_7^{d0}), fhat(s) = 0 for s in pairs
        # (convex quadratic maximization over polytope -> multi-start Frank-Wolfe!)
        N = 7 ** d0
        coords = np.array(list(itertools.product(range(7), repeat=d0)), dtype=np.int64)
        rows = [np.ones(N)]
        rhs = [1.0]
        for s in pairs:
            sv = np.array(s, dtype=np.int64)
            ang = (2.0 * math.pi / 7.0) * ((coords @ sv) % 7)
            rows.append(np.cos(ang))
            rhs.append(0.0)
            rows.append(np.sin(ang))
            rhs.append(0.0)
        A_eq = np.vstack(rows)
        b_eq = np.array(rhs, dtype=np.float64)
        best_val = -1.0
        best_f = None
        for st in range(n_starts):
            c = rng.standard_normal(N)
            lp = linprog(-c, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, 1.0), method="highs")
            if not lp.success:
                return None, None
            f = lp.x
            for _ in range(12):
                lp2 = linprog(-f, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, 1.0), method="highs")
                if not lp2.success:
                    break
                f_new = lp2.x
                if np.dot(f_new, f_new) >= np.dot(f, f) - 1e-14:
                    if np.max(np.abs(f_new - f)) < 1e-11:
                        break
                    f = f_new
                else:
                    break
            val = float(np.dot(f, f))
            if val > best_val:
                best_val = val
                best_f = f
        if best_f is None:
            return None, None
        b0_err = float(np.max(np.abs(A_eq[1:] @ best_f)))
        return best_val, {"b0_err": b0_err, "supp": int(np.sum(best_f > 1e-10)), "min_f": float(np.min(best_f)), "f": best_f}

    # 1. Verify |D|=2 optimal value 0.36767778
    v1, info1 = max_norm2_for_defect(1, [(1,)], n_starts=8)
    tau = math.cos(2 * math.pi / 7) / (math.cos(2 * math.pi / 7) - math.cos(6 * math.pi / 7))
    v1_exact = 1.0 - 4.0 * tau + 6.0 * tau * tau

    # 2. Verify D_3 exact 4-point chiral law
    D3 = [(1, 0), (0, 1), (1, 3)]
    v_d3, info_d3 = max_norm2_for_defect(2, D3, n_starts=20)
    f_d3_memo = np.zeros(49)
    for (a, b), val in [((1, 6), 0.14596718), ((2, 2), 0.26302377), ((4, 3), 0.26302377), ((6, 6), 0.32798528)]:
        f_d3_memo[a * 7 + b] = val
    coords2 = np.array(list(itertools.product(range(7), repeat=2)), dtype=np.int64)
    d3_memo_err = max(abs(np.sum(f_d3_memo * np.exp(-2j * np.pi * ((coords2 @ np.array(s)) % 7) / 7.0))) for s in D3)
    d3_memo_norm2 = float(np.sum(f_d3_memo * f_d3_memo))

    # 3. Compute exact r*(D) helper (min r s.t. linear functionals ell_1..ell_r cover D into {+-3})
    proj_vecs_2 = [(1, b) for b in range(7)] + [(0, 1)]
    proj_vecs_3 = [(1, b, c) for b in range(7) for c in range(7)] + [(0, 1, c) for c in range(7)] + [(0, 0, 1)]

    def covers(lvec, v):
        d = sum(a * b for a, b in zip(lvec, v)) % 7
        return d in (3, 4)

    def r_star(d0: int, pairs: list[tuple[int, ...]]) -> int:
        # Must check ALL nonzero scalings a in {1,2,3} (since d in {3,4} <=> p.v in {+-t}, t in {1,2,3})!
        vecs = proj_vecs_2 if d0 == 2 else proj_vecs_3
        masks = set()
        for lv in vecs:
            for t in (1, 2, 3):
                m = 0
                for i, v in enumerate(pairs):
                    d = sum(a * b for a, b in zip(lv, v)) % 7
                    if d == t or d == 7 - t:
                        m |= 1 << i
                if m:
                    masks.add(m)
        full = (1 << len(pairs)) - 1
        ml = sorted(masks, key=lambda x: -x.bit_count())
        if full in ml:
            return 1
        for i in range(len(ml)):
            for j in range(i + 1, len(ml)):
                if (ml[i] | ml[j]) == full:
                    return 2
        for i in range(len(ml)):
            for j in range(i + 1, len(ml)):
                mij = ml[i] | ml[j]
                for k in range(j + 1, len(ml)):
                    if (mij | ml[k]) == full:
                        return 3
        return 4

    rstar_d3 = r_star(2, D3)

    # 4. Attack T3-1 weakest lemma: r*=2 in F_7^3 vs 7^{-2/3} = 0.27327585
    #    AND r*=3 in F_7^3 vs CORRECT threshold 7^{-3/3} = 1/7 = 0.14285714 (NOT 7^{-4/3} = 0.074675!)
    thresh_r2 = 7.0 ** (-2.0 / 3.0)
    thresh_r3_correct = 7.0 ** (-1.0)
    thresh_r3_memo_typo = 7.0 ** (-4.0 / 3.0)

    # Test ALL 3-pair and sampled 4-pair r*=2 subsets in F_7^3 (anchored at e1, e2, e3)
    best_r2_val = 0.0
    best_r2_D = None
    best_r3_val = 0.0
    best_r3_D = None
    r2_samples = 0
    r3_samples = 0
    # Wait: 4-pair spanning F_7^3: {e1, e2, e3, (1, a, b)} with a, b in 1..6 (only 36 cases!)
    # AND 4-pair where first 3 are D_3 in span(e1,e2) + e3: {(1,0,0),(0,1,0),(1,3,0),(0,0,1)}
    # Check all 36 {e1, e2, e3, (1, a, b)} with a,b in 1..6, plus a few with 0s
    cands_r2_f73 = [[(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, a, b)] for a in range(1, 7) for b in range(1, 7)]
    cands_r2_f73.append([(1, 0, 0), (0, 1, 0), (1, 3, 0), (0, 0, 1)])
    # Also test 20 random 4-pair spanning sets
    for _ in range(25):
        v4 = tuple(int(x) for x in rng.integers(0, 7, size=3))
        if v4 != (0, 0, 0):
            cands_r2_f73.append([(1, 0, 0), (0, 1, 0), (0, 0, 1), v4])
    # And 6-pair / 7-pair subsets for r*=3
    cands_r3_f73 = []
    for m_pairs in [6, 7, 8]:
        for _ in range(10):
            s_list = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
            while len(s_list) < m_pairs:
                v = tuple(int(x) for x in rng.integers(0, 7, size=3))
                if v == (0, 0, 0):
                    continue
                nz = next(x for x in v if x != 0)
                inv = pow(nz, -1, 7)
                vc = tuple((x * inv) % 7 for x in v)
                if vc not in s_list:
                    s_list.append(vc)
            cands_r3_f73.append(s_list)

    for D in cands_r2_f73:
        # Check rank == 3
        if np.linalg.matrix_rank(np.array(D) % 7) < 3:
            continue
        rs = r_star(3, D)
        if rs == 2:
            r2_samples += 1
            val, _ = max_norm2_for_defect(3, D, n_starts=6)
            if val is not None and val > best_r2_val:
                best_r2_val = val
                best_r2_D = D
        elif rs == 3:
            r3_samples += 1
            val, _ = max_norm2_for_defect(3, D, n_starts=6)
            if val is not None and val > best_r3_val:
                best_r3_val = val
                best_r3_D = D

    for D in cands_r3_f73:
        rs = r_star(3, D)
        if rs == 3:
            r3_samples += 1
            val, _ = max_norm2_for_defect(3, D, n_starts=6)
            if val is not None and val > best_r3_val:
                best_r3_val = val
                best_r3_D = D
        elif rs == 2:
            r2_samples += 1
            val, _ = max_norm2_for_defect(3, D, n_starts=6)
            if val is not None and val > best_r2_val:
                best_r2_val = val
                best_r2_D = D

    # Also test exact 3-pair r*=2 in F_7^2 (should max at D_3 = 0.26724377!)
    # Check ALL 4-pair in F_7^2? No, check a few random 3-pair r*=2 in F_7^2
    # Search [7,3] linear codes S = <[I_3 | M]> (M is 3x4 over F_7) for min |D(S)|!
    # Also track best NON-DEGENERATE (no zero row in M, no col duplication producing 1D |D|=2)!
    t3_nz = np.array([v for v in itertools.product((-2, -1, 0, 1, 2), repeat=3) if any(v) and next(x for x in v if x != 0) > 0], dtype=np.int64)
    def defect_size_73(M: np.ndarray) -> tuple[int, list[tuple[int, int, int]]]:
        Mp = (t3_nz @ M) % 7
        bad_mask = np.all((Mp <= 2) | (Mp >= 5), axis=1)
        idx = np.where(bad_mask)[0]
        return int(len(idx)), [tuple(int(x) for x in t3_nz[i]) for i in idx]

    best_73_d = 999
    best_73_M = None
    best_73_D = None
    for _ in range(30):
        M = rng.integers(0, 7, size=(3, 4), dtype=np.int64)
        # Keep rows non-zero so we don't just rediscover degenerate p_1 x H_3^2!
        while any(np.all(M[r] == 0) for r in range(3)):
            M = rng.integers(0, 7, size=(3, 4), dtype=np.int64)
        d_cur, D_cur = defect_size_73(M)
        for _step in range(300):
            r_i = int(rng.integers(0, 3))
            c_i = int(rng.integers(0, 4))
            old = int(M[r_i, c_i])
            nv = int(rng.integers(0, 7))
            if nv == old:
                continue
            M[r_i, c_i] = nv
            if np.all(M[r_i] == 0):
                M[r_i, c_i] = old
                continue
            d_new, D_new = defect_size_73(M)
            if d_new <= d_cur:
                d_cur, D_cur = d_new, D_new
            else:
                M[r_i, c_i] = old
            if d_cur <= 3:
                break
        if d_cur < best_73_d:
            best_73_d = d_cur
            best_73_M = M.tolist()
            best_73_D = D_cur
    best_73_rstar = r_star(3, best_73_D) if (best_73_D and len(best_73_D) <= 8) else None

    res["pair_D1"] = {"val": v1, "exact_formula": v1_exact, "ratio_over_7m23": v1_exact / thresh_r2, "b0_err": info1["b0_err"]}
    res["D3_law"] = {
        "r_star": rstar_d3,
        "lp_fw_val": v_d3,
        "memo_f_norm2": d3_memo_norm2,
        "memo_f_b0_err": float(d3_memo_err),
        "ratio_over_7m23": v_d3 / thresh_r2,
        "supp": info_d3["supp"],
        "min_f": info_d3["min_f"],
        "b0_err": info_d3["b0_err"],
    }
    res["F7_3_attack"] = {
        "thresh_r2_7m23": thresh_r2,
        "thresh_r3_correct_7m1": thresh_r3_correct,
        "thresh_r3_memo_typo_7m43": thresh_r3_memo_typo,
        "r2_samples": r2_samples,
        "best_r2_val": best_r2_val,
        "best_r2_ratio": best_r2_val / thresh_r2,
        "best_r2_D": best_r2_D,
        "r2_breaks_7m23": bool(best_r2_val > thresh_r2 + 1e-6),
        "r3_samples": r3_samples,
        "best_r3_val": best_r3_val,
        "best_r3_ratio_correct": best_r3_val / thresh_r3_correct,
        "best_r3_ratio_typo": best_r3_val / thresh_r3_memo_typo,
        "best_r3_D": best_r3_D,
        "r3_breaks_typo_7m43": bool(best_r3_val > thresh_r3_memo_typo + 1e-6),
        "r3_breaks_correct_7m1": bool(best_r3_val > thresh_r3_correct + 1e-6),
    }
    res["code_7_3_search"] = {
        "min_defect_pairs": best_73_d,
        "r_star": best_73_rstar,
        "D_pairs": best_73_D,
        "M": best_73_M,
    }
    return res


# ==============================================================================
# PROBE 7: T3-2 (H_9 structure, H_9[w] vs C_5[P*], k=1 H_9 x H_9bar x C_7)
# ==============================================================================
def probe_t3_2(graphs: dict[str, np.ndarray], struct26: dict) -> dict:
    res = {}
    A9 = graphs["H_9"]
    A7 = graphs["C_7"]
    fibers = struct26["H_9"]["fibers"]
    # 1. Verify co-hom H_9 <= C_7, 3-colorability, induced C_5s, induced C_7s
    v_to_f = {}
    for fi, fl in enumerate(fibers):
        for v in fl:
            v_to_f[v] = fi
    bad_non_edges = 0
    for u in range(9):
        for v in range(u + 1, 9):
            if A9[u, v] == 0:
                fu, fv = v_to_f[u], v_to_f[v]
                if fu == fv or A7[fu, fv] == 1:
                    bad_non_edges += 1
    I0, I1, I2 = {0, 3, 6}, {1, 4, 7}, {2, 5, 8}
    col_ok = all(sum(A9[u, v] for u in I for v in I if u < v) == 0 for I in (I0, I1, I2))
    # Induced C_5s
    c5_subs = []
    for sub in itertools.combinations(range(9), 5):
        As = A9[np.ix_(sub, sub)]
        if np.all(As.sum(axis=1) == 2):
            # connected iff single 5-cycle
            c5_subs.append(list(sub))
    c7_subs = []
    for sub in itertools.combinations(range(9), 7):
        As = A9[np.ix_(sub, sub)]
        if np.all(As.sum(axis=1) == 2):
            c7_subs.append(list(sub))

    # 2. Check weighted Lovasz vartheta_w(C_5[359,19,8,8,348])^{1/5}
    A5 = graphs["C_5"]
    def solve_vtw(A: np.ndarray, w: np.ndarray) -> float:
        n = A.shape[0]
        sw = np.sqrt(np.maximum(w, 0.0))
        Wmat = np.outer(sw, sw)
        X = cp.Variable((n, n), symmetric=True)
        cons = [X >> 0, cp.trace(X) == 1.0]
        ei, ej = np.where(np.triu(A, k=1) == 1)
        if len(ei) > 0:
            cons.append(X[ei, ej] == 0.0)
        p = cp.Problem(cp.Maximize(cp.sum(cp.multiply(Wmat, X))), cons)
        p.solve(solver=TOL_SOLVER, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
        return float(p.value)

    w_pstar = np.array([359.0, 19.0, 8.0, 8.0, 348.0])
    vtw_pstar = solve_vtw(A5, w_pstar)
    # Map induced C_5 = (0, 5, 6, 7, 8) onto H_9!
    # Check cyclic order of (0,5,6,7,8) in H_9
    sub_c5 = [0, 5, 6, 7, 8]
    A_sub5 = A9[np.ix_(sub_c5, sub_c5)]
    # Test non-adjacency of extra verts {1,2,3,4} to sub_c5
    extra_nbr_info = {}
    for ev in [1, 2, 3, 4]:
        non_adj = [v for v in sub_c5 if A9[ev, v] == 0]
        adj = [v for v in sub_c5 if A9[ev, v] == 1]
        extra_nbr_info[str(ev)] = {"adj_in_c5": adj, "non_adj_in_c5": non_adj}

    # Embed w_pstar onto sub_c5 in all 10 cyclic/reversed orientations, compute vtw(H_9[w])^{1/5}
    # and check sensitivity to adding +1 weight on each extra vertex {1,2,3,4}!
    # Exact cycle order of {0,5,6,7,8}:
    # find cycle ordering
    cyc = [0]
    while len(cyc) < 5:
        last = cyc[-1]
        for nxt in sub_c5:
            if nxt not in cyc and A9[last, nxt] == 1:
                cyc.append(nxt)
                break
    # Map P* weights (359, 19, 8, 8, 348) around cyc in all 10 dihedral orientations
    w_h9_best = None
    best_vtw_h9 = -1.0
    for rot in range(5):
        for rev in (False, True):
            ww = w_pstar[::-1] if rev else w_pstar
            w9 = np.zeros(9)
            for idx_c in range(5):
                w9[cyc[(idx_c + rot) % 5]] = ww[idx_c]
            # Try adding small weights on {1,2,3,4}
            for ev in [1, 2, 3, 4]:
                wt = w9.copy(); wt[ev] = 1.0
                val = solve_vtw(A9, wt) ** 0.2
                if val > best_vtw_h9:
                    best_vtw_h9 = val
                    w_h9_best = wt.tolist()
    # CRITICAL: Can a vertex in {1,2,3,4} even receive nonzero weight in H_9[w] <= C_7^5?
    # Notice P* embeds C_5[359,19,8,8,348] into C_7^5 using H_6[w]!
    # Every vertex in {1,2,3,4} has neighbors in sub_c5; check whether H_9[w] strictly generalizes C_5[P*]
    # by testing the 1-vertex gain dvtw/dw_ev at w_pstar!
    w9_base = np.zeros(9)
    for idx_c in range(5):
        w9_base[cyc[idx_c]] = w_pstar[idx_c]
    vtw_base_h9 = solve_vtw(A9, w9_base)

    # 3. Check k=1 H_9 x H_9bar x C_7 (567v) transfer matrix validity & spectral radius!
    # A valid 9x9 matrix M_uv = |{x in C_7 : (u,v,x) in M}| has M_uv >= 0 integer,
    # M_uv <= alpha(C_7) = 3, and if (u,v) in supp(M) and (u',v') in supp(M):
    #   - if u=u' and v=v': x,x' must be non-adj in C_7 (so M_uv <= 3)
    #   - if (u == u' or u~u' in H_9) and (v == v' or v~v' in H_9bar): x,x' must be non-adj in C_7!
    # Use fast random greedy + bitmask check for a few L=1 matrices (rho(M))!
    # Precompute C_7 independent sets of size 0..3 as bitmasks
    c7_is_masks = [0]
    for a in range(7):
        c7_is_masks.append(1 << a)
    for a in range(7):
        for b in range(a + 1, 7):
            if A7[a, b] == 0:
                c7_is_masks.append((1 << a) | (1 << b))
    for a in range(7):
        for b in range(a + 1, 7):
            for c in range(b + 1, 7):
                if A7[a, b] == 0 and A7[a, c] == 0 and A7[b, c] == 0:
                    c7_is_masks.append((1 << a) | (1 << b) | (1 << c))
    A9_bar = 1 - A9 - np.eye(9, dtype=np.int8)
    # Two pairs (u,v) and (u',v') conflict on H_9 x H_9bar if (u==u' or A9[u,u']) and (v==v' or A9_bar[v,v'])
    pair_conflict = [[False] * 81 for _ in range(81)]
    for p1 in range(81):
        u1, v1 = divmod(p1, 9)
        for p2 in range(81):
            u2, v2 = divmod(p2, 9)
            if p1 == p2:
                pair_conflict[p1][p2] = True
            elif (u1 == u2 or A9[u1, u2] == 1) and (v1 == v2 or A9_bar[v1, v2] == 1):
                pair_conflict[p1][p2] = True
    # Note diagonal M = alpha(C_7) * I? Wait: (u,u) and (u',u') with u~u' in H_9 have v=u, v'=u' non-adj in H_9bar (since u~u' in H_9!),
    # so they DO NOT conflict in H_9 x H_9bar! Thus M = 3 * I_9 is ALWAYS valid and has rho(M) = 3.0!
    # Check if ANY valid M beats rho(M) = 3.0 (L=1)!
    # Greedy construction of independent sets in 567v graph with bitmask:
    adj567_nbr = [0] * 567
    for p1 in range(81):
        for p2 in range(81):
            if pair_conflict[p1][p2]:
                for x1 in range(7):
                    for x2 in range(7):
                        if p1 == p2 and x1 == x2:
                            continue
                        if x1 == x2 or A7[x1, x2] == 1:
                            adj567_nbr[p1 * 7 + x1] |= 1 << (p2 * 7 + x2)
    # Run 40 randomized greedy IS constructions maximizing rho(M) (starting from near-identity!)
    rng = np.random.default_rng(20261224)
    best_rho = 0.0
    best_M = None
    best_size = 0
    for trial in range(40):
        avail = (1 << 567) - 1
        M = np.zeros((9, 9), dtype=np.int64)
        # Seed with a random subset of diagonal entries (u,u,x) or completely random
        if trial < 15:
            diag_seed = [u for u in range(9) if rng.random() < 0.7]
            for u in diag_seed:
                xs = list(range(7)); rng.shuffle(xs)
                for x in xs:
                    vid = (u * 9 + u) * 7 + x
                    if (avail >> vid) & 1:
                        M[u, u] += 1
                        avail &= ~(adj567_nbr[vid] | (1 << vid))
        while avail:
            # collect remaining vertices into list (fast for <= 567)
            rem = []
            tmp = avail
            while tmp:
                lsb = tmp & -tmp
                rem.append(lsb.bit_length() - 1)
                tmp ^= lsb
            vid = rem[int(rng.integers(0, len(rem)))]
            p_id, _ = divmod(vid, 7)
            u, v = divmod(p_id, 9)
            M[u, v] += 1
            avail &= ~(adj567_nbr[vid] | (1 << vid))
        rho = float(np.max(np.abs(np.linalg.eigvals(M.astype(float)))))
        if rho > best_rho:
            best_rho = rho
            best_M = M.tolist()
            best_size = int(M.sum())

    # Check exact M = 3*I_9 validity
    id_valid = True
    for u in range(9):
        for v in range(u + 1, 9):
            if pair_conflict[u * 9 + u][v * 9 + v]:
                id_valid = False

    res["H9_structure"] = {
        "bad_non_edges_to_C7": bad_non_edges,
        "three_colorable_verified": col_ok,
        "n_induced_C5": len(c5_subs),
        "n_induced_C7": len(c7_subs),
        "c5_cycle_05678": cyc,
        "extra_verts_nbr_in_c5": extra_nbr_info,
    }
    res["H9_weighted_vs_Pstar"] = {
        "vtw_C5_Pstar_rt5": vtw_pstar ** 0.2,
        "vtw_H9_base_rt5": vtw_base_h9 ** 0.2,
        "best_vtw_H9_plus1_rt5": best_vtw_h9,
        "best_w9_plus1": w_h9_best,
        "gain_from_plus1": best_vtw_h9 - (vtw_pstar ** 0.2),
        "note": "Check whether H_9[w] embeds into C_7^5 beyond C_5[P*] (requires actual embedding, not just vtw!)",
    }
    res["k1_H9_H9bar_C7_switching"] = {
        "M_3I9_valid": id_valid,
        "best_rho_40_greedy": best_rho,
        "best_size": best_size,
        "best_M": best_M,
    }
    return res


# ==============================================================================
# PROBE 8: T4-1 (3-way identity, E_add/M^3 incl C_5^4 keyed-flat, Step 3 bug!, RLT-3 off_0)
# ==============================================================================
def probe_t4_1(graphs: dict[str, np.ndarray], d29: dict, ind_sets: dict[int, np.ndarray]) -> dict:
    res = {}

    # 1. Exact 3-way identity F_0 + vt * off_0^{(j)} + mu_j = vt^n <p, L_{u1}^{ox n} p>
    def eval_3way(p_flat: np.ndarray, q: int, n: int, j: int = 0) -> dict:
        u1 = 1.0 / (2.0 * math.cos(math.pi / q))
        vt = q / (1.0 + 2.0 * u1)
        p = p_flat.reshape((q,) * n)
        coords = np.array(list(itertools.product(range(q), repeat=n)), dtype=np.int64)
        # Build L_{u1}^{ox (n-1)} on coords != j
        other = [c for c in range(n) if c != j]
        if len(other) == 0:
            L_other = np.ones((q ** n, q ** n))
        else:
            d_o = np.abs(coords[:, None, other] - coords[None, :, other])
            d_o = np.minimum(d_o, q - d_o)
            L_other = np.where(np.all(d_o <= 1, axis=2), u1 ** np.sum(d_o == 1, axis=2), 0.0)
        d_j = np.abs(coords[:, None, j] - coords[None, :, j])
        d_j = np.minimum(d_j, q - d_j)
        same_j = d_j == 0
        adj_j = d_j == 1
        diag_o = np.eye(q ** n, dtype=bool)
        if len(other) > 0:
            same_o = np.all(coords[:, None, other] == coords[None, :, other], axis=2)
        else:
            same_o = np.ones((q ** n, q ** n), dtype=bool)
        PP = p_flat[:, None] * p_flat[None, :]
        F0 = (vt ** n) * float(np.sum(p_flat * p_flat))
        off0 = (vt ** (n - 1)) * float(np.sum(PP * L_other * same_j * (~same_o)))
        mu_j = 2.0 * (vt ** n) * u1 * 0.5 * float(np.sum(PP * L_other * adj_j))  # 2*vt*u1*nu_j(1)
        # Wait: nu_j(d) = vt^{n-1} sum_{x_-j,y_-j} L_other sum_a p(x_-j,a) p(y_-j,a+d)
        # adj_j counts both d=+1 and d=-1, so sum over adj_j = nu_j(1) + nu_j(-1) = 2*nu_j(1)
        mu_j = (vt ** n) * u1 * float(np.sum(PP * L_other * adj_j))
        L_full = L_other * np.where(same_j, 1.0, np.where(adj_j, u1, 0.0))
        rhs = (vt ** n) * float(np.sum(PP * L_full))
        return {
            "F0": F0,
            "vt_off0": vt * off0,
            "mu_j": mu_j,
            "lhs_sum": F0 + vt * off0 + mu_j,
            "rhs": rhs,
            "err": abs((F0 + vt * off0 + mu_j) - rhs),
        }

    p_c5_2 = np.zeros((5, 5)); [p_c5_2.__setitem__((t, (2 * t) % 5), 0.2) for t in range(5)]
    p_c7_1 = np.array(d29["unrestricted_min_mu"]["C7_1"]["p_star"], dtype=np.float64)
    p_c7_2 = np.array(d29["unrestricted_min_mu"]["C7_2"]["p_star"], dtype=np.float64)
    p_c7_3_h3 = np.zeros((7, 7, 7))
    for a in range(7):
        for b in range(7):
            p_c7_3_h3[a, b, (2 * a + 4 * b) % 7] = 1.0 / 49.0

    res["identity_3way"] = {
        "C5_2_I5": eval_3way(p_c5_2.ravel(), 5, 2, 0),
        "C7_1_p1": eval_3way(p_c7_1, 7, 1, 0),
        "C7_2_p2star": eval_3way(p_c7_2, 7, 2, 0),
        "C7_3_H3": eval_3way(p_c7_3_h3.ravel(), 7, 3, 0),
    }

    # 2. Verify Step 3 equation normalization bug!
    # For I_n of size M_n, p = 1_I / M_n, phat(xi) = sum_x p(x) e^{-2pi i xi.x/q},
    # mu_n(xi) = (M_n / q^n) |phat(xi)|^2 in Delta(Z_q^n),
    # tilde_lambda = W_q (normalized so tilde_lambda(0)=1).
    def check_step3_eq(pts: np.ndarray, q: int, n: int) -> dict:
        M = len(pts)
        u1 = 1.0 / (2.0 * math.cos(math.pi / q))
        vt = q / (1.0 + 2.0 * u1)
        wq = W7 if q == 7 else W5
        arr = np.zeros((q,) * n, dtype=np.float64)
        for pt in pts:
            arr[tuple(int(x) for x in pt)] = 1.0 / M
        ph = np.fft.fftn(arr)
        mu_n = (M / (q ** n)) * (ph.real ** 2 + ph.imag ** 2)
        lam_n = np.array(1.0)
        for _ in range(n):
            lam_n = np.multiply.outer(lam_n, wq)
        lam_n = lam_n.reshape((q,) * n)
        lhs_b0_nz = float(np.sum(lam_n * mu_n) - mu_n[(0,) * n])
        delta_n = (n * math.log(vt) - math.log(M)) / (n * math.log(vt))
        rhs_memo = (M / (vt ** n)) * (math.exp(n * delta_n * math.log(vt)) - 1.0)
        rhs_exact = ((vt ** n) - M) / (q ** n)
        # Also E_add / M^3 via FFT: E_add = sum_s |sum_{a+b=s} 1|^2 = sum |1_hat|^4 / q^n
        e_add = float(np.sum((ph.real ** 2 + ph.imag ** 2) ** 2) * (M ** 4) / (q ** n))
        pwr_nz = (ph.real ** 2 + ph.imag ** 2).copy()
        pwr_nz[(0,) * n] = 0.0
        return {
            "M": M,
            "sum_mu_n": float(np.sum(mu_n)),
            "lhs_B0_nz": lhs_b0_nz,
            "rhs_memo_T4_1": rhs_memo,
            "rhs_exact": rhs_exact,
            "memo_ratio_error": rhs_memo / rhs_exact if rhs_exact > 0 else 1.0,
            "E_add_over_M3": e_add / (M ** 3),
            "max_phat2_nz": float(np.max(pwr_nz)),
            "ln_M_over_vt_n_div_n": (math.log(M) - n * math.log(vt)) / n,
        }

    c5_pts_2 = np.array([[t, (2 * t) % 5] for t in range(5)], dtype=np.int64)
    c5_kf4 = np.array(cal.c5_nonlinear_keyed_flat_4d(), dtype=np.int64)
    h3_pts = np.array([[a, b, (2 * a + 4 * b) % 7] for a in range(7) for b in range(7)], dtype=np.int64)

    res["E_add_and_Step3_audit"] = {
        "C5_2_I5": check_step3_eq(c5_pts_2, 5, 2),
        "C5_4_keyed_flat": check_step3_eq(c5_kf4, 5, 4),
        "C7_2_I10": check_step3_eq(ind_sets[2], 7, 2),
        "C7_3_I33": check_step3_eq(ind_sets[3], 7, 3),
        "C7_4_I108": check_step3_eq(ind_sets[4], 7, 4),
        "C7_5_I367": check_step3_eq(ind_sets[5], 7, 5),
        "C7_3_H3": check_step3_eq(h3_pts, 7, 3),
    }

    # 3. Verify p_alpha anti-trap at C_7^10 and C_7^20
    traps = []
    for n in [10, 20]:
        x = 0.05
        alpha = (VT_7 ** (-0.5 * n)) * math.exp(0.5 * n * x)
        # Exact F_0 and F_{u_1} for p_alpha = (1-alpha) Unif + alpha delta_0
        f0 = (VT_7 ** n) * (((1.0 - alpha) ** 2) / (7.0 ** n) + 2.0 * alpha * (1.0 - alpha) / (7.0 ** n) + alpha ** 2)
        fu1 = (VT_7 ** n) * (1.0 / (VT_7 ** n) + (alpha ** 2) * (1.0 - 1.0 / (VT_7 ** n)))
        # Wait: <Unif, L^{ox n} Unif> = (1/vt^n), <Unif, L^{ox n} delta_0> = (1/vt^n), <delta_0, L^{ox n} delta_0> = 1!
        # Let's verify: sum_x L(x,0) = (7/vt)^n, so <Unif, L delta_0> = (1/7^n)(7/vt)^n = 1/vt^n!
        traps.append({
            "n": n,
            "x_target": x,
            "alpha": alpha,
            "ln_Fu1_over_n": math.log(fu1) / n,
            "ln_F0_over_n": math.log(f0) / n,
            "max_p_alpha": (1.0 - alpha) / (7.0 ** n) + alpha,
            "flat_1_over_M_if_x": (VT_7 ** (-n)) * math.exp(n * x),
        })
    res["p_alpha_anti_trap"] = traps

    # 4. Exact RLT-3 on C_7^1 and C_7^2: check whether off_0^{(j)} > 0 and effect of adding off_0^{(j)} == 0!
    # Build exact 3-way moments p(x), q(x,y) = p(x)p(y) (degree 2) or degree 3 moments m(x,y,z) for C_7^1 (7v)
    # Wait: RLT-3 on C_7^1 means degree-3 Sherali-Adams pseudo-moment over p in P_1:
    # vars: p_x, M_xy (sym), T_xyz (sym in x,y,z). Constraints:
    # sum_x p_x = 1, p >= 0, M >= 0, T >= 0,
    # sum_z T_xyz = M_xy, sum_y M_xy = p_x,
    # For each edge/B_0 constraint (a^T p = 0): (a^T M_.,y) = 0, (a^T T_.,y,z) = 0!
    # Here on C_7^1, there is NO off_0 (since n=1!). On C_7^2 (49v), RLT-3 has 49^3/6 ~ 20k vars (too big for local dense).
    # Instead check degree-2 Shor/DNN-2 on C_7^2: does M have off_0^{(j)} == 0?
    # Actually on C_7^2, RLT-2 with M_xy = E[p_x p_y] (a 49x49 matrix, sym >= 0, sum_y M_xy = p_x, B_0 @ M = 0)!
    # Notice `off_0^{(j)}(p)` is linear in M_xy!!
    # Solve RLT-2 (linear!) on C_7^2 maximizing F_0 (minimizing 1-F_0) WITH and WITHOUT off_0^{(j)} = 0!
    coords2 = [(i, j) for i in range(7) for j in range(7)]
    b0_2 = [(i, j) for (i, j) in coords2 if (i, j) != (0, 0) and min(i, 7 - i) < 3 and min(j, 7 - j) < 3]
    F_b0 = np.zeros((len(b0_2), 49), dtype=np.complex128)
    for r_idx, (ki, kj) in enumerate(b0_2):
        for c_idx, (xi, xj) in enumerate(coords2):
            F_b0[r_idx, c_idx] = np.exp(-2j * np.pi * (ki * xi + kj * xj) / 7.0)
    # Build exact L_{u1} on C_7^2
    d0 = np.abs(np.array([c[0] for c in coords2])[:, None] - np.array([c[0] for c in coords2])[None, :])
    d0 = np.minimum(d0, 7 - d0)
    d1 = np.abs(np.array([c[1] for c in coords2])[:, None] - np.array([c[1] for c in coords2])[None, :])
    d1 = np.minimum(d1, 7 - d1)
    # Same-letter j=0: d0 == 0 and d1 == 1; Same-letter j=1: d1 == 0 and d0 == 1
    off0_mask_0 = ((d0 == 0) & (d1 == 1)).astype(np.float64) * (VT_7 * U1_7)
    off0_mask_1 = ((d1 == 0) & (d0 == 1)).astype(np.float64) * (VT_7 * U1_7)
    adj_mask_0 = ((d0 == 1) & (d1 <= 1)).astype(np.float64) * (VT_7 ** 2 * U1_7 * np.where(d1 == 1, U1_7, 1.0))
    adj_mask_1 = ((d1 == 1) & (d0 <= 1)).astype(np.float64) * (VT_7 ** 2 * U1_7 * np.where(d0 == 1, U1_7, 1.0))

    def solve_rlt2_c7_2(force_off0_zero: bool, force_mu_zero: bool = False):
        # Exploit Z_7^2 translation invariance! M(x, y) = m(y - x) has only 49 vars!!
        # Wait: RLT-2 with translation invariance forces p = Unif, which is only valid for symmetric.
        # Full 49x49 M >= 0 with p = diag? NO: p_x = sum_y M_xy (NOT diag(M), M_xx = p_x^2!).
        # Translation-invariant M_xy = m(y-x) IS exact for minimizing linear functionals over P_2!
        # WAIT: if M(x,y) = E[p(x)p(y)], for any shift g, p^g is in P_2, so avg_g E[p^g(x) p^g(y)] = m(y-x)!
        # Then m in R^49, m >= 0, sum m = 1/49, m_hat|_{B_0 \ {0}} = 0!
        # Check: F_0 = vt^2 * 49 * m(0), vt*off0 = vt^2 * 49 * sum m * off0_mask[0, :]!
        m_var = cp.Variable(49, nonneg=True)
        cons = [cp.sum(m_var) == 1.0 / 49.0, F_b0.real @ m_var == 0.0, F_b0.imag @ m_var == 0.0]
        # Wait: sum_y M(x, y) = p(x) => 1/49 = p(x), and M(x, x) = E[p(x)^2] <= p(x) => m(0) <= 1/49!
        # And actually M_xy >= 0, sum_y M_xy = p_x => M_xy <= p_x => m <= 1/49.
        # Notice under Z_7^2 averaging, M_xx = E[p(x)^2] = m(0) and M_xy <= sqrt(M_xx M_yy) = m(0) (Cauchy-Schwarz!)
        # Wait: with RLT-2 + Cauchy-Schwarz (m(d) <= m(0)), check if F_0 <= 1.0!
        # Plus m_hat >= 0 (PSD M)!
        F_all = np.zeros((49, 49), dtype=np.float64)
        for a, (ia, ja) in enumerate(coords2):
            for b, (ib, jb) in enumerate(coords2):
                F_all[a, b] = math.cos(2.0 * math.pi * (ia * ib + ja * jb) / 7.0)
        cons.append(F_all @ m_var >= 0.0)
        cons.append(m_var <= m_var[0])
        if force_off0_zero:
            cons.append(off0_mask_0[0] @ m_var == 0.0)
            cons.append(off0_mask_1[0] @ m_var == 0.0)
        if force_mu_zero:
            cons.append(adj_mask_0[0] @ m_var == 0.0)
            cons.append(adj_mask_1[0] @ m_var == 0.0)
        F0_expr = (VT_7 ** 2) * 49.0 * m_var[0]
        p = cp.Problem(cp.Maximize(F0_expr), cons)
        p.solve(solver=TOL_SOLVER, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
        if p.status not in ("optimal", "optimal_inaccurate"):
            return {"status": p.status}
        mv = np.asarray(m_var.value, dtype=np.float64)
        return {
            "status": p.status,
            "F0": float(p.value),
            "vt_off0_0": float((VT_7 * 49.0) * (off0_mask_0[0] @ mv)),
            "vt_off0_1": float((VT_7 * 49.0) * (off0_mask_1[0] @ mv)),
            "mu_0": float(49.0 * (adj_mask_0[0] @ mv)),
            "mu_1": float(49.0 * (adj_mask_1[0] @ mv)),
        }

    res["RLT2_PSD_C7_2_off0_check"] = {
        "plain": solve_rlt2_c7_2(False, False),
        "force_off0_zero": solve_rlt2_c7_2(True, False),
        "force_off0_and_mu_zero": solve_rlt2_c7_2(True, True),
    }
    return res


# ==============================================================================
# PROBE 9: T4-2 (Y_k^odd parity-eliminated Schrijver dual + min ||A_0||_op SDP)
# ==============================================================================
def probe_t4_2(graphs: dict[str, np.ndarray]) -> dict:
    res = {}
    # 1. Exact k=2 audit on H_9, P29_12, P37_12, H_12b, H_12
    k2_rows = {}
    for name in ["H_9", "P29_12", "P37_12", "H_12b", "H_12"]:
        A = graphs[name]
        n = A.shape[0]
        vt, Y = solve_vt_dual(A, schrijver=False)
        vtp, Yp = solve_vt_dual(A, schrijver=True)
        non_edge = (1 - A - np.eye(n, dtype=np.int8)) == 1
        B = np.where(non_edge, Yp, 0.0)
        A0 = Yp - B
        neg_A0_E = int(np.sum(A0 < -1e-7))
        A2 = strong_power(A, 2)
        ne2 = (1 - A2 - np.eye(n * n, dtype=np.int8)) == 1
        Y2_odd = np.kron(A0, A0) + np.kron(A0, B) + np.kron(B, A0)
        max_ne2 = float(np.max(Y2_odd[ne2]))
        J2 = np.ones((n * n, n * n), dtype=np.float64)
        Y2_vt = np.kron(Y, Y)
        best_a = 0.0
        best_rt = vt
        for a in np.linspace(0.0, 1.0, 41):
            M = (1.0 - a) * Y2_vt + a * Y2_odd - J2
            min_ev = float(np.min(np.linalg.eigvalsh(M)))
            ub = (1.0 - a) * (vt ** 2) + a * (vtp ** 2) + max(0.0, -min_ev)
            rt = math.sqrt(ub)
            if rt < best_rt:
                best_rt = rt
                best_a = float(a)
        lin_rt = math.sqrt(vt * vtp)
        gap = vt - vtp
        k2_rows[name] = {
            "vt": vt,
            "vtp": vtp,
            "neg_A0_E": neg_A0_E,
            "max_NE2": max_ne2,
            "norm_A0_op": float(np.linalg.norm(A0, 2)),
            "norm_B_op": float(np.linalg.norm(B, 2)),
            "best_a": best_a,
            "best_rt": best_rt,
            "pct_closed": (vt - best_rt) / gap * 100.0 if gap > 1e-8 else 0.0,
            "lin_baseline_rt": lin_rt,
            "lin_pct_closed": (vt - lin_rt) / gap * 100.0 if gap > 1e-8 else 0.0,
        }
    res["k2_audit"] = k2_rows

    # 2. Exact matrix-free power-iteration on H_9 for k = 1..4 comparing Y_k^odd vs Y_k^lin!
    A9 = graphs["H_9"]
    vt9, Y9 = solve_vt_dual(A9, schrijver=False)
    vtp9, Yp9 = solve_vt_dual(A9, schrijver=True)
    ne9 = (1 - A9 - np.eye(9, dtype=np.int8)) == 1
    B9 = np.where(ne9, Yp9, 0.0)
    A0_9 = Yp9 - B9

    def kron_matvec(M: np.ndarray, v: np.ndarray, k: int) -> np.ndarray:
        n = M.shape[0]
        X = v.reshape((n,) * k)
        for ax in range(k):
            X = np.tensordot(M, X, axes=([1], [ax]))
            X = np.moveaxis(X, 0, ax)
        return X.ravel()

    def min_eig_matfree(matvec, dim: int, shift: float, iters: int = 80) -> float:
        # Power iteration on (shift * I - M) to get largest eig, hence min eig of M
        rng = np.random.default_rng(7)
        v = rng.standard_normal(dim)
        v /= np.linalg.norm(v)
        lam = 0.0
        for _ in range(iters):
            w = shift * v - matvec(v)
            nrm = np.linalg.norm(w)
            if nrm < 1e-15:
                break
            v = w / nrm
            lam = float(np.dot(v, shift * v - matvec(v)))
        return shift - lam

    k_scaling = {}
    for k in [1, 2, 3, 4]:
        N = 9 ** k
        def mv_odd(v, k=k):
            return (
                kron_matvec(A0_9, v, k)
                + 0.5 * (kron_matvec(A0_9 + B9, v, k) - kron_matvec(A0_9 - B9, v, k))
            )
        def mv_full(v, a, k=k):
            s = float(np.sum(v))
            return (1.0 - a) * kron_matvec(Y9, v, k) + a * mv_odd(v, k) - s
        # Compute upper shift conservatively
        shift = (float(np.linalg.norm(A0_9, 2)) + float(np.linalg.norm(B9, 2))) ** k + N
        if k <= 2:
            J_k = np.ones((N, N))
            Y_odd = np.kron(A0_9, A0_9) + np.kron(A0_9, B9) + np.kron(B9, A0_9) if k == 2 else Yp9
            Y_vt = np.kron(Y9, Y9) if k == 2 else Y9
            min_ev_a1 = float(np.min(np.linalg.eigvalsh(Y_odd - J_k)))
            best_a, best_ub_rt = 1.0, vt9
            for a in np.linspace(0.0, 1.0, 41):
                me = float(np.min(np.linalg.eigvalsh((1 - a) * Y_vt + a * Y_odd - J_k)))
                rt = ((1 - a) * (vt9 ** k) + a * (vtp9 ** k) + max(0.0, -me)) ** (1.0 / k)
                if rt < best_ub_rt:
                    best_ub_rt = rt; best_a = float(a)
        else:
            # Matrix-free Lanczos (scipy eigsh) for exact smallest algebraic eigenvalue!
            from scipy.sparse.linalg import LinearOperator, eigsh
            op1 = LinearOperator((N, N), matvec=lambda v: mv_full(v, 1.0), dtype=np.float64)
            min_ev_a1 = float(eigsh(op1, k=1, which="SA", tol=1e-8)[0][0])
            best_a, best_ub_rt = 0.0, vt9
            for a in [0.0, 0.1, 0.25, 0.5, 0.75, 1.0]:
                if a == 0.0:
                    continue
                op_a = LinearOperator((N, N), matvec=lambda v, a=a: mv_full(v, a), dtype=np.float64)
                me = float(eigsh(op_a, k=1, which="SA", tol=1e-7)[0][0])
                rt = ((1 - a) * (vt9 ** k) + a * (vtp9 ** k) + max(0.0, -me)) ** (1.0 / k)
                if rt < best_ub_rt:
                    best_ub_rt = rt; best_a = float(a)
        lin_rt = (vt9 ** (k - 1) * vtp9) ** (1.0 / k)
        ub_a1 = (vtp9 ** k + max(0.0, -min_ev_a1)) ** (1.0 / k)
        k_scaling[str(k)] = {
            "N": N,
            "min_ev_a1": min_ev_a1,
            "UB_a1_rt": ub_a1,
            "best_a": best_a,
            "best_UB_rt": best_ub_rt,
            "pct_closed_odd": (vt9 - best_ub_rt) / (vt9 - vtp9) * 100.0,
            "Y_lin_rt": lin_rt,
            "pct_closed_lin": 100.0 / k,
            "odd_beats_lin": bool(best_ub_rt < lin_rt - 1e-8),
        }
    res["H9_k_scaling"] = k_scaling

    # 3. WEAKEST LEMMA WL-T4-2: Solve min ||A_0||_op SDP on H_9, P29_12, H_12b, H_12!
    # Also check: without requiring diag(A0) <= vt - eps (just diag = t <= vt - eps)
    min_op_results = {}
    for name in ["H_9", "P29_12", "H_12b", "H_12"]:
        A = graphs[name]
        n = A.shape[0]
        J = np.ones((n, n), dtype=np.float64)
        vt, _ = solve_vt_dual(A, schrijver=False)
        vtp, _ = solve_vt_dual(A, schrijver=True)
        ei, ej = np.where(np.triu(A, k=1) == 1)
        ni, nj = np.where(np.triu(1 - A - np.eye(n, dtype=np.int8), k=1) == 1)
        # Try diag <= vt - eps for eps = 1e-4, 1e-3, 0.5*(vt-vtp), 0.99*(vt-vtp)
        rows_eps = []
        for frac in [0.05, 0.25, 0.5, 0.99]:
            t_cap = vt - frac * (vt - vtp)
            A0 = cp.Variable((n, n), symmetric=True)
            B = cp.Variable((n, n), symmetric=True)
            s = cp.Variable()
            cons = [
                A0 + B >> J,
                cp.diag(A0) <= t_cap,
                cp.diag(B) == 0.0,
                A0 >= 0.0,
                s * np.eye(n) - A0 >> 0,
                s * np.eye(n) + A0 >> 0,
            ]
            if len(ei) > 0:
                cons.append(B[ei, ej] == 0.0)
            if len(ni) > 0:
                cons.append(A0[ni, nj] == 0.0)
                cons.append(B[ni, nj] <= 0.0)
            p = cp.Problem(cp.Minimize(s), cons)
            p.solve(solver=TOL_SOLVER, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
            if p.status in ("optimal", "optimal_inaccurate"):
                rows_eps.append({"frac_gap": frac, "t_cap": t_cap, "min_A0_op": float(p.value), "ratio_over_vt": float(p.value) / vt})
            else:
                rows_eps.append({"frac_gap": frac, "t_cap": t_cap, "status": p.status})
        min_op_results[name] = {"vt": vt, "vtp": vtp, "sweep": rows_eps}
    res["WL_T4_2_min_A0_op"] = min_op_results
    return res


# ==============================================================================
# PROBE 10: Bonus 2 (Thm BT-Parseval)
# ==============================================================================
def probe_bonus2_bt_parseval(d24: dict) -> dict:
    codes = {
        "R2_MIN": [[1, 3], [2, 2]],
        "BT4_0": [[1, 3, 0, 0], [2, 2, 0, 0], [0, 0, 1, 3], [0, 0, 2, 2]],
        "BT4_best": d24["subexp1_bt4_r2min"]["worst_5"][0]["M"],
        "S41_11_ORIG": d24["subexp2c_s41_orig_r4"]["M"],
    }
    rows = {}
    for name, M_list in codes.items():
        M = np.array(M_list, dtype=np.int64)
        r = M.shape[0]
        N = 7 ** r
        sh = (7,) * r
        P = np.hstack([np.eye(r, dtype=np.int64), M % 7])
        coords = np.array(list(itertools.product(range(7), repeat=r)), dtype=np.int64)
        V = (coords @ P) % 7
        W = np.prod(W7[V], axis=1)
        F0r = F0_7 ** r
        sum_W = float(np.sum(W))
        sc = sum_W - 1.0
        # W_hat(z) = ifftn(vbar^{2r} * W)
        What = np.fft.ifftn(((VBAR_7 ** (2 * r)) * W).reshape(sh)).real.ravel()
        Z_idx = np.where(What < 1e-9)[0]
        Z_nz = Z_idx[Z_idx != 0]
        pows = np.array([7 ** (r - 1 - j) for j in range(r)], dtype=np.int64)
        zc = coords[Z_nz]
        zn = ((-zc) % 7) @ pows
        zp_m = Z_nz < zn
        Z_pos = Z_nz[zp_m]

        c_idx = np.where((np.arange(N) > 0) & (W > 1e-14))[0]
        cc = coords[c_idx]
        cn = ((-cc) % 7) @ pows
        cp_m = c_idx < cn
        pc = 2.0 * W[c_idx[cp_m]] / sc
        C = -sc * np.cos((2.0 * math.pi / 7.0) * ((cc[cp_m] @ coords[Z_pos].T) % 7))
        mu = cp.Variable(len(Z_pos), nonneg=True)
        t = cp.Variable(int(np.sum(cp_m)), nonneg=True)
        prob = cp.Problem(cp.Minimize(cp.sum(cp.multiply(pc, cp.square(t)))), [cp.sum(mu) == 1.0, t >= C @ mu])
        prob.solve(solver=TOL_SOLVER, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        mu_v = np.asarray(mu.value, dtype=np.float64)
        E_pos = float(prob.value)
        Y = C @ mu_v
        EY = float(np.sum(pc * Y))
        EY2 = float(np.sum(pc * Y * Y))
        EY_neg = float(np.sum(pc * np.maximum(0.0, -Y)))
        # Verify E[Y^2] == (F_0^r - 1) * (tilde_mu^T W_Z tilde_mu - 1) matrix-free via FFT!
        # Here W_Z(d) = sum_u W(u) cos(2pi u.d / 7) = F_0^r * What(d), so W_Z(0) = F_0^r!
        WZ_0 = F0r * What
        tmu_grid = np.zeros(N, dtype=np.float64)
        for k_i, zi in enumerate(Z_pos):
            tmu_grid[zi] += 0.5 * mu_v[k_i]
            tmu_grid[int(((-coords[zi]) % 7) @ pows)] += 0.5 * mu_v[k_i]
        # Circular convolution (WZ_0 * tmu_grid) via FFT
        conv = np.fft.ifftn(np.fft.fftn(WZ_0.reshape(sh)) * np.fft.fftn(tmu_grid.reshape(sh))).real.ravel()
        quad = float(np.dot(tmu_grid, conv))
        EY2_id = (F0r - 1.0) * (quad - 1.0)
        rows[name] = {
            "r": r,
            "sum_W_err": abs(sum_W - F0r),
            "What_0": float(What[0]),
            "n_Z_nz": int(len(Z_nz)),
            "EY": EY,
            "E_pos": E_pos,
            "EY_neg": EY_neg,
            "cs_floor": (1.0 + EY_neg) ** 2,
            "E_pos_ge_floor": E_pos >= (1.0 + EY_neg) ** 2 - 1e-8,
            "EY2_direct": EY2,
            "EY2_formula": EY2_id,
            "EY2_err": abs(EY2 - EY2_id),
        }
    return rows


def main() -> int:
    t0 = time.time()
    graphs, struct26, d24, d29, ind_sets = load_ground_truth()
    out = {}
    for label, fn in [
        ("bonus1_T1_0_T4_B", lambda: probe_bonus1_t1_0_t4_b(graphs)),
        ("T1_1", lambda: probe_t1_1(graphs)),
        ("T1_2", lambda: probe_t1_2(graphs)),
        ("T2_1", lambda: probe_t2_1(d29)),
        ("T2_2", lambda: probe_t2_2(d29)),
        ("T3_1", probe_t3_1),
        ("T3_2", lambda: probe_t3_2(graphs, struct26)),
        ("T4_1", lambda: probe_t4_1(graphs, d29, ind_sets)),
        ("T4_2", lambda: probe_t4_2(graphs)),
        ("bonus2_BT_Parseval", lambda: probe_bonus2_bt_parseval(d24)),
    ]:
        ts = time.time()
        print(f"[A1] Running {label}...", flush=True)
        out[label] = fn()
        print(f"[A1] Done {label} in {time.time() - ts:.2f}s", flush=True)

    out["elapsed_s"] = time.time() - t0
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"[A1] Wrote {OUT_JSON} (total {out['elapsed_s']:.2f}s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
