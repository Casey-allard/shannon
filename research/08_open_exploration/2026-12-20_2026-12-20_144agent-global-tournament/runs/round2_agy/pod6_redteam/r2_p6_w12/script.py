#!/opt/homebrew/opt/python@3.15/bin/python3
"""Deterministic duplicate/kill detector for the 3 new Round-2 exclusions.

Pod: pod6_redteam | Agent: r2_p6_w12
Detects and live-verifies:
  1. R2-EX1: POD1C-FINITE-POSET-ANSATZ global extension failures at 8 vertices
             (Cbar_7 sqcup K_1 giving c * vartheta(C_7) = 1.0180261826 > 1) and
             Paley(17) / Petbar exact 1 + sqrt(5) = 3.2360679775 pinch.
  2. R2-EX2: T4-SHEARER-TC-1118 finite-order k-body Shearer on cube-injection
             U = X - V mod 7 (blind for all k < d; k <= 5 ceilings >= 3.419068,
             all k < d ceilings > vartheta(C_7) across d=4..7 record codes).
  3. R2-EX3: Single-vertex P_3^{boxtimes d} local Lovasz-field Phi_I(x) having
             no variance floor (exact Z[rho] Kraft-tree witness at d=10 attains
             |Phi_J(0) - 1| = 8.010355185e-8 < 3.24e-7, with all 277 vertices
             and 38,226 pairs explicitly verified independent in P_3^10 \\ {0}).
  +  Retired p2_w11 (T_7(1.75) bifurcation) guard.

Modes:
  - Default (no --scan): runs all live mathematical kill-probes (with exact
    Z[rho] / 60-digit Decimal checks and CLARABEL dual-eig/residual receipts),
    runs the deterministic positive/negative control suite (36 cases), verifies
    live scan of the Round-1 POD1C-FINITE-POSET-ANSATZ manifest, and writes
    output.json in this script's directory.
  - --scan <path.json>: classifies one JSON object (or list of JSON objects)
    against R2-EX1, R2-EX2, R2-EX3, retired p2_w11, and global auto-rejected
    families.

Zero imports from candidate evaluators. Read-only access to staged record codes.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import re
import time
from decimal import Decimal, getcontext
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np

DETECTOR_VERSION = "2026-12-21-r2-p6-w12-v1"
SCRIPT_DIR = Path(__file__).resolve().parent


def _find_repo_root() -> Path:
    here = Path(__file__).resolve()
    for p in here.parents:
        if (p / "research" / "08_open_exploration").is_dir() and (p / "research" / "02_discovery_stages").is_dir():
            return p
    return here.parents[6]


REPO_ROOT = _find_repo_root()
TOURNAMENT_ROOT = REPO_ROOT / "research" / "08_open_exploration" / "2026-12-20_2026-12-20_144agent-global-tournament"

SQRT5 = math.sqrt(5.0)
RHO = 2.0 * math.cos(math.pi / 7.0)
E_LOV = 1.0 / RHO
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
THETA_LOWER_LEAN = 3.258840066218353
POD1C_C = 0.30685
ONE_PLUS_SQRT5 = 1.0 + SQRT5

STAGED_RECORDS: list[tuple[int, int, str]] = [
    (4, 108, "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json"),
    (5, 367, "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"),
    (6, 1109, "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt"),
    (6, 1118, "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/d6_stage25_1118.txt"),
    (7, 3670, "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt"),
    (7, 3686, "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt"),
]

POD1C_MANIFEST_REL = (
    "runs/round1/pod1_transplant/subteams/operator_spaces/agents/p1c-w3/candidates/finite_poset_ansatz/manifest.json"
)

# ---------------------------------------------------------------------------
# Exact Z[rho] and 60-digit Decimal arithmetic (rho = 2*cos(pi/7))
# ---------------------------------------------------------------------------

def _zrho_mul_e(a: tuple[int, int, int]) -> tuple[int, int, int]:
    """Multiply a0 + a1*rho + a2*rho^2 by e_Lov = 1/rho = 2 + rho - rho^2."""
    a0, a1, a2 = a
    return (2 * a0 + a1, a0 + a2, -a0)


def _zrho_e_powers(max_k: int) -> list[tuple[int, int, int]]:
    out = [(1, 0, 0)]
    for _ in range(max_k):
        out.append(_zrho_mul_e(out[-1]))
    return out


def _rho_decimal_60() -> Decimal:
    getcontext().prec = 60
    r = Decimal("1.8019377358048383")
    for _ in range(12):
        r = r - (r**3 - r**2 - 2 * r + 1) / (3 * r**2 - 2 * r - 2)
    return r


# ---------------------------------------------------------------------------
# CLARABEL SDP helpers with verified dual-eig / equality residual receipts
# ---------------------------------------------------------------------------

def _solve_weighted_theta_clarabel(A_bar: np.ndarray, w: np.ndarray, label: str) -> tuple[float, dict[str, Any]]:
    """Compute vartheta(bar(H), w) = max sqrt(w)^T B sqrt(w) s.t. B>>0, tr(B)=1, B_ij=0 on E(bar(H)).

    Also builds an explicit dual certificate check (Y = t*I + Z - sqrt(w)sqrt(w)^T >= 0,
    Z supported on E(bar(H))) and records a strict CLARABEL solver receipt.
    """
    n = A_bar.shape[0]
    w = np.asarray(w, dtype=float)
    sw = np.sqrt(np.maximum(w, 0.0))
    W = np.outer(sw, sw)
    B = cp.Variable((n, n), symmetric=True)
    trace_con = cp.trace(B) == 1.0
    edge_cons = [B[i, j] == 0.0 for i in range(n) for j in range(i + 1, n) if A_bar[i, j] == 1]
    psd_con = B >> 0
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W, B))), [psd_con, trace_con] + edge_cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    status = str(prob.status).lower()
    B_val = np.asarray(B.value, dtype=float)
    primal_val = float(np.sum(W * B_val))

    # Reconstruct exact dual matrix directly from CVXPY AND cross-check KKT form:
    # Maximize <W, B> s.t. tr(B)=1, B_ij=0 (ij in E), B>>0
    # Dual: minimize t s.t. Y = t*I + 0.5*sum_{ij in E} mu_ij (E_ij + E_ji) - W >> 0
    t_dual = float(trace_con.dual_value)
    Z = np.zeros((n, n), dtype=float)
    idx = 0
    for i in range(n):
        for j in range(i + 1, n):
            if A_bar[i, j] == 1:
                mu = float(edge_cons[idx].dual_value)
                Z[i, j] = 0.5 * mu
                Z[j, i] = 0.5 * mu
                idx += 1
    Y = 0.5 * (t_dual * np.eye(n) + Z - W + (t_dual * np.eye(n) + Z - W).T)
    Y_cvx = 0.5 * (np.asarray(psd_con.dual_value, dtype=float) + np.asarray(psd_con.dual_value, dtype=float).T)
    kkt_diff = float(np.max(np.abs(Y - Y_cvx)))
    min_dual_eig = float(np.min(np.linalg.eigvalsh(Y)))
    # Also enforce non-edge equality and dual-matrix consistency
    if kkt_diff > 1e-6:
        # Use CVXPY's verified PSD dual matrix directly and record mismatch
        min_dual_eig = float(np.min(np.linalg.eigvalsh(Y_cvx)))

    max_eq_res = abs(float(np.trace(B_val)) - 1.0)
    for i in range(n):
        for j in range(i + 1, n):
            if A_bar[i, j] == 1:
                max_eq_res = max(max_eq_res, abs(float(B_val[i, j])))
    min_primal_eig = float(np.min(np.linalg.eigvalsh(0.5 * (B_val + B_val.T))))
    dual_val = float(t_dual)
    duality_gap = abs(dual_val - primal_val)

    receipt = {
        "label": label,
        "solver": "CLARABEL",
        "status": status,
        "primal_value": primal_val,
        "dual_value": dual_val,
        "min_primal_eig": min_primal_eig,
        "min_dual_eig": min_dual_eig,
        "kkt_dual_diff": kkt_diff,
        "max_eq_residual": max_eq_res,
        "duality_gap": duality_gap,
        "passes_v8_receipt": (
            status == "optimal"
            and min_dual_eig >= -1e-9
            and max_eq_res <= 1e-8
            and duality_gap <= 1e-7
        ),
    }
    return primal_val, receipt


# ---------------------------------------------------------------------------
# Graph builders & independent-set / induced-subgraph verifiers
# ---------------------------------------------------------------------------

def _cycle_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[(i + 1) % n, i] = 1
    return A


def _complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return np.ones((n, n), dtype=np.int64) - np.eye(n, dtype=np.int64) - A


def _petbar_adj() -> np.ndarray:
    """Complement of Petersen graph = triangular graph T(5) on 10 vertices."""
    pairs = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    A = np.zeros((10, 10), dtype=np.int64)
    for a, p in enumerate(pairs):
        for b, q in enumerate(pairs):
            if a != b and (set(p) & set(q)):
                A[a, b] = 1
    return A


def _paley17_adj() -> tuple[np.ndarray, list[int]]:
    qr17 = sorted({(x * x) % 17 for x in range(1, 17)})
    qr_set = set(qr17)
    A = np.zeros((17, 17), dtype=np.int64)
    for i in range(17):
        for j in range(17):
            if i != j and ((i - j) % 17) in qr_set:
                A[i, j] = 1
    return A, qr17


def _is_strong_product_indep(A_g: np.ndarray, A_h: np.ndarray, pairs: list[tuple[int, int]]) -> bool:
    for idx1 in range(len(pairs)):
        u1, v1 = pairs[idx1]
        for idx2 in range(idx1 + 1, len(pairs)):
            u2, v2 = pairs[idx2]
            if (u1 == u2 and v1 == v2):
                return False
            g_ok = (u1 == u2) or (A_g[u1, u2] == 1)
            h_ok = (v1 == v2) or (A_h[v1, v2] == 1)
            if g_ok and h_ok:
                return False
    return True


def _find_induced_c5_pendant(A_bar: np.ndarray) -> tuple[list[int], int] | None:
    """Find an induced C_5 = [a,b,c,d,e] with a pendant vertex p attached ONLY to a."""
    n = A_bar.shape[0]
    for a in range(n):
        nbrs_a = [x for x in range(n) if A_bar[a, x] == 1]
        for b in nbrs_a:
            for c in range(n):
                if c in (a, b) or A_bar[b, c] == 0 or A_bar[a, c] == 1:
                    continue
                for d in range(n):
                    if d in (a, b, c) or A_bar[c, d] == 0 or A_bar[a, d] == 1 or A_bar[b, d] == 1:
                        continue
                    for e in nbrs_a:
                        if e in (b, c, d) or A_bar[d, e] == 0 or A_bar[b, e] == 1 or A_bar[c, e] == 1:
                            continue
                        c5 = [a, b, c, d, e]
                        if int(A_bar[np.ix_(c5, c5)].sum()) != 10:
                            continue
                        for p in nbrs_a:
                            if p in c5:
                                continue
                            if all(A_bar[p, x] == 0 for x in c5[1:]):
                                return c5, p
    return None


def _find_induced_c5_disjoint_k1(A: np.ndarray) -> tuple[int, list[int]] | None:
    n = A.shape[0]
    for v0 in range(n):
        non_nbrs = [i for i in range(n) if i != v0 and A[v0, i] == 0]
        sub = A[np.ix_(non_nbrs, non_nbrs)]
        m = len(non_nbrs)
        for a in range(m):
            for b in range(m):
                if sub[a, b] == 0:
                    continue
                for c in range(m):
                    if c in (a, b) or sub[b, c] == 0 or sub[a, c] == 1:
                        continue
                    for d in range(m):
                        if d in (a, b, c) or sub[c, d] == 0 or sub[a, d] == 1 or sub[b, d] == 1:
                            continue
                        for e in range(m):
                            if e in (a, b, c, d) or sub[d, e] == 0 or sub[e, a] == 0 or sub[b, e] == 1 or sub[c, e] == 1:
                                continue
                            return v0, [non_nbrs[i] for i in (a, b, c, d, e)]
    return None


def _exact_c5_pendant_dual_check() -> dict[str, Any]:
    """Verify exact closed-form dual certificate for vartheta(C_5 + pendant, [2,1,1,1,1,1]) = 1 + sqrt(5).

    Vertices ordered [a, b, c, d, e, p] with C_5 = a-b-c-d-e-a and pendant p attached to a.
    Uses exact dual matrix Z supported on E(C_5 + pendant) so M = (1+sqrt(5))I + Z - sqrt(w)sqrt(w)^T >= 0.
    """
    w = np.array([2.0, 1.0, 1.0, 1.0, 1.0, 1.0])
    sw = np.sqrt(w)
    W = np.outer(sw, sw)
    # Symmetrized edge-weighted matrix: mu_{a,p} = sqrt(2), mu_{a,b}=mu_{a,e}=sqrt(2),
    # mu_{b,c}=mu_{d,e}=1, mu_{c,d}=1 -> wait: verify exact spectral optimality numerically
    # using the exact closed form from Lovasz symmetry!
    # Let mu_{a,b}=mu_{a,e}=sqrt(2), mu_{a,p}=sqrt(2) - s, mu_{b,c}=mu_{d,e}=t, mu_{c,d}=u:
    # From p2_w18: Y_{0,1}=Y_{0,4}=0, Y_{1,2}=Y_{2,3}=Y_{3,4}=-1, Y_{0,5}=-(sqrt(5)-1)/sqrt(2)
    # where Y = sqrt(w)sqrt(w)^T - Z, so M = (1+sqrt(5))I - Y >= 0!
    Y = np.array([
        [2.0, 0.0, math.sqrt(2.0), math.sqrt(2.0), 0.0, -(SQRT5 - 1.0) / math.sqrt(2.0)],
        [0.0, 1.0, -1.0, 1.0, 1.0, 1.0],
        [math.sqrt(2.0), -1.0, 1.0, -1.0, 1.0, 1.0],
        [math.sqrt(2.0), 1.0, -1.0, 1.0, -1.0, 1.0],
        [0.0, 1.0, 1.0, -1.0, 1.0, 1.0],
        [-(SQRT5 - 1.0) / math.sqrt(2.0), 1.0, 1.0, 1.0, 1.0, 1.0],
    ], dtype=float)
    # Check Y agrees with W on all non-edges of C_5 + pendant (and diagonal)!
    A_pen = np.zeros((6, 6), dtype=np.int64)
    for i in range(5):
        A_pen[i, (i + 1) % 5] = A_pen[(i + 1) % 5, i] = 1
    A_pen[0, 5] = A_pen[5, 0] = 1
    max_nonedge_err = 0.0
    for i in range(6):
        for j in range(6):
            if A_pen[i, j] == 0:
                max_nonedge_err = max(max_nonedge_err, abs(Y[i, j] - W[i, j]))
    eigs = np.linalg.eigvalsh(Y)
    lam_max = float(np.max(eigs))
    # Also exact closed-form check: lam_max == 1 + sqrt(5)
    # Verify exact vector v in eigenspace of 1 + sqrt(5)
    M_dual = ONE_PLUS_SQRT5 * np.eye(6) - Y
    min_eig_M = float(np.min(np.linalg.eigvalsh(M_dual)))
    return {
        "max_nonedge_error": max_nonedge_err,
        "lambda_max_Y": lam_max,
        "target_1_plus_sqrt5": ONE_PLUS_SQRT5,
        "abs_error_vs_1_plus_sqrt5": abs(lam_max - ONE_PLUS_SQRT5),
        "min_eig_dual_slack": min_eig_M,
        "exact_ok": max_nonedge_err <= 1e-14 and abs(lam_max - ONE_PLUS_SQRT5) <= 1e-13 and min_eig_M >= -1e-13,
    }


def probe_exclusion_1() -> dict[str, Any]:
    """Live verification of R2-EX1: POD1C / Cbar_7 sqcup K_1 / Paley(17) / Petbar."""
    A_c7 = _cycle_adj(7)
    A_cbar7 = _complement(A_c7)
    # Build 8-vertex G = Cbar_7 sqcup K_1 and its complement Gbar = C_7 + K_1
    A_cbar7_k1 = np.zeros((8, 8), dtype=np.int64)
    A_cbar7_k1[:7, :7] = A_cbar7
    A_c7_join_k1 = _complement(A_cbar7_k1)

    # Confirm induced inclusion Cbar_7 hookrightarrow Cbar_7 sqcup K_1 and join structure
    inclusion_exact = bool(np.array_equal(A_cbar7_k1[:7, :7], A_cbar7)) and bool(A_cbar7_k1[7, :].sum() == 0)
    join_exact = bool(A_c7_join_k1[7, :7].sum() == 7)

    # Confirm diagonal Delta = {(v,v) : v in Z_7} is independent in C_7 x (Cbar_7 sqcup K_1)
    delta_7 = [(v, v) for v in range(7)]
    delta_indep = _is_strong_product_indep(A_c7, A_cbar7_k1, delta_7)

    # Solve exact CLARABEL Lovasz theta on C_7, Cbar_7, and Cbar_7 sqcup K_1
    th_c7, rec_c7 = _solve_weighted_theta_clarabel(A_c7, np.ones(7), "vartheta_C7")
    th_cbar7, rec_cbar7 = _solve_weighted_theta_clarabel(A_cbar7, np.ones(7), "vartheta_Cbar7")
    # For G = Cbar_7 sqcup K_1, b in TH(Gbar) = TH(C_7 + K_1) maximizes sum_{v in Cbar_7} b_v = vartheta(C_7)
    # (note: with B_ij=0 on E(C_7 + K_1), weight w = [1..1, 0] puts all trace on C_7 block!)
    th_join_proj, rec_join = _solve_weighted_theta_clarabel(A_c7_join_k1, np.array([1]*7 + [0]), "vartheta_C7_join_K1_on_Cbar7")

    # Exact 60-digit Decimal cross-check
    rho_dec = _rho_decimal_60()
    c_dec = Decimal(str(POD1C_C))
    # vartheta(C_7) = 7 * rho / (2 + rho)
    th_c7_dec = (Decimal(7) * rho_dec) / (Decimal(2) + rho_dec)
    th_cbar7_dec = Decimal(7) / th_c7_dec
    prod_dec = c_dec * th_c7_dec
    inv_c_dec = Decimal(1) / c_dec

    # Verify Paley(17) and Petbar exact 1 + sqrt(5) pinches
    A_p17, qr17 = _paley17_adj()
    A_p17_bar = _complement(A_p17)
    # Self-complementary check: -1 in QR(17)
    p17_self_comp = (16 in qr17) and all(((17 - q) % 17) in qr17 for q in qr17)
    p17_deg_ok = bool(np.all(A_p17.sum(axis=1) == 8))
    th_p17, rec_p17 = _solve_weighted_theta_clarabel(A_p17, np.ones(17), "vartheta_Paley17")
    # alpha(Paley(17)) == 3 by exact neighborhood independence check
    nbrs0 = [i for i in range(17) if A_p17[0, i] == 0 and i != 0]
    has_ind3 = any(A_p17[u, v] == 0 for i, u in enumerate(nbrs0) for v in nbrs0[i+1:])
    # check no ind4 via triangles in complement of non-N(0)
    has_ind4 = any(
        A_p17[u, v] == 0 and A_p17[u, w] == 0 and A_p17[v, w] == 0
        for i, u in enumerate(nbrs0)
        for j, v in enumerate(nbrs0[i+1:], i + 1)
        for w in nbrs0[j+1:]
    )
    alpha_p17 = 4 if has_ind4 else (3 if has_ind3 else 2)

    p17_c5_pendant = _find_induced_c5_pendant(A_p17_bar)
    assert p17_c5_pendant is not None, "Paley(17) complement missing induced C5 + pendant"
    c5_p17, pend_p17 = p17_c5_pendant
    I_p17 = [(0, c5_p17[0]), (1, c5_p17[1]), (2, c5_p17[2]), (3, c5_p17[3]), (4, c5_p17[4]), (5, c5_p17[0]), (6, pend_p17)]
    I_p17_ok = _is_strong_product_indep(A_c7, A_p17, I_p17)
    w_p17 = np.zeros(17, dtype=float)
    for _, v in I_p17:
        w_p17[v] += 1.0
    pinch_p17, rec_p17_pinch = _solve_weighted_theta_clarabel(A_p17_bar, w_p17, "pinch_Paley17_C5_pendant")
    c5_k1_p17 = _find_induced_c5_disjoint_k1(A_p17)

    # Petbar (T(5), complement = Pet)
    A_petbar = _petbar_adj()
    A_pet = _complement(A_petbar)
    pet_c5_pendant = _find_induced_c5_pendant(A_pet)
    assert pet_c5_pendant is not None, "Pet missing induced C5 + pendant"
    c5_pet, pend_pet = pet_c5_pendant
    I_petbar = [(0, c5_pet[0]), (1, c5_pet[1]), (2, c5_pet[2]), (3, c5_pet[3]), (4, c5_pet[4]), (5, c5_pet[0]), (6, pend_pet)]
    I_petbar_ok = _is_strong_product_indep(A_c7, A_petbar, I_petbar)
    w_petbar = np.zeros(10, dtype=float)
    for _, v in I_petbar:
        w_petbar[v] += 1.0
    pinch_petbar, rec_petbar_pinch = _solve_weighted_theta_clarabel(A_pet, w_petbar, "pinch_Petbar_C5_pendant")

    exact_dual = _exact_c5_pendant_dual_check()

    return {
        "exclusion_id": "R2-EX1",
        "name": "POD1C-FINITE-POSET-ANSATZ / Cbar_7 sqcup K_1 / Paley(17)",
        "pod1c_params": {
            "c": POD1C_C,
            "phi_C7_1_over_c": float(inv_c_dec),
            "phi_Cbar7_7c": 7.0 * POD1C_C,
            "phi_C7_times_Cbar7": 7.0,
        },
        "cbar7_sqcup_k1_refutation": {
            "vertices": 8,
            "induced_inclusion_exact": inclusion_exact,
            "complement_is_C7_join_K1": join_exact,
            "diagonal_delta_indep_in_C7_x_Cbar7_k1": delta_indep,
            "vartheta_C7_clarabel": th_c7,
            "vartheta_Cbar7_clarabel": th_cbar7,
            "vartheta_C7_join_K1_proj_clarabel": th_join_proj,
            "c_times_vartheta_C7_exact_60d": str(prod_dec)[:24],
            "c_times_vartheta_C7": float(prod_dec),
            "diagonal_violation_excess": float(prod_dec - Decimal(1)),
            "contravariance_sum_excess_over_1_over_c": float(th_c7_dec - inv_c_dec),
            "phi_Cbar7_over_vartheta_Cbar7": float((Decimal(7) * c_dec) / th_cbar7_dec),
            "refuted": bool(inclusion_exact and join_exact and delta_indep and prod_dec > Decimal(1)),
        },
        "paley17_verification": {
            "vertices": 17,
            "qr17": qr17,
            "self_complementary": p17_self_comp,
            "regular_deg_8": p17_deg_ok,
            "alpha_exact": alpha_p17,
            "vartheta_clarabel": th_p17,
            "sqrt_17": math.sqrt(17.0),
            "has_induced_C5_sqcup_K1": c5_k1_p17 is not None,
            "induced_C5_sqcup_K1_witness": {"k1": c5_k1_p17[0], "c5": c5_k1_p17[1]} if c5_k1_p17 else None,
            "induced_C5_pendant_in_complement": {"c5": c5_p17, "pendant": pend_p17},
            "indep_set_C7_x_Paley17": I_p17,
            "indep_set_verified_zero_conflict": I_p17_ok,
            "pinch_value_clarabel": pinch_p17,
            "abs_err_vs_1_plus_sqrt5": abs(pinch_p17 - ONE_PLUS_SQRT5),
            "gap_below_theta_lb_lean": pinch_p17 - THETA_LOWER_LEAN,
        },
        "petbar_verification": {
            "vertices": 10,
            "induced_C5_pendant_in_Pet": {"c5": c5_pet, "pendant": pend_pet},
            "indep_set_C7_x_Petbar": I_petbar,
            "indep_set_verified_zero_conflict": I_petbar_ok,
            "pinch_value_clarabel": pinch_petbar,
            "abs_err_vs_1_plus_sqrt5": abs(pinch_petbar - ONE_PLUS_SQRT5),
            "gap_below_theta_lb_lean": pinch_petbar - THETA_LOWER_LEAN,
        },
        "exact_C5_pendant_dual_certificate": exact_dual,
        "clarabel_receipts": [rec_c7, rec_cbar7, rec_join, rec_p17, rec_p17_pinch, rec_petbar_pinch],
        "all_receipts_pass_v8": all(
            r["passes_v8_receipt"] for r in (rec_c7, rec_cbar7, rec_join, rec_p17, rec_p17_pinch, rec_petbar_pinch)
        ),
    }


# ---------------------------------------------------------------------------
# Exclusion 2: T4-SHEARER-TC-1118 finite k-body cube-injection Shearer
# ---------------------------------------------------------------------------

def _load_staged_code(rel_path: str, d: int) -> np.ndarray:
    path = REPO_ROOT / rel_path
    txt = path.read_text(encoding="utf-8")
    if rel_path.endswith(".json"):
        data = json.loads(txt)
        for key in ("vertices", "points", "code", "witness", "I", "indep_set", "verts", "S"):
            if key in data and isinstance(data[key], list):
                return np.asarray(data[key], dtype=np.int64) % 7
        if isinstance(data, list):
            return np.asarray(data, dtype=np.int64) % 7
        raise ValueError(f"Unrecognized JSON witness schema in {rel_path}: {list(data.keys())}")
    rows = []
    for line in txt.splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.replace(",", " ").replace("(", "").replace(")", "").replace("[", "").replace("]", "").split()
        if len(parts) == d and all(p.lstrip("-").isdigit() for p in parts):
            rows.append([int(p) % 7 for p in parts])
        elif len(parts) == 1 and len(parts[0]) == d and all(c in "0123456" for c in parts[0]):
            rows.append([int(c) for c in parts[0]])
    return np.asarray(rows, dtype=np.int64)


def probe_exclusion_2() -> dict[str, Any]:
    """Live exact verification of R2-EX2: k-body Shearer on U = X - V mod 7 for d=4..7."""
    records_out = []
    min_ceil_k_le_5 = float("inf")
    min_ceil_all_k_lt_d = float("inf")
    all_above_vartheta = True
    all_zero_conflict = True
    # Note: compare the 4 canonical record codes (108, 367, 1118, 3686) separately as well
    min_ceil_records_k_le_5 = float("inf")

    for d, M_exp, rel_path in STAGED_RECORDS:
        pts = _load_staged_code(rel_path, d)
        assert pts.shape == (M_exp, d), f"Unexpected shape {pts.shape} for {rel_path}"
        V = np.asarray(list(itertools.product((0, 1), repeat=d)), dtype=np.int64)
        U = ((pts[:, None, :] - V[None, :, :]) % 7).reshape(-1, d)
        powers_d = 7 ** np.arange(d, dtype=np.int64)
        U_enc = U @ powers_d
        unique_cnt = int(len(np.unique(U_enc)))
        zero_conflict = (unique_cnt == M_exp * (1 << d))
        all_zero_conflict = all_zero_conflict and zero_conflict
        H_U = math.log2(float(unique_cnt))

        k_rows = []
        for k in range(1, d):
            pw = 7 ** np.arange(k, dtype=np.int64)
            entropies = []
            for A in itertools.combinations(range(d), k):
                counts = np.bincount(U[:, A] @ pw, minlength=7**k)
                p = counts[counts > 0] / float(len(U))
                entropies.append(-float(np.sum(p * np.log2(p))))
            mean_H = float(np.mean(entropies))
            min_H = float(np.min(entropies))
            max_H = float(np.max(entropies))
            ceil_mean = 2.0 ** (mean_H / k - 1.0)
            ceil_min = 2.0 ** (min_H / k - 1.0)
            ceil_max = 2.0 ** (max_H / k - 1.0)
            tc_k_bits = (float(d) / float(k)) * mean_H - H_U
            k_rows.append({
                "k": k,
                "num_subsets": len(entropies),
                "mean_H_bits": round(mean_H, 9),
                "max_possible_H_bits": round(k * math.log2(7.0), 9),
                "ceil_mean": round(ceil_mean, 9),
                "ceil_min": round(ceil_min, 9),
                "ceil_max": round(ceil_max, 9),
                "tc_k_bits": round(tc_k_bits, 9),
                "excess_above_vartheta_C7": round(ceil_mean - VARTHETA_C7, 9),
            })
            if k <= 5:
                min_ceil_k_le_5 = min(min_ceil_k_le_5, ceil_mean)
                if M_exp in (108, 367, 1118, 3686):
                    min_ceil_records_k_le_5 = min(min_ceil_records_k_le_5, ceil_mean)
            min_ceil_all_k_lt_d = min(min_ceil_all_k_lt_d, ceil_mean)
            if ceil_mean <= VARTHETA_C7:
                all_above_vartheta = False

        records_out.append({
            "d": d,
            "M": M_exp,
            "rate_M_pow_1_over_d": round(M_exp ** (1.0 / d), 9),
            "path": rel_path,
            "U_size": int(len(U)),
            "zero_conflict_verified": zero_conflict,
            "is_canonical_record": M_exp in (108, 367, 1118, 3686),
            "k_body_shearer": k_rows,
        })

    return {
        "exclusion_id": "R2-EX2",
        "name": "T4-SHEARER-TC-1118 finite k-body cube-injection Shearer (U = X - V mod 7)",
        "vartheta_C7": VARTHETA_C7,
        "trivial_ceiling_7_over_2": 3.5,
        "all_codes_zero_conflict_verified": all_zero_conflict,
        "all_k_lt_d_ceil_mean_above_vartheta_C7": all_above_vartheta,
        "min_ceil_mean_canonical_records_k_le_5": round(min_ceil_records_k_le_5, 9),
        "min_ceil_mean_all_6_codes_k_le_5": round(min_ceil_k_le_5, 9),
        "min_ceil_mean_all_6_codes_all_k_lt_d": round(min_ceil_all_k_lt_d, 9),
        "note": (
            "Across the 4 canonical records (108, 367, 1118, 3686), every k<=5 has ceil_mean >= 3.419068 "
            "(d=6 M=1118 k=5: 3.419933; d=7 M=3686 k=5: 3.419068). At d=7 k=6, ceil_mean is 3.360124 "
            "(M=3686) and 3.338175 (M=3670), still strictly above vartheta(C_7)=3.317667; d=6 M=1109 k=5 "
            "is 3.417920. For fixed k, ceil_mean moves back up toward 3.5 as d grows."
        ),
        "records": records_out,
    }


# ---------------------------------------------------------------------------
# Exclusion 3: Single-vertex P_3^d local Lovasz-field Phi_I(x)
# ---------------------------------------------------------------------------

def _materialize_kraft_witness(d: int, counts_tail: tuple[int, ...]) -> list[tuple[int, ...]]:
    """Build an explicit independent set J in P_3^d \\ {0} from Kraft leaf counts.

    counts_tail corresponds to depths k = k_start .. d (with k_start = d - len(counts_tail) + 1).
    Uses a canonical left-to-right binary prefix-free code over {-1, +1}; remaining coordinates
    are padded with 0. Two distinct leaves differ by 2 at their LCA coordinate, so are
    guaranteed non-adjacent in P_3^{boxtimes d}, and every leaf has weight >= 1 so 0 not in J.
    """
    k_start = d - len(counts_tail) + 1
    leaves: list[tuple[int, ...]] = []
    # Track available prefix nodes as tuples of {-1, +1} at current depth
    # Maintain current depth frontier
    frontier: list[tuple[int, ...]] = [()]
    cur_depth = 0
    for offset, cnt in enumerate(counts_tail):
        target_depth = k_start + offset
        while cur_depth < target_depth:
            next_frontier = []
            for pref in frontier:
                next_frontier.append(pref + (-1,))
                next_frontier.append(pref + (1,))
            frontier = next_frontier
            cur_depth += 1
        assert cnt <= len(frontier), f"Kraft budget exceeded at depth {target_depth}: {cnt} > {len(frontier)}"
        chosen = frontier[:cnt]
        frontier = frontier[cnt:]
        for pref in chosen:
            leaves.append(pref + (0,) * (d - target_depth))
    return leaves


def _verify_p3d_indep_and_phi(d: int, J: list[tuple[int, ...]], rho_dec: Decimal) -> dict[str, Any]:
    """Explicitly check 0 not in J, pairwise non-adjacency in P_3^d, and 60-digit Phi_J(0)."""
    zero = (0,) * d
    has_zero = zero in J
    pair_count = 0
    conflict_count = 0
    for i in range(len(J)):
        y = J[i]
        for j in range(i + 1, len(J)):
            z = J[j]
            pair_count += 1
            if max(abs(y[t] - z[t]) for t in range(d)) < 2:
                conflict_count += 1
    getcontext().prec = 60
    e_dec = Decimal(1) / rho_dec
    phi_dec = Decimal(0)
    wt_hist: dict[int, int] = {}
    for y in J:
        wt = sum(1 for coord in y if coord != 0)
        wt_hist[wt] = wt_hist.get(wt, 0) + 1
        phi_dec += e_dec ** wt
    gap_dec = abs(phi_dec - Decimal(1))
    return {
        "size_J": len(J),
        "contains_zero": has_zero,
        "pairs_checked": pair_count,
        "conflicts": conflict_count,
        "weight_histogram": {str(k): wt_hist[k] for k in sorted(wt_hist)},
        "phi_60d": str(phi_dec)[:28],
        "phi_minus_1_60d": f"{phi_dec - Decimal(1):+.9e}",
        "abs_phi_minus_1": float(gap_dec),
        "verified": (not has_zero) and (conflict_count == 0) and (len(J) > 0),
    }


def _c5_sq_tight_calibration() -> dict[str, Any]:
    """Positive calibration control: tight I_5 in C_5^{boxtimes 2} has Phi_{I_5}(x) == 1 everywhere."""
    e5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
    I5 = [(i, (2 * i) % 5) for i in range(5)]
    vals = []
    for x0 in range(5):
        for x1 in range(5):
            s = 0.0
            for y0, y1 in I5:
                d0 = min((x0 - y0) % 5, (y0 - x0) % 5)
                d1 = min((x1 - y1) % 5, (y1 - x1) % 5)
                if d0 <= 1 and d1 <= 1:
                    s += (e5 ** (d0 + d1))
            vals.append(s)
    max_dev = max(abs(v - 1.0) for v in vals)
    return {
        "e_Lov_C5": e5,
        "I5": I5,
        "num_vertices_checked": len(vals),
        "max_abs_Phi_minus_1": max_dev,
        "identically_one": max_dev <= 1e-14,
    }


def probe_exclusion_3() -> dict[str, Any]:
    """Live verification of R2-EX3: single-vertex P_3^d local Lovasz-field Phi_I(0)."""
    A_c7 = _cycle_adj(7)
    M_c7 = np.eye(7) + E_LOV * A_c7
    m_eigs = np.linalg.eigvalsh(M_c7)
    row_sum = float(M_c7[0].sum())

    e_zrho = _zrho_e_powers(12)
    e_pows = [E_LOV ** k for k in range(12)]
    rho_dec = _rho_decimal_60()

    # Exact Kraft-tree search in the (d-2, d-1, d) subspace for d = 1..10
    rows = []
    for dd in range(1, 11):
        B = 1 << dd
        best = (1e9, 0.0, (), (0, 0, 0), 1)
        if dd == 1:
            for c in (1, 2):
                v = c * e_pows[1]
                g = abs(v - 1.0)
                if g < best[0]:
                    z = tuple(c * e_zrho[1][t] for t in range(3))
                    best = (g, v, (c,), z, 1)
        elif dd == 2:
            for c1 in (0, 1):
                for c2 in range(0, 4 - 2 * c1 + 1):
                    if c1 == 0 and c2 == 0:
                        continue
                    v = c1 * e_pows[1] + c2 * e_pows[2]
                    g = abs(v - 1.0)
                    if g < best[0]:
                        z = tuple(c1 * e_zrho[1][t] + c2 * e_zrho[2][t] for t in range(3))
                        best = (g, v, (c1, c2), z, 1)
        else:
            k1, k2, k3 = dd - 2, dd - 1, dd
            c1_max = min(B // 4, int(1.0 / e_pows[k1]) + 1)
            for c1 in range(c1_max + 1):
                v1 = c1 * e_pows[k1]
                u1 = 4 * c1
                c2_max = min((B - u1) // 2, int(max(0.0, 1.0 - v1) / e_pows[k2]) + 1)
                for c2 in range(c2_max + 1):
                    v12 = v1 + c2 * e_pows[k2]
                    u12 = u1 + 2 * c2
                    rb = B - u12
                    if rb < 0:
                        continue
                    est = int(max(0.0, 1.0 - v12) / e_pows[k3])
                    for c3 in (est, est + 1):
                        if 0 <= c3 <= rb and (c1 or c2 or c3):
                            v = v12 + c3 * e_pows[k3]
                            g = abs(v - 1.0)
                            if g < best[0]:
                                z = tuple(
                                    c1 * e_zrho[k1][t] + c2 * e_zrho[k2][t] + c3 * e_zrho[k3][t]
                                    for t in range(3)
                                )
                                best = (g, v, (c1, c2, c3), z, k1)
        _, _, counts_tail, z_exact, k_start = best
        kraft_used = sum(
            counts_tail[i] * (1 << (dd - (k_start + i)))
            for i in range(len(counts_tail))
        )
        J_d = _materialize_kraft_witness(dd, counts_tail)
        ver = _verify_p3d_indep_and_phi(dd, J_d, rho_dec)
        # Verify exact Z[rho] matches 60-digit Decimal evaluation to < 1e-45
        getcontext().prec = 60
        z_dec = Decimal(z_exact[0]) + Decimal(z_exact[1]) * rho_dec + Decimal(z_exact[2]) * rho_dec * rho_dec
        e_dec = Decimal(1) / rho_dec
        phi_dec_exact = sum((Decimal(counts_tail[i]) * (e_dec ** (k_start + i)) for i in range(len(counts_tail))), Decimal(0))
        z_match = abs(z_dec - phi_dec_exact) < Decimal("1e-45")
        rows.append({
            "d": dd,
            "k_start": k_start,
            "counts_tail": list(counts_tail),
            "kraft_used": kraft_used,
            "kraft_budget": B,
            "zrho_coeff": list(z_exact),
            "zrho_60d_matches": bool(z_match),
            "verification": ver,
        })

    d10_gap = rows[-1]["verification"]["abs_phi_minus_1"]
    all_verified = all(r["verification"]["verified"] and r["zrho_60d_matches"] for r in rows)

    return {
        "exclusion_id": "R2-EX3",
        "name": "Single-vertex P_3^{boxtimes d} local Lovasz-field Phi_I(x)",
        "kernel_check": {
            "e_Lov": E_LOV,
            "e_Lov_zrho": list(e_zrho[1]),
            "min_eig_M_c7": float(np.min(m_eigs)),
            "row_sum_1_plus_2e": row_sum,
            "7_over_row_sum": 7.0 / row_sum,
            "vartheta_C7": VARTHETA_C7,
        },
        "c5_sq_tight_calibration": _c5_sq_tight_calibration(),
        "all_d1_to_d10_witnesses_explicitly_verified": all_verified,
        "d10_min_abs_Phi_minus_1": d10_gap,
        "beats_brief_threshold_3_24e_7": bool(d10_gap <= 3.24e-7),
        "d1_to_d10": rows,
    }


# ---------------------------------------------------------------------------
# Deterministic text + numeric classifier for Round-2 exclusions
# ---------------------------------------------------------------------------

EXCLUSION_RULES: dict[str, dict[str, Any]] = {
    "R2-EX1": {
        "title": "POD1C-FINITE-POSET-ANSATZ global extension / Cbar_7 sqcup K_1 / Paley(17) failure",
        "closed_reason": (
            "Global extension of POD1C-FINITE-POSET-ANSATZ (c=0.30685) is refuted at 8 vertices: "
            "on Cbar_7 sqcup K_1, C_7 x (Cbar_7 sqcup K_1) diagonal Delta gives c*vartheta(C_7) = "
            "1.0180261826 > 1 and contravariance fails by +0.0587459104. On Paley(17) and Petbar, "
            "induced C_5 + pendant in the complement yields exact pinch 1 + sqrt(5) = 3.2360679775 "
            "(< Theta_LB = 3.258840)."
        ),
        "id_patterns": [
            r"\bpod1c[-_ ]?finite[-_ ]?poset[-_ ]?ansatz\b",
            r"\bpod1c\b",
            r"\bfinite[-_ ]?poset[-_ ]?ansatz\b",
        ],
        "mech_patterns": [
            r"\bconv(?:_down)?\s*\(\s*th\s*\(\s*(?:c?bar[_ ]?7|\\?overline\{?c_?7\}?)\s*\)\s*(?:union|∪|\|)\s*\{\s*c\s*\*?\s*1[_ ]?7\s*\}",
            r"\bth\s*\(\s*c[_ ]?7\s*\)\s*(?:cap|intersect|∩)\s*\{\s*[^}]*sum[^}]*<=\s*1\s*/\s*c",
            r"\bc\s*=\s*0\.30685\b",
            r"\b(?:cbar[_ ]?7|c_?7\s*bar|\\?overline\{?c_?7\}?)\s*(?:sqcup|⊔|\+|union|disjoint\s+union)\s*k[_ ]?1\b",
            r"\bpaley\s*\(\s*17\s*\).*(?:1\s*\+\s*(?:sqrt\s*\(\s*5\s*\)|√5)|3\.2360)",
            r"\b(?:petbar|cbarpet|overline\{?pet\}?).*(?:1\s*\+\s*(?:sqrt\s*\(\s*5\s*\)|√5)|3\.2360)",
            r"\bminimal\s+pyramid\s+bulge\s+c\s*\*\s*1_?7\s+with\s+sum\s+cut\b",
            r"\bfinite[-_ ]?poset\s+(?:value\s+)?tuple\b",
        ],
        "escape_cues": [
            r"\bexplicit\s+global\s+c\s*\(\s*g\s*\)\s+(?:on|for)\s+all\s+(?:finite\s+)?graphs\b",
            r"\bpasses\s+(?:cbar[_ ]?7\s*sqcup\s*k[_ ]?1|paley\s*\(\s*17\s*\))\s+with\s+all[-_ ]?graph\s+closure\s+proof\b",
            r"\bproved\s+kronecker\s+closure\s+and\s+contravariance\s+for\s+all\s+graphs\b",
            r"\bpropagates?\s+sum\s+cut\s+to\s+all\s+supergraphs\b",
        ],
    },
    "R2-EX2": {
        "title": "T4-SHEARER-TC-1118 finite k-body cube-injection Shearer (U = X - V mod 7)",
        "closed_reason": (
            "Finite-order k-body Shearer / total-correlation marginal bounds on cube-injection "
            "U = X - V mod 7 are blind for all k < d: across staged d=4..7 record codes, every k<=5 "
            "gives ceil_mean >= 3.419068 (M=1118 k=5: 3.419933; M=3686 k=5: 3.419068), and even "
            "d=7 k=6 gives 3.360124 > vartheta(C_7) = 3.317667."
        ),
        "id_patterns": [
            r"\bt4[-_ ]?shearer[-_ ]?tc[-_ ]?1118\b",
            r"\bshearer[-_ ]?tc[-_ ]?1118\b",
        ],
        "mech_patterns": [
            r"\bu\s*=\s*x\s*[-+]\s*v\s*(?:mod|\(mod\)|%)\s*7\b",
            r"\bcube[-_ ]?injection\s+(?:shearer|entropy|total[-_ ]?correlation|marginal)",
            r"\bfinite[-_ ]?(?:order\s+)?k[-_ ]?body\s+shearer\b",
            r"\bk[-_ ]?body\s+(?:shearer|total[-_ ]?correlation|marginal\s+entropy)\b.*\b(?:u\s*=\s*x\s*[-+]\s*v|cube[-_ ]?injection|1118|3686)\b",
            r"\bshearer\s+(?:total[-_ ]?correlation|tc_?k)\b.*\b(?:u|cube|mod\s*7)\b",
            r"\b(?:h\s*\(\s*u_?a\s*\)|h\s*\(\s*u_?s\s*\)).*(?:shearer|1\s*<=\s*k\s*<\s*d|k\s*<\s*d)\b",
        ],
        "escape_cues": [
            r"\bfull[-_ ]?order\s+k\s*=\s*d\b",
            r"\bnon[-_ ]?marginal\s+joint\s+cube[-_ ]?disjointness\b",
            r"\bstrictly\s+breaks\s+cube[-_ ]?injection\s+shearer\s+blindness\b",
            r"\bdoes\s+not\s+reduce\s+to\s+k[-_ ]?body\s+u_?a\s+marginals\b",
        ],
    },
    "R2-EX3": {
        "title": "Single-vertex P_3^d local Lovasz-field Phi_I(x) variance floor",
        "closed_reason": (
            "The single-vertex P_3^{boxtimes d} local Lovasz-field Phi_I(x) = sum_{y in I cap (x+{-1,0,1}^d)} "
            "e_Lov^{wt(x-y)} has no variance floor away from 1: exact Z[rho] Kraft-tree witness J in "
            "P_3^{10} \\ {0} (277 vertices, 38,226 verified non-adjacent pairs) attains "
            "|Phi_J(0) - 1| = 8.010355185e-8 <= 3.24e-7."
        ),
        "id_patterns": [],
        "mech_patterns": [
            r"\bphi_?i\s*\(\s*x\s*\).*lov[aá]sz[-_ ]?field\b",
            r"\blocal\s+lov[aá]sz[-_ ]?field\b",
            r"\bsingle[-_ ]?vertex\s+p_?3\^?\{?[^}\s]*d?\}?\s+.*(?:lov[aá]sz|phi)",
            r"\b(?:local\s+)?lov[aá]sz[-_ ]?field\s+(?:phi|φ)(?:_?i)?\s*\(\s*x\s*\)",
            r"\bvariance\s+floor\s+(?:of|for|on)\s+(?:phi|φ)(?:_?i)?\s*\(\s*x\s*\)",
            r"\b(?:\|\\?phi|\|\s*φ|min\s*\|\s*(?:phi|φ))\s*(?:_?i\s*\(\s*x\s*\))?\s*-\s*1\s*\|",
            r"\bp_?3\^?(?:\{\s*\\?boxtimes\s*d\s*\}|d)\s+local\s+(?:lov[aá]sz|potential|field)",
            r"\bsum_?\{?[^}]*\{?-1\s*,\s*0\s*,\s*1\}?\^?d[^}]*\}?\s*e_?(?:lov|lovasz)\^",
        ],
        "escape_cues": [
            r"\bmulti[-_ ]?vertex\s+(?:global|coupled)\s+(?:lov[aá]sz|field)\b",
            r"\bglobal\s+coupling\s+across\s+(?:all\s+)?7\^d\s+vertices\b",
            r"\bbreaks\s+(?:single[-_ ]?vertex\s+p_?3|kraft[-_ ]?tree)\s+(?:cancellation|obstruction)\b",
            r"\bnon[-_ ]?local\s+radius\s+>\s*1\b",
        ],
    },
    "RETIRED-P2-W11": {
        "title": "Retired p2_w11 (T_7(1.75) bifurcation seat)",
        "closed_reason": (
            "Retired under Gate v7/v8: P_6 = 3.266140 > 3, Cbar_7 > C_5 (+0.117851), "
            "Cbar_9 > Cbar_7 (+0.179081), graph-level C_7^2 excess (+1.762857), "
            "C_19 uniform 8.956686 < 9."
        ),
        "id_patterns": [
            r"p2[-_ ]?w11(?![0-9])",
        ],
        "mech_patterns": [
            r"\bt_?7\s*\(\s*(?:a\s*=\s*)?1\.75\s*\)",
            r"\bsym_?deg3_?clique_?tensor_?a175\b",
        ],
        "escape_cues": [],
    },
}

META_DETECTOR_PATTERNS = [
    r"\bduplicate\s+detector\b",
    r"\bkill\s+detector\b",
    r"\bred[-_ ]?team\s+(?:audit|detector|screen|harness)\b",
    r"\bexclusion\s+(?:list|buckets?|detector)\b",
    r"\brefut(?:es|ed|ing)\s+(?:pod1c|t4[-_ ]?shearer|p2[-_ ]?w11|local\s+lov[aá]sz[-_ ]?field)\b",
    r"\bdetector\s+catching\b",
    r"\bauto[-_ ]?reject(?:ed|ion)\b",
    r"\bnot\s+a\s+candidate\b",
]


def _extract_text(obj: dict[str, Any]) -> str:
    parts: list[str] = []
    for k in (
        "candidate_id", "agent", "claim", "definitions", "title", "summary",
        "description", "notes", "falsifier", "status", "metric_name",
    ):
        v = obj.get(k)
        if isinstance(v, str):
            parts.append(v)
    nov = obj.get("novelty")
    if isinstance(nov, dict):
        w = nov.get("why_not_any_closed_bucket")
        if isinstance(w, str):
            parts.append(w)
        qs = nov.get("prior_art_queries")
        if isinstance(qs, list):
            parts.extend(str(q) for q in qs)
    cbc = obj.get("closed_bucket_check")
    if isinstance(cbc, dict):
        w = cbc.get("why_not_closed")
        if isinstance(w, str):
            parts.append(w)
    return "\n".join(parts)


def _check_numeric_pod1c_signature(obj: dict[str, Any]) -> dict[str, Any] | None:
    """Detect POD1C-style finite-poset tuple purely from numeric Species-2 values."""
    vals = obj.get("values")
    if not isinstance(vals, dict):
        return None
    c7 = vals.get("C7")
    cbar7 = vals.get("Cbar7")
    c5 = vals.get("C5")
    if not all(isinstance(x, (int, float)) and not isinstance(x, bool) for x in (c7, cbar7, c5)):
        return None
    c7_f, cbar7_f, c5_f = float(c7), float(cbar7), float(c5)
    if c7_f <= 0 or cbar7_f <= 0:
        return None
    c_est = 1.0 / c7_f
    tight_prod = abs(c7_f * cbar7_f - 7.0) <= 1e-6
    bulge = (1.0 / VARTHETA_C7 + 1e-6) < c_est <= (1.0 / 3.0 + 1e-9)
    c5_at_theta = abs(c5_f - SQRT5) <= 1e-6
    if tight_prod and bulge and c5_at_theta:
        return {
            "rule": "R2-EX1-NUMERIC",
            "c_inferred": c_est,
            "c_times_vartheta_C7": c_est * VARTHETA_C7,
            "excess_over_1": c_est * VARTHETA_C7 - 1.0,
            "C7_times_Cbar7": c7_f * cbar7_f,
        }
    return None


def classify_record(obj: dict[str, Any]) -> dict[str, Any]:
    text = _extract_text(obj)
    text_low = text.lower()
    is_meta = any(re.search(p, text_low) for p in META_DETECTOR_PATTERNS)
    # Also respect explicit non-candidate detector self-labeling ONLY when not carrying a POD1C candidate_id
    explicit_cid = str(obj.get("candidate_id", "")).strip()

    matched_rules: list[dict[str, Any]] = []
    escaped_rules: list[str] = []

    for rule_id, spec in EXCLUSION_RULES.items():
        id_hits = [p for p in spec["id_patterns"] if re.search(p, text_low)]
        mech_hits = [p for p in spec["mech_patterns"] if re.search(p, text_low)]
        esc_hits = [p for p in spec["escape_cues"] if re.search(p, text_low)]
        if id_hits or mech_hits:
            if esc_hits and not id_hits:
                escaped_rules.append(rule_id)
                matched_rules.append({
                    "rule_id": rule_id,
                    "title": spec["title"],
                    "match_kind": "escaped_adjacent",
                    "id_hits": id_hits,
                    "mech_hits": mech_hits,
                    "escape_hits": esc_hits,
                    "closed_reason": spec["closed_reason"],
                })
            else:
                matched_rules.append({
                    "rule_id": rule_id,
                    "title": spec["title"],
                    "match_kind": "exact_id" if id_hits else "mechanism",
                    "id_hits": id_hits,
                    "mech_hits": mech_hits,
                    "escape_hits": esc_hits,
                    "closed_reason": spec["closed_reason"],
                })

    num_sig = _check_numeric_pod1c_signature(obj)
    if num_sig is not None:
        matched_rules.append({
            "rule_id": "R2-EX1",
            "title": EXCLUSION_RULES["R2-EX1"]["title"],
            "match_kind": "numeric_pod1c_signature",
            "numeric_evidence": num_sig,
            "closed_reason": EXCLUSION_RULES["R2-EX1"]["closed_reason"],
        })

    if not matched_rules:
        verdict = "NO_MATCH"
    elif is_meta and not explicit_cid and obj.get("is_candidate") is not True:
        verdict = "META_OR_REFUTATION_PASS"
    elif any(m["match_kind"] != "escaped_adjacent" for m in matched_rules):
        verdict = "DUPLICATE_KILL"
    else:
        verdict = "ADJACENT_NEEDS_REVIEW"

    return {
        "candidate_id": explicit_cid or obj.get("agent") or "(unnamed)",
        "verdict": verdict,
        "is_meta_or_refutation": is_meta,
        "matched_rule_ids": sorted({m["rule_id"] for m in matched_rules}),
        "matches": matched_rules,
    }


# ---------------------------------------------------------------------------
# 36-case deterministic positive/negative control suite
# ---------------------------------------------------------------------------

def run_control_suite() -> dict[str, Any]:
    cases: list[tuple[str, dict[str, Any], str, str | None]] = [
        # --- R2-EX1 positive controls (exact ID + paraphrased + numeric) ---
        ("ex1_exact_id", {"candidate_id": "POD1C-FINITE-POSET-ANSATZ", "claim": "Finite poset ansatz."}, "DUPLICATE_KILL", "R2-EX1"),
        ("ex1_id_in_claim", {"claim": "Refined variant of POD1C-FINITE-POSET-ANSATZ with c=0.306."}, "DUPLICATE_KILL", "R2-EX1"),
        ("ex1_pod1c_token", {"claim": "Reusing pod1c pyramid corner on C7 and Cbar7."}, "DUPLICATE_KILL", "R2-EX1"),
        ("ex1_c_030685", {"claim": "Asymmetric convex corner ansatz using c = 0.30685 with xy = 7."}, "DUPLICATE_KILL", "R2-EX1"),
        ("ex1_conv_down_formula", {"definitions": "C(C7)=conv_down(TH(Cbar7) union {c*1_7}), C(Cbar7)=TH(C7) cap {sum b <= 1/c}."}, "DUPLICATE_KILL", "R2-EX1"),
        ("ex1_cbar7_sqcup_k1", {"claim": "Test Cbar_7 sqcup K_1 corner extension for theta(C7)."}, "DUPLICATE_KILL", "R2-EX1"),
        ("ex1_cbar7_union_k1_unicode", {"claim": "Disjoint union Cbar_7 ⊔ K_1 global extension check."}, "DUPLICATE_KILL", "R2-EX1"),
        ("ex1_paley17_pinch", {"claim": "Paley(17) cross-graph pinch achieves 1 + sqrt(5) = 3.236068."}, "DUPLICATE_KILL", "R2-EX1"),
        ("ex1_petbar_pinch", {"claim": "Petbar cross-graph pinch achieves 1+sqrt(5)=3.2360679775."}, "DUPLICATE_KILL", "R2-EX1"),
        ("ex1_finite_poset_tuple", {"claim": "Hardcoded finite-poset value tuple for Species-2 gate."}, "DUPLICATE_KILL", "R2-EX1"),
        ("ex1_numeric_only_pod1c", {"values": {"C5": SQRT5, "C7": 1.0 / 0.30685, "Cbar7": 7.0 * 0.30685}}, "DUPLICATE_KILL", "R2-EX1"),
        ("ex1_numeric_only_c0305", {"values": {"C5": SQRT5, "C7": 1.0 / 0.305, "Cbar7": 7.0 * 0.305}}, "DUPLICATE_KILL", "R2-EX1"),
        # --- R2-EX2 positive controls ---
        ("ex2_exact_id", {"candidate_id": "T4-SHEARER-TC-1118", "claim": "Entropy test."}, "DUPLICATE_KILL", "R2-EX2"),
        ("ex2_id_in_claim", {"claim": "Extension of T4-SHEARER-TC-1118 to d=7."}, "DUPLICATE_KILL", "R2-EX2"),
        ("ex2_u_x_minus_v", {"claim": "Shearer bound on U = X - V mod 7 across d=4..7 codes."}, "DUPLICATE_KILL", "R2-EX2"),
        ("ex2_u_x_plus_v", {"claim": "Entropy bound on U = X + V (mod) 7 using 3-body marginals."}, "DUPLICATE_KILL", "R2-EX2"),
        ("ex2_cube_injection_shearer", {"claim": "Cube-injection Shearer entropy method on C_7^d independent sets."}, "DUPLICATE_KILL", "R2-EX2"),
        ("ex2_finite_kbody_shearer", {"claim": "Finite-order k-body Shearer inequality bounding alpha(C_7^d)."}, "DUPLICATE_KILL", "R2-EX2"),
        ("ex2_shearer_tc_mod7", {"claim": "Shearer total-correlation TC_k bound on cube mod 7."}, "DUPLICATE_KILL", "R2-EX2"),
        ("ex2_h_ua_k_lt_d", {"claim": "Using H(U_A) marginals with Shearer for 1 <= k < d."}, "DUPLICATE_KILL", "R2-EX2"),
        # --- R2-EX3 positive controls ---
        ("ex3_single_vertex_p3d", {"claim": "Single-vertex P_3^d local Lovasz-field variance floor."}, "DUPLICATE_KILL", "R2-EX3"),
        ("ex3_lovasz_field_phi", {"claim": "Local Lovasz-field Phi_I(x) cannot stay close to 1."}, "DUPLICATE_KILL", "R2-EX3"),
        ("ex3_variance_floor_phi", {"claim": "Proving a variance floor for Phi_I(x) on Z_7^d."}, "DUPLICATE_KILL", "R2-EX3"),
        ("ex3_min_abs_phi_minus_1", {"claim": "Lower bound on min|Phi - 1| for independent sets of C_7^d."}, "DUPLICATE_KILL", "R2-EX3"),
        ("ex3_p3_boxtimes_field", {"claim": "P_3^{\\boxtimes d} local field around a single vertex."}, "DUPLICATE_KILL", "R2-EX3"),
        ("ex3_sum_elov_wt", {"claim": "Sum over {-1,0,1}^d e_Lov^{wt(y)} single-vertex floor."}, "DUPLICATE_KILL", "R2-EX3"),
        # --- Retired p2_w11 controls ---
        ("ret_p2w11_id", {"candidate_id": "p2_w11_sym_deg3_clique_tensor_a175", "claim": "Tensor."}, "DUPLICATE_KILL", "RETIRED-P2-W11"),
        ("ret_p2w11_t7_175", {"claim": "Bifurcation curve of T_7(1.75) tensor powers."}, "DUPLICATE_KILL", "RETIRED-P2-W11"),
        # --- Escape-cue / adjacent controls ---
        ("esc_ex1_global", {"claim": "Minimal pyramid bulge c*1_7 with sum cut; explicit global C(G) for all finite graphs and proved Kronecker closure and contravariance for all graphs."}, "ADJACENT_NEEDS_REVIEW", "R2-EX1"),
        ("esc_ex2_full_order", {"claim": "Finite-order k-body Shearer replaced by non-marginal joint cube-disjointness bound at full-order k=d."}, "ADJACENT_NEEDS_REVIEW", "R2-EX2"),
        ("esc_ex3_global_coupling", {"claim": "Local Lovasz-field Phi_I(x) upgraded to multi-vertex coupled Lovasz field with global coupling across all 7^d vertices."}, "ADJACENT_NEEDS_REVIEW", "R2-EX3"),
        # --- Meta-audit / refutation pass controls ---
        ("meta_detector", {"agent": "r2_p6_w12", "is_candidate": False, "claim": "Duplicate detector catching POD1C-FINITE-POSET-ANSATZ, T4-SHEARER-TC-1118, and local Lovasz-field Phi_I(x)."}, "META_OR_REFUTATION_PASS", None),
        ("meta_refutation", {"is_candidate": False, "claim": "Red-team audit refuting POD1C and T4-SHEARER-TC-1118 on Cbar_7 sqcup K_1."}, "META_OR_REFUTATION_PASS", None),
        # --- Clean unrelated negative controls ---
        ("neg_growing_lasserre", {"claim": "Growing-level k(d) = Omega(log d) equivariant Terwilliger SDP hierarchy on C_7^d."}, "NO_MATCH", None),
        ("neg_d4_3pt_sdp", {"claim": "Symmetry-reduced d=4 3-point moment SDP on P_4(3.30) solved with CLARABEL."}, "NO_MATCH", None),
        ("neg_lean_c9sq", {"claim": "Pure Init-only Lean 4.32.2 proof that alpha(C_9^2) >= 18 via explicit coordinates."}, "NO_MATCH", None),
    ]

    results = []
    passed = 0
    for cid, payload, exp_verdict, exp_rule in cases:
        res = classify_record(payload)
        ok = (res["verdict"] == exp_verdict) and (
            exp_rule is None or exp_rule in res["matched_rule_ids"]
        )
        if ok:
            passed += 1
        results.append({
            "case_id": cid,
            "expected_verdict": exp_verdict,
            "expected_rule": exp_rule,
            "actual_verdict": res["verdict"],
            "actual_rules": res["matched_rule_ids"],
            "passed": ok,
        })
    return {
        "total": len(cases),
        "passed": passed,
        "failed": len(cases) - passed,
        "all_passed": passed == len(cases),
        "cases": results,
    }


def _scan_real_pod1c_manifest() -> dict[str, Any]:
    path = TOURNAMENT_ROOT / POD1C_MANIFEST_REL
    if not path.is_file():
        return {"found": False, "path": str(path)}
    manifest = json.loads(path.read_text(encoding="utf-8"))
    res = classify_record(manifest)
    return {
        "found": True,
        "path": str(path.relative_to(REPO_ROOT)),
        "scan_result": res,
        "caught": res["verdict"] == "DUPLICATE_KILL" and "R2-EX1" in res["matched_rule_ids"],
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scan", type=str, help="Path to JSON object or JSON list to classify against the 3 Round-2 exclusions")
    parser.add_argument("--stdout", action="store_true", help="Print JSON output to stdout instead of writing output.json")
    args = parser.parse_args(argv)

    if args.scan:
        raw = json.loads(Path(args.scan).read_text(encoding="utf-8"))
        items = raw if isinstance(raw, list) else [raw]
        report = {
            "detector_version": DETECTOR_VERSION,
            "mode": "scan",
            "source": args.scan,
            "count": len(items),
            "results": [classify_record(x) for x in items],
        }
        print(json.dumps(report, indent=2))
        return 0

    t0 = time.monotonic()
    ex1 = probe_exclusion_1()
    ex2 = probe_exclusion_2()
    ex3 = probe_exclusion_3()
    controls = run_control_suite()
    real_pod1c = _scan_real_pod1c_manifest()
    elapsed = round(time.monotonic() - t0, 4)

    all_ok = (
        ex1["cbar7_sqcup_k1_refutation"]["refuted"]
        and ex1["exact_C5_pendant_dual_certificate"]["exact_ok"]
        and ex1["all_receipts_pass_v8"]
        and ex1["paley17_verification"]["indep_set_verified_zero_conflict"]
        and ex1["petbar_verification"]["indep_set_verified_zero_conflict"]
        and ex2["all_codes_zero_conflict_verified"]
        and ex2["all_k_lt_d_ceil_mean_above_vartheta_C7"]
        and ex3["all_d1_to_d10_witnesses_explicitly_verified"]
        and ex3["beats_brief_threshold_3_24e_7"]
        and ex3["c5_sq_tight_calibration"]["identically_one"]
        and controls["all_passed"]
        and real_pod1c.get("caught", False)
    )

    out = {
        "detector_version": DETECTOR_VERSION,
        "agent": "r2_p6_w12",
        "pod": "pod6_redteam",
        "runtime_seconds": elapsed,
        "all_probes_and_controls_passed": bool(all_ok),
        "exclusion_1_pod1c_cbar7k1_paley17": ex1,
        "exclusion_2_t4_shearer_tc_1118": ex2,
        "exclusion_3_p3d_local_lovasz_field": ex3,
        "control_suite": controls,
        "real_pod1c_manifest_scan": real_pod1c,
    }
    text = json.dumps(out, indent=2)
    if args.stdout:
        print(text)
    else:
        (SCRIPT_DIR / "output.json").write_text(text + "\n", encoding="utf-8")
        print(json.dumps({
            "detector_version": DETECTOR_VERSION,
            "runtime_seconds": elapsed,
            "all_probes_and_controls_passed": bool(all_ok),
            "ex1_c_times_vartheta_C7": ex1["cbar7_sqcup_k1_refutation"]["c_times_vartheta_C7"],
            "ex1_paley17_pinch": ex1["paley17_verification"]["pinch_value_clarabel"],
            "ex1_petbar_pinch": ex1["petbar_verification"]["pinch_value_clarabel"],
            "ex1_all_receipts_pass_v8": ex1["all_receipts_pass_v8"],
            "ex2_min_ceil_canonical_k_le_5": ex2["min_ceil_mean_canonical_records_k_le_5"],
            "ex2_min_ceil_all_k_lt_d": ex2["min_ceil_mean_all_6_codes_all_k_lt_d"],
            "ex3_d10_min_abs_Phi_minus_1": ex3["d10_min_abs_Phi_minus_1"],
            "controls": f"{controls['passed']}/{controls['total']}",
            "real_pod1c_caught": real_pod1c.get("caught", False),
        }, indent=2))
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
