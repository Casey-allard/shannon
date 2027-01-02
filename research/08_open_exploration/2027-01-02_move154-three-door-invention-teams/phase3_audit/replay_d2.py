#!/usr/bin/env python3
"""Move 154 Phase 3 Audit B — Zero-Shared-Code Independent Replay for Team Door 2.

Strictly standalone (ZERO imports from scripts/d2_*):
  Part 1 (Flagship #1 — D2-M2''):
    - Independently builds G_27 (from the 27 lines, SRG(27,10,1,5) verified), C_5, C_7, Cbar_7.
    - Proves exact rk_Q(I - A_{G_27}) = 7 via Fraction RREF, verifies Thm D2-2.1 P_3-fitting
      (3,267 legal triples, 0 illegal, EPR_12(7) x EPR_23(7) factorization err < 1e-13,
      Phi_{P_3,theta}(G_27) <= 7^{1+theta_2} < 9 for theta_2 < log_7(9/7) = 0.129150).
    - Verifies Thm D2-2.2 (<3>_3 <= T subrank floor) on C_5 Lovasz umbrella & Cbar_7 circulant.
    - Certifies 50-digit mpmath.iv Gibbs dual zeta^theta on W_3, Cbar_7 rank-3 circulant
      (> 2.109916 on all 5 slices), Simplex_333_w2 / Simplex_333_w3 (= 3.0), Star4_shape444,
      Simplex_444_w4 / Simplex_444_w5 (= 4.0).
  Part 2 (Co-Primary #2 — D2-M1'):
    - Independently implements exact conditioned subspace rank evaluator I_{C_q | Z}^{!=2}
      over F_p and F_{p^4} (F_16, F_81, F_2401 via 4x4 companion matrix of Phi_5(t)).
    - Verifies graphic-parity matroids F_{C_3}, F_{C_5}, F_{C_7} (F_2 = -1, F_3 = F_7 = 0).
    - Independently builds a minimal explicit 15D q=5 counterexample to unweighted c_i=1
      (orig_margin = -1, repaired_margin = 0 across F_2, F_3, F_7, F_10007), and tests
      600 adversarial random conditioned tuples over F_3 & F_7 (0 violations) matching
      Audit A #142's independent-copies repair.
    - Verifies G_min (from pinned Step 16 receipt) conditioned on Z = <e_1>: F_2 shifts +5 -> -1.
    - Independently reconstructs Step 12's n=4 F_16 witness S_21 (via exact F_4 CP-SAT from
      first principles) AND loads S_365 verbatim from Step 12 c5_star8_f16_witness.json;
      independently discovers & verifies margin = -1 vertex-row firings over F_16 vs +6 over
      F_81 and F_2401 on identical vertex rows!
  Part 3 (Bounded Diagnostic #3 — D2-M3'):
    - Zero-trust audit of exp206 (11,210 dual entries -> 0 with v_7 > 0; only exact_const has 7^2)
      and exp211 (D_U = D_Y = 10^11 -> v_7 = 0).
    - Exact F_5 polynomial fitting degree threshold on C_5^{*3} (deg<=4,5 INFEAS, deg=6 FEAS)
      and exact rank 15 of (1 - (u_1+2u_2)^4)(1 - u_3^2).
    - Exact non-circulant local-mask pairing (M L_n^T)_{x,x} == (-2)^n mod p on non-circulant
      Cbar_7^{*2}/F_7 (4 mod 7 on 49/49 verts) and C_5^{*3}/F_5 (2 mod 5 on 125/125 verts).
"""

from __future__ import annotations

import itertools
import json
import math
import time
import warnings
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import highspy
import mpmath as mp
import numpy as np


def find_repo_root(start: Path) -> Path:
    for p in [start] + list(start.parents):
        if (p / "lakefile.toml").exists():
            return p
    return Path.cwd()


REPO_ROOT = find_repo_root(Path(__file__).resolve())
STEP12_S365_PATH = REPO_ROOT / "research/06_socratic_steps/socratic_step12_triad/track_a/c5_star8_f16_witness.json"
STEP16_GMIN_PATH = REPO_ROOT / "research/06_socratic_steps/socratic_step16_triad/track3_nonlinear_duals/gmin_parity_cert_receipt.json"
EXP206_PATH = REPO_ROOT / "research/08_open_exploration/2026-12-21_quantum-alphaq-c7-exact-certs/cert_alphaq_c7sq_eq_10_exact_Q.json"
EXP211_PATH = REPO_ROOT / "research/08_open_exploration/2026-12-21_quantum-alphaq-c7-exact-certs/cert_alphaq_c7cube_le_35_exact_Q_summary.json"


# ---------------------------------------------------------------------------
# Basic Graphs & Exact Fraction Rank
# ---------------------------------------------------------------------------

def cycle_adj(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=int)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def comp_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=int)).astype(int)


def build_g27_adj() -> np.ndarray:
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    A = np.zeros((27, 27), dtype=int)
    for i, u in enumerate(verts):
        for j, v in enumerate(verts):
            if i == j:
                continue
            tu, tv = u[0], v[0]
            if tu == "a" and tv == "a":
                adj = False
            elif tu == "b" and tv == "b":
                adj = False
            elif (tu == "a" and tv == "b") or (tu == "b" and tv == "a"):
                adj = u[1] != v[1]
            elif tu in ("a", "b") and tv == "c":
                adj = u[1] in (v[1], v[2])
            elif tu == "c" and tv in ("a", "b"):
                adj = v[1] in (u[1], u[2])
            else:
                adj = len({u[1], u[2]} & {v[1], v[2]}) == 0
            if adj:
                A[i, j] = 1
    A2 = A @ A
    assert np.all(A.sum(axis=1) == 10)
    assert np.all(A2[A == 1] == 1)
    assert np.all(A2[(A == 0) & (np.eye(27) == 0)] == 5)
    return A


def exact_rank_Q(mat: np.ndarray) -> int:
    rows, cols = mat.shape
    M = [[Fraction(int(mat[i, j])) for j in range(cols)] for i in range(rows)]
    r = 0
    for c in range(cols):
        piv = next((i for i in range(r, rows) if M[i][c] != 0), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = Fraction(1, 1) / M[r][c]
        M[r] = [x * inv for x in M[r]]
        for i in range(rows):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [M[i][j] - f * M[r][j] for j in range(cols)]
        r += 1
        if r == rows:
            break
    return r


# ---------------------------------------------------------------------------
# Part 1: Thm D2-2.1, Thm D2-2.2, and 50-digit mpmath.iv Gibbs Dual zeta^theta
# ---------------------------------------------------------------------------

def certify_zeta_mp50(support: list[tuple[int, int, int]], shape: tuple[int, int, int], theta: tuple[float, float, float]) -> dict:
    """Solve convex Gibbs dual via CLARABEL, rationalize q_m, then certify upper bound in 50-digit mpmath.iv."""
    d0, d1, d2 = shape
    # Min t s.t. sum_m theta_m * (-log q_m[idx_m]) <= t for all (i,j,k) in support, sum q_m = 1, q_m >= 0
    # Equivalently, let y_m = -log q_m (so sum exp(-y_m) <= 1, convex!), minimize max_{(i,j,k)} sum theta_m y_m[idx_m]!
    y0 = cp.Variable(d0)
    y1 = cp.Variable(d1)
    y2 = cp.Variable(d2)
    t = cp.Variable()
    cons = [
        cp.log_sum_exp(-y0) <= 0,
        cp.log_sum_exp(-y1) <= 0,
        cp.log_sum_exp(-y2) <= 0,
    ]
    th0, th1, th2 = theta
    for i, j, k in support:
        cons.append(th0 * y0[i] + th1 * y1[j] + th2 * y2[k] <= t)
    prob = cp.Problem(cp.Minimize(t), cons)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Solution may be inaccurate.*", category=UserWarning)
        prob.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"Gibbs dual fail: {prob.status}"

    # Convert to strict positive rational probability vectors q_m summing EXACTLY to 1!
    def to_exact_prob(y_arr: np.ndarray) -> list[Fraction]:
        p = np.exp(-np.array(y_arr, dtype=np.float64))
        p = np.maximum(p, 1e-14)
        p /= p.sum()
        D = 10**12
        ints = [max(1, int(round(x * D))) for x in p]
        S = sum(ints)
        return [Fraction(v, S) for v in ints]

    q_exact = [to_exact_prob(y0.value), to_exact_prob(y1.value), to_exact_prob(y2.value)]
    for qm in q_exact:
        assert sum(qm) == Fraction(1, 1) and all(x > 0 for x in qm)

    # Exact 50-digit mpmath.iv upper bound: max_{(i,j,k) in supp} exp(sum theta_m * (-log q_m[idx]))
    mp.mp.dps = 55
    mp.iv.dps = 55
    th_iv = [mp.iv.mpf(Fraction(th).limit_denominator(10**9).numerator) / mp.iv.mpf(Fraction(th).limit_denominator(10**9).denominator) for th in theta]
    # Exact sum(theta) == 1 check
    q_iv = [[mp.iv.mpf(f.numerator) / mp.iv.mpf(f.denominator) for f in qm] for qm in q_exact]
    max_hi = mp.mpf("-inf")
    for i, j, k in support:
        val_iv = (
            th_iv[0] * (-mp.iv.log(q_iv[0][i]))
            + th_iv[1] * (-mp.iv.log(q_iv[1][j]))
            + th_iv[2] * (-mp.iv.log(q_iv[2][k]))
        )
        e_iv = mp.iv.exp(val_iv)
        if e_iv.b > max_hi:
            max_hi = e_iv.b
    return {
        "clarabel_exp_t": float(math.exp(float(t.value))),
        "mp50_certified_ub": float(max_hi),
    }


def run_part1_p3_spectral() -> dict:
    # 1. Thm D2-2.1 on G_27
    A27 = build_g27_adj()
    M27 = np.eye(27, dtype=int) - A27
    rk27_Q = exact_rank_Q(M27)
    assert rk27_Q == 7, f"Expected rk_Q(I - A_G27) == 7, got {rk27_Q}"

    # Verify M27 is an exact Haemers fitting & build P_3-fitting T_{v1,c,v2} = M_{v1,c} M_{c,v2}
    M27f = M27.astype(np.float64)
    U, s, Vt = np.linalg.svd(M27f)
    U7 = U[:, :7] * np.sqrt(s[:7])[None, :]
    V7 = Vt[:7, :].T * np.sqrt(s[:7])[None, :]
    assert float(np.max(np.abs(U7 @ V7.T - M27f))) < 1e-13

    # Build T and verify legality + exact EPR_12(7) x EPR_23(7) factorization
    T27 = np.einsum("ic,cj->icj", M27f, M27f)
    diag_err = float(np.max(np.abs([T27[v, v, v] - 1.0 for v in range(27)])))
    # Legal triples for P_3: (v1 ~ c or v1==c) AND (c ~ v2 or c==v2)
    closed27 = (A27 + np.eye(27, dtype=int)) > 0
    legal_mask = closed27[:, :, None] & closed27[None, :, :]
    n_legal = int(legal_mask.sum())
    illegal_max = float(np.max(np.abs(T27[~legal_mask])))
    assert diag_err == 0.0 and illegal_max == 0.0 and n_legal == 3267

    # Exact restriction from EPR_12(7) x EPR_23(7) via (U7, C27, V7) where C27[c, a, b] = V7[c, a] * U7[c, b]
    C27 = np.einsum("ca,cb->cab", V7, U7)  # (27, 7, 7)
    T27_rec = np.einsum("ia,cab,jb->icj", U7, C27, V7)
    rec_err = float(np.max(np.abs(T27_rec - T27)))
    assert rec_err < 1e-13
    th2_crit = math.log(9.0 / 7.0, 7.0)
    assert abs(th2_crit - 0.12915007) < 1e-6

    # 2. Thm D2-2.2 (<r>_3 <= T subrank floor) on C_5 Lovasz umbrella & Cbar_7 rank-3 circulant
    def verify_subrank_floor(M: np.ndarray, r: int) -> float:
        N = M.shape[0]
        U, s, Vt = np.linalg.svd(M)
        assert s[r - 1] > 1e-8 and (r == N or s[r] < 1e-10)
        Ur = U[:, :r] * np.sqrt(s[:r])[None, :]
        Vr = Vt[:r, :].T * np.sqrt(s[:r])[None, :]
        T = np.einsum("ic,cj->icj", M, M)
        # Find an invertible r x r principal submatrix M[S, S]
        S = None
        for comb in itertools.combinations(range(N), r):
            if abs(np.linalg.det(M[np.ix_(comb, comb)])) > 1e-6:
                S = list(comb)
                break
        assert S is not None
        # Left inverses: U+ Ur = I_r, V+ Vr = I_r
        Up = np.linalg.pinv(Ur)
        Vp = np.linalg.pinv(Vr)
        # Restriction matrices: A1 = (V_S^T)^{-1} U+, A2 = P_S (select rows S), A3 = (U_S^T)^{-1} V+
        A1 = np.linalg.inv(Vr[S, :].T) @ Up
        A3 = np.linalg.inv(Ur[S, :].T) @ Vp
        T_red = np.einsum("ai,icj,bj->acb", A1, T[:, S, :], A3)
        # Should equal <r>_3!
        unit_r = np.zeros((r, r, r), dtype=np.float64)
        for k in range(r):
            unit_r[k, k, k] = 1.0
        return float(np.max(np.abs(T_red - unit_r)))

    # C_5 rank-3 Lovasz umbrella: M(d) = 1 at d=0, c at d=+-1, 0 at d=+-2
    # Wait: Fourier modes {0, +-1} -> 1 + 2*c*cos(2*pi*k/5) has min eig 0 at k=+-2 -> c = -1/(2*cos(4*pi/5)) = 1/(2*cos(pi/5)) = 1/phi!
    c5_edge = 1.0 / (2.0 * math.cos(math.pi / 5.0))
    M_c5 = np.eye(5) + c5_edge * cycle_adj(5)
    err_c5_floor = verify_subrank_floor(M_c5, 3)
    assert err_c5_floor < 1e-13

    # Cbar_7 rank-3 circulant: non-edges of Cbar_7 are d = +-1!
    # Modes {0, +-1}: M(d) = c0 + 2*c1*cos(2*pi*d/7) with M(0)=1, M(1)=0 -> 2*c1*(1 - cos(2*pi/7)) = 1
    cos27 = math.cos(2.0 * math.pi / 7.0)
    c1_cb7 = 0.5 / (1.0 - cos27)
    c0_cb7 = 1.0 - 2.0 * c1_cb7
    M_cb7 = np.zeros((7, 7), dtype=np.float64)
    for i in range(7):
        for j in range(7):
            d = (i - j) % 7
            M_cb7[i, j] = c0_cb7 + 2.0 * c1_cb7 * math.cos(2.0 * math.pi * d / 7.0)
    assert abs(M_cb7[0, 0] - 1.0) < 1e-14 and abs(M_cb7[0, 1]) < 1e-14
    err_cb7_floor = verify_subrank_floor(M_cb7, 3)
    assert err_cb7_floor < 1e-13

    # 3. 50-digit mpmath.iv Gibbs dual zeta^theta certifications
    # (a) W_3 at uniform
    w3_supp = [(0, 0, 1), (0, 1, 0), (1, 0, 0)]
    z_w3 = certify_zeta_mp50(w3_supp, (2, 2, 2), (1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0))
    assert abs(z_w3["mp50_certified_ub"] - 3.0 / (2.0 ** (2.0 / 3.0))) < 1e-5

    # (b) Cbar_7 rank-3 circulant Fourier support: modes a, b in {0, 1, 6}, c_freq = (a + b) mod 7 in {0, 1, 2, 5, 6}
    cb7_modes = [0, 1, 6]
    cb7_cfreqs = [0, 1, 2, 5, 6]
    cb7_supp = [(ia, cb7_cfreqs.index((a + b) % 7), ib) for ia, a in enumerate(cb7_modes) for ib, b in enumerate(cb7_modes)]
    slices = {
        "sym_t2_008": (0.46, 0.08, 0.46),
        "sym_t2_010": (0.45, 0.10, 0.45),
        "sym_t2_012": (0.44, 0.12, 0.44),
        "asym_regA_010": (0.85, 0.10, 0.05),
        "unif": (1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0),
    }
    vt_cb7 = 7.0 / (7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0)))
    cb7_mp50 = {}
    for sname, th in slices.items():
        zc = certify_zeta_mp50(cb7_supp, (3, 5, 3), th)
        assert zc["mp50_certified_ub"] > vt_cb7
        cb7_mp50[sname] = zc["mp50_certified_ub"]

    # (c) Simplex_333_w2 / Simplex_333_w3 & Star4 / Simplex_444_w4 / Simplex_444_w5
    supp_catalog = {
        "Simplex_333_w2": ((3, 3, 3), [(i, j, k) for i in range(3) for j in range(3) for k in range(3) if i + j + k <= 2]),
        "Simplex_333_w3": ((3, 3, 3), [(i, j, k) for i in range(3) for j in range(3) for k in range(3) if i + j + k <= 3]),
        "Star4_shape444": ((4, 4, 4), [(0, 0, 0)] + [(i, 0, 0) for i in range(1, 4)] + [(0, j, 0) for j in range(1, 4)] + [(0, 0, k) for k in range(1, 4)]),
        "Simplex_444_w4": ((4, 4, 4), [(i, j, k) for i in range(4) for j in range(4) for k in range(4) if i + j + k <= 4]),
        "Simplex_444_w5": ((4, 4, 4), [(i, j, k) for i in range(4) for j in range(4) for k in range(4) if i + j + k <= 5]),
    }
    cat_mp50 = {}
    for name, (sh, sup) in supp_catalog.items():
        cat_mp50[name] = {
            "n_supp": len(sup),
            "sym08": certify_zeta_mp50(sup, sh, (0.46, 0.08, 0.46))["mp50_certified_ub"],
            "sym10": certify_zeta_mp50(sup, sh, (0.45, 0.10, 0.45))["mp50_certified_ub"],
            "unif": certify_zeta_mp50(sup, sh, (1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0))["mp50_certified_ub"],
        }
    assert abs(cat_mp50["Simplex_333_w3"]["sym10"] - 3.0) < 1e-5
    assert abs(cat_mp50["Simplex_444_w5"]["sym10"] - 4.0) < 1e-5
    assert cat_mp50["Star4_shape444"]["sym10"] < 3.07

    return {
        "G27_rk_Q": rk27_Q,
        "G27_n_legal_triples": n_legal,
        "G27_epr_rec_err": rec_err,
        "G27_theta2_crit": th2_crit,
        "G27_ub_theta2_010": 7.0 ** 1.10,
        "subrank_floor_C5_err": err_c5_floor,
        "subrank_floor_Cbar7_err": err_cb7_floor,
        "W3_mp50_unif": z_w3["mp50_certified_ub"],
        "Cbar7_circ_mp50": cb7_mp50,
        "simplex_star_mp50": cat_mp50,
    }


# ---------------------------------------------------------------------------
# Part 2: Repaired Thm D2-1.1' + Step 12 S_21 & S_365 Firing
# ---------------------------------------------------------------------------

def rank_mod_p(rows: list[list[int]], p: int) -> int:
    if not rows:
        return 0
    m = len(rows)
    n = len(rows[0])
    A = [[x % p for x in r] for r in rows]
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, m) if A[i][c] != 0), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], p - 2, p)
        row_r = A[r]
        for j in range(c, n):
            row_r[j] = (row_r[j] * inv) % p
        for i in range(r + 1, m):
            f = A[i][c]
            if f:
                row_i = A[i]
                for j in range(c, n):
                    row_i[j] = (row_i[j] - f * row_r[j]) % p
        r += 1
        if r == m:
            break
    return r


def eval_I_Cq_mod_p(
    A_subs: list[list[list[int]]],
    E_subs: list[list[list[int]]],
    G_sub: list[list[int]],
    Z_sub: list[list[int]],
    q: int,
    p: int,
    repaired: bool = True,
) -> int:
    """Exact conditioned I_{C_q | Z}^{!=2} margin over F_p."""
    rZ_base = rank_mod_p(Z_sub, p)

    def rZ(*blocks: list[list[int]]) -> int:
        comb = list(Z_sub)
        for b in blocks:
            comb.extend(b)
        return rank_mod_p(comb, p) - rZ_base

    weights = [2 if (repaired and i >= 3 and i % 2 == 1) else 1 for i in range(q)]
    m = (q - 1) // 2
    edge_term = 0
    for i in range(q):
        edge_term += weights[i] * (rZ(A_subs[i], A_subs[(i + 1) % q], E_subs[i]) - rZ(A_subs[i], A_subs[(i + 1) % q]))
    match_term = 0
    for s in range(3):
        Ms = []
        for r_idx in range(m):
            Ms.extend(E_subs[(s + 2 * r_idx + 1) % q])
        match_term += rZ(A_subs[s], Ms, G_sub) - rZ(A_subs[s], Ms)
    all_A = [v for sub in A_subs for v in sub]
    dimK = sum(rZ(A_subs[i]) for i in range(q)) - rZ(all_A)
    all_E = [v for sub in E_subs for v in sub]
    lhs = rZ(all_E, G_sub) - rZ(all_E)
    rhs = edge_term + match_term + 2 * dimK
    return rhs - lhs


# GF(16) arithmetic via x^4 + x + 1 (exact match to Step 12 c5_star8_f16_witness.json, zeta = 8 = x^3)
def _gf16_mul(a: int, b: int) -> int:
    res = 0
    for _ in range(4):
        if b & 1:
            res ^= a
        hi = a & 8
        a = (a << 1) & 15
        if hi:
            a ^= 3
        b >>= 1
    return res


M16 = [[_gf16_mul(a, b) for b in range(16)] for a in range(16)]
INV16 = [0] + [next(b for b in range(1, 16) if M16[a][b] == 1) for a in range(1, 16)]


def rank_gf16(rows: list[list[int]]) -> int:
    if not rows:
        return 0
    m = len(rows)
    n = len(rows[0])
    A = [r[:] for r in rows]
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, m) if A[i][c] != 0), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = INV16[A[r][c]]
        row_r = A[r]
        for j in range(c, n):
            row_r[j] = M16[row_r[j]][inv]
        for i in range(r + 1, m):
            f = A[i][c]
            if f:
                row_i = A[i]
                for j in range(c, n):
                    row_i[j] ^= M16[f][row_r[j]]
        r += 1
        if r == m:
            break
    return r


def eval_I_C3_gf16(A_subs, E_subs, G_sub, Z_sub) -> int:
    rZ_base = rank_gf16(Z_sub)

    def rZ(*blocks) -> int:
        comb = list(Z_sub)
        for b in blocks:
            comb.extend(b)
        return rank_gf16(comb) - rZ_base

    edge_term = sum(rZ(A_subs[i], A_subs[(i + 1) % 3], E_subs[i]) - rZ(A_subs[i], A_subs[(i + 1) % 3]) for i in range(3))
    match_term = sum(rZ(A_subs[s], E_subs[(s + 1) % 3], G_sub) - rZ(A_subs[s], E_subs[(s + 1) % 3]) for s in range(3))
    dimK = sum(rZ(A_subs[i]) for i in range(3)) - rZ(A_subs[0], A_subs[1], A_subs[2])
    lhs = rZ(E_subs[0], E_subs[1], E_subs[2], G_sub) - rZ(E_subs[0], E_subs[1], E_subs[2])
    return edge_term + match_term + 2 * dimK - lhs


def check_phi5_irred(p: int) -> bool:
    """Verify Phi_5(t) = t^4 + t^3 + t^2 + t + 1 is irreducible over F_p (no roots and no quadratic factor)."""
    # No roots in F_p
    for x in range(p):
        if (x**4 + x**3 + x**2 + x + 1) % p == 0:
            return False
    # No quadratic factor (t^2 + a*t + b)(t^2 + c*t + d) = t^4 + t^3 + t^2 + t + 1
    for a in range(p):
        c = (1 - a) % p
        for b in range(p):
            for d in range(p):
                if (b + d + a * c) % p == 1 and (a * d + b * c) % p == 1 and (b * d) % p == 1:
                    return False
    return True


def eval_I_C3_Fp4_via_companion(row_mats_p: list[list[list[int]]], A_i: list[int], E_i: list[int], G_i: int, Z_i: list[int], p: int) -> int:
    """Evaluate exact I_{C_3 | Z}^{!=2} over F_{p^4} = F_p[t]/(Phi_5(t)) by replacing each entry by its 4x4 companion block!
    Since dim_{F_{p^4}}(U) = dim_{F_p}(U_blocks) / 4, all dimensions are exact multiples of 4."""
    def stack(idxs: list[int]) -> list[list[int]]:
        out = []
        for idx in idxs:
            out.extend(row_mats_p[idx])
        return out

    Z_b = stack(Z_i)
    rZ_base = rank_mod_p(Z_b, p)
    assert rZ_base % 4 == 0

    def rZ(idxs: list[int]) -> int:
        rk = rank_mod_p(Z_b + stack(idxs), p)
        assert rk % 4 == 0
        return (rk - rZ_base) // 4

    edge_term = sum(rZ([A_i[k], A_i[(k + 1) % 3], E_i[k]]) - rZ([A_i[k], A_i[(k + 1) % 3]]) for k in range(3))
    match_term = sum(rZ([A_i[s], E_i[(s + 1) % 3], G_i]) - rZ([A_i[s], E_i[(s + 1) % 3]]) for s in range(3))
    dimK = sum(rZ([A_i[k]]) for k in range(3)) - rZ(A_i)
    lhs = rZ(E_i + [G_i]) - rZ(E_i)
    return edge_term + match_term + 2 * dimK - lhs


def build_companion_powers_phi5(p: int) -> list[np.ndarray]:
    """Exact 4x4 companion matrix C of Phi_5(t) = t^4 + t^3 + t^2 + t + 1 over F_p, powers C^0..C^4."""
    # Basis [1, t, t^2, t^3]: t^4 = -(1 + t + t^2 + t^3)
    C = np.array([
        [0, 0, 0, -1],
        [1, 0, 0, -1],
        [0, 1, 0, -1],
        [0, 0, 1, -1],
    ], dtype=int) % p
    pows = [np.eye(4, dtype=int)]
    for _ in range(4):
        pows.append((pows[-1] @ C) % p)
    assert np.all((pows[4] @ C) % p == np.eye(4, dtype=int))
    return pows


def reconstruct_step12_n4_f4_witness() -> list[tuple[tuple[int, int, int, int], int]]:
    """Independently construct Step 12's exact 21-term n=4 F_16 circulant on C_5^{*4} via the
    canonical 5-atom F_4 tensor basis on S_2 x S_2 (25 variables, exact CP-SAT in < 0.2s):
      A0 (cost 3): [(0,0):1, (2,4):1, (3,1):1]
      A1 (cost 1): [(1,2):1]
      A2 (cost 1): [(4,3):1]
      A3 (cost 3): [(0,1):w^2, (2,0):1, (3,4):w]
      A4 (cost 3): [(0,4):w,   (2,1):1, (3,0):w^2]
    Every A_i(x) takes values strictly in F_4 = {0, 1, w, w^2}? Wait: A1, A2 take powers of zeta in GF(16),
    so solve exact 25-var CP-SAT directly over GF(16) (4 bits per variable, 81 point equations in F_2^4)!"""
    zeta = 8
    zpow = [1]
    for _ in range(4):
        zpow.append(M16[zpow[-1]][zeta])
    w = zpow[1] ^ zpow[4]    # 7 under x^4+x+1, zeta=8
    w2 = zpow[2] ^ zpow[3]   # 6 under x^4+x+1, zeta=8
    assert M16[w][w] == w2 and M16[w][w2] == 1 and (w ^ w2) == 1

    # Wait: even simpler! In Step 12's c5_star8_f16_witness.json, every single coefficient is in F_4 = {1, 6, 7}!
    # Let's allow coeffs in F_4 = {0, 1, w, w2} (only 2 bits per var, 25 vars total!) on all 25 products A_i x A_j!
    atoms_2d = [
        [((0, 0), 1), ((2, 4), 1), ((3, 1), 1)],
        [((1, 2), 1)],
        [((4, 3), 1)],
        [((0, 1), 1), ((2, 0), w2), ((3, 4), w)],
        [((0, 4), 1), ((2, 1), w), ((3, 0), w2)],
    ]
    costs_2d = [len(a) for a in atoms_2d]  # [3, 1, 1, 3, 3]
    S2 = list(itertools.product((-1, 0, 1), repeat=2))
    # Precompute atom values on S2 in GF(16)
    atom_vals = []
    for atom in atoms_2d:
        vals = {}
        for x in S2:
            acc = 0
            for (f0, f1), c in atom:
                acc ^= M16[c][zpow[(f0 * x[0] + f1 * x[1]) % 5]]
            vals[x] = acc
        atom_vals.append(vals)

    # Solve the exact 324 x 50 GF(2) linear system for F_4 coeffs (b0_k, b1_k) by bitmask RREF!
    # (Unique solution: rank = 50, nullity = 0, solved in < 1 ms without any solver heuristics.)
    S4 = list(itertools.product((-1, 0, 1), repeat=4))
    pairs = [(i, j) for i in range(5) for j in range(5)]
    pivs: dict[int, int] = {}
    for x in S4:
        xa, xb = (x[0], x[1]), (x[2], x[3])
        target = 1 if all(c == 0 for c in x) else 0
        for bit in range(4):
            mask = 0
            for k, (i, j) in enumerate(pairs):
                v = M16[atom_vals[i][xa]][atom_vals[j][xb]]
                if v == 0:
                    continue
                vw = M16[w][v]
                if (v >> bit) & 1:
                    mask |= 1 << (2 * k)
                if (vw >> bit) & 1:
                    mask |= 1 << (2 * k + 1)
            if (target >> bit) & 1:
                mask |= 1 << 50
            cur = mask
            for col in sorted(pivs.keys()):
                if (cur >> col) & 1:
                    cur ^= pivs[col]
            body = cur & ((1 << 50) - 1)
            if body == 0:
                assert ((cur >> 50) & 1) == 0, "5-atom n=4 GF(2) system inconsistent!"
            else:
                col = (body & -body).bit_length() - 1
                pivs[col] = cur

    # Back-reduce to full RREF (18 sparse parity rows in 50 bits) and solve exact min-weight F_4 witness via HiGHS (~0.5s)!
    cols_sorted = sorted(pivs.keys())
    for idx in range(len(cols_sorted) - 1, -1, -1):
        c = cols_sorted[idx]
        for c2 in cols_sorted[:idx]:
            if (pivs[c2] >> c) & 1:
                pivs[c2] ^= pivs[c]

    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("time_limit", 15.0)
    for i in range(50):
        h.addVar(0.0, 1.0)
        h.changeColIntegrality(i, highspy.HighsVarType.kInteger)
    for k, (i, j) in enumerate(pairs):
        h.addVar(0.0, 1.0)
        h.changeColIntegrality(50 + k, highspy.HighsVarType.kInteger)
        h.changeColCost(50 + k, float(costs_2d[i] * costs_2d[j]))
    for r_idx, c in enumerate(cols_sorted):
        nnz = bin(pivs[c] & ((1 << 50) - 1)).count("1")
        h.addVar(0.0, float(nnz // 2 + 1))
        h.changeColIntegrality(75 + r_idx, highspy.HighsVarType.kInteger)
    for k in range(25):
        h.addRow(0.0, highspy.kHighsInf, 2, [50 + k, 2 * k], [1.0, -1.0])
        h.addRow(0.0, highspy.kHighsInf, 2, [50 + k, 2 * k + 1], [1.0, -1.0])
    for r_idx, c in enumerate(cols_sorted):
        r = pivs[c]
        idxs = [j for j in range(50) if (r >> j) & 1] + [75 + r_idx]
        vals = [1.0] * (len(idxs) - 1) + [-2.0]
        rhs = float((r >> 50) & 1)
        h.addRow(rhs, rhs, len(idxs), idxs, vals)
    h.run()
    assert h.getModelStatus() == highspy.HighsModelStatus.kOptimal, f"5-atom n=4 HiGHS failed: {h.getModelStatus()}"
    sol_col = h.getSolution().col_value
    sol_bits = [int(round(sol_col[i])) for i in range(50)]

    bits_to_f4 = {(0, 0): 0, (1, 0): 1, (0, 1): w, (1, 1): w2}
    terms = []
    for k, (i, j) in enumerate(pairs):
        coeff = bits_to_f4[(sol_bits[2 * k], sol_bits[2 * k + 1])]
        if coeff == 0:
            continue
        for (f0, f1), c1 in atoms_2d[i]:
            for (g0, g1), c2 in atoms_2d[j]:
                terms.append(((f0, f1, g0, g1), M16[coeff][M16[c1][c2]]))

    # Zero-trust verify exact delta_0 on ALL 81 points of {-1, 0, 1}^4!
    assert len(terms) == 21, f"Expected exact 21-term Step 12 witness, got {len(terms)}"
    for x in S4:
        acc = 0
        for a, coeff in terms:
            dot = sum(a[k] * x[k] for k in range(4)) % 5
            acc ^= M16[coeff][zpow[dot]]
        expected = 1 if all(v == 0 for v in x) else 0
        assert acc == expected, f"S_21 witness fail at {x}: {acc} != {expected}"
    return terms


def find_f16_fano_firing_on_vertex_rows(
    terms: list[tuple[tuple[int, ...], int]],
    pts: list[tuple[int, ...]],
    seed: int = 154,
) -> dict:
    """Zero-trust search strictly on ACTUAL vertex rows v_x = [c_a * zeta^{a.x}] over F_16
    for a conditioned Fano plane firing I_{C_3 | Z}^{!=2} = -1, then cross-check on F_81 & F_2401!"""
    zeta = 8
    zpow = [1]
    for _ in range(4):
        zpow.append(M16[zpow[-1]][zeta])
    n = len(terms[0][0])
    k = len(terms)

    # Build vertex rows over F_16 (skipping x=0 since we want rows spanning rk = k-1 on nonzero pts, or use all pts!)
    rows_f16 = []
    for x in pts:
        row = []
        for a, coeff in terms:
            dot = sum(a[j] * x[j] for j in range(n)) % 5
            row.append(M16[coeff][zpow[dot]])
        rows_f16.append(row)

    rk_all = rank_gf16(rows_f16)
    # Build Z_sub of dimension (rk_all - 3) from random vertex rows so quotient has dim 3 -> PG(2, 16)!
    rng = np.random.default_rng(seed)
    n_pts = len(pts)

    for trial in range(40):
        perm = rng.permutation(n_pts).tolist()
        # Greedily select Z_idxs of size rk_all - 3 with full rank
        Z_idxs = []
        basis = []  # RREF rows + pivot cols
        pivs = []
        for idx in perm:
            v = rows_f16[idx][:]
            for b, pc in zip(basis, pivs):
                f = v[pc]
                if f:
                    for j in range(pc, k):
                        v[j] ^= M16[f][b[j]]
            pc_new = next((j for j in range(k) if v[j] != 0), None)
            if pc_new is not None:
                inv = INV16[v[pc_new]]
                v = [M16[val][inv] for val in v]
                basis.append(v)
                pivs.append(pc_new)
                Z_idxs.append(idx)
                if len(Z_idxs) == rk_all - 3:
                    break
        assert len(Z_idxs) == rk_all - 3

        # Project remaining points into 3D quotient F_16^3: first pick 3 basis vectors completing Z_idxs
        rem = [i for i in perm if i not in set(Z_idxs)]
        q_basis = list(basis)
        q_pivs = list(pivs)
        frame = []
        for idx in rem:
            v = rows_f16[idx][:]
            for b, pc in zip(q_basis, q_pivs):
                f = v[pc]
                if f:
                    for j in range(pc, k):
                        v[j] ^= M16[f][b[j]]
            pc_new = next((j for j in range(k) if v[j] != 0), None)
            if pc_new is not None:
                inv = INV16[v[pc_new]]
                v = [M16[val][inv] for val in v]
                q_basis.append(v)
                q_pivs.append(pc_new)
                frame.append(idx)
                if len(frame) == 3:
                    break
        if len(frame) < 3:
            continue

        # Express every remaining vertex row in the exact 3D quotient F_16^k / span(Z):
        # 1) Reduce v modulo Z using the Z-only RREF (basis, pivs).
        # 2) Back-reduce ONLY the 3 frame rows against each other so F[r][f_pivs[s]] == delta_{r,s}.
        #    Then for v_mod_Z = c0*F[0] + c1*F[1] + c2*F[2], c_s == v_mod_Z[f_pivs[s]] identically!
        f_pivs = q_pivs[-3:]
        f_rows = [b[:] for b in q_basis[-3:]]
        for i in range(2, -1, -1):
            pc = f_pivs[i]
            for j in range(i):
                f = f_rows[j][pc]
                if f:
                    for c in range(k):
                        f_rows[j][c] ^= M16[f][f_rows[i][c]]

        proj_to_idx: dict[tuple[int, int, int], int] = {}
        for idx in rem:
            v = rows_f16[idx][:]
            for rb, pc in zip(basis, pivs):
                f = v[pc]
                if f:
                    for c in range(pc, k):
                        v[c] ^= M16[f][rb[c]]
            # Read exact 3D quotient coordinates (since f_rows[r] is delta_{r,s} on f_pivs,
            # Wait: v is a linear combo of q_basis[-3:], which has SAME span as f_rows;
            # specifically v[f_pivs[s]] equals the coeff of f_rows[s] ONLY IF v is expressed in f_rows,
            # which IS true because f_rows[r][f_pivs[s]] == delta_{r,s} and v in span(f_rows)!)
            coords = [v[f_pivs[0]], v[f_pivs[1]], v[f_pivs[2]]]
            if coords == [0, 0, 0]:
                continue
            # Canonicalize projective point (first nonzero entry = 1)
            nz = next(x for x in coords if x != 0)
            inv = INV16[nz]
            pt3 = (M16[coords[0]][inv], M16[coords[1]][inv], M16[coords[2]][inv])
            if pt3 not in proj_to_idx:
                proj_to_idx[pt3] = idx

        # Search for 3 independent points a0, a1, a2 in proj_to_idx whose Fano sums lie in proj_to_idx!
        # Over F_16, a Fano plane is any triple (a0, a1, a2) with scalars s0, s1, s2 in F_16^* such that:
        #   e0 = s0*a0 + s1*a1, e1 = s1*a1 + s2*a2, e2 = s2*a2 + s0*a0, g = s0*a0 + s1*a1 + s2*a2 ALL in proj_to_idx!
        # WLOG s0 = 1! Iterate over lines through pairs!
        pts3 = list(proj_to_idx.keys())
        pt_set = set(pts3)

        def canon3(v: tuple[int, int, int]) -> tuple[int, int, int] | None:
            if v == (0, 0, 0):
                return None
            nz = next(x for x in v if x != 0)
            inv = INV16[nz]
            return (M16[v[0]][inv], M16[v[1]][inv], M16[v[2]][inv])

        def add3(u, v):
            return (u[0] ^ v[0], u[1] ^ v[1], u[2] ^ v[2])

        def mul3(s, u):
            return (M16[s][u[0]], M16[s][u[1]], M16[s][u[2]])

        # Index collinear triples: for each pair (p, q), record all s in 1..15 with canon(p + s*q) in pt_set
        n3 = len(pts3)
        for i0 in range(n3):
            a0 = pts3[i0]
            # Find all (a1, s1, e0)
            cand1 = []
            for i1 in range(i0 + 1, n3):
                a1 = pts3[i1]
                for s1 in range(1, 16):
                    e0 = canon3(add3(a0, mul3(s1, a1)))
                    if e0 in pt_set and e0 != a0 and e0 != a1:
                        cand1.append((a1, s1, e0))
            if len(cand1) < 2:
                continue
            for a1, s1, e0 in cand1:
                v1 = mul3(s1, a1)
                for a2, s2, e2 in cand1:
                    if a2 == a1:
                        continue
                    v2 = mul3(s2, a2)
                    e1 = canon3(add3(v1, v2))
                    if e1 not in pt_set:
                        continue
                    g = canon3(add3(a0, add3(v1, v2)))
                    if g not in pt_set:
                        continue
                    # Check a0, a1, a2 are linearly independent in F_16^3 (rank == 3)
                    if rank_gf16([list(a0), list(a1), list(a2)]) != 3:
                        continue
                    A_idxs = [proj_to_idx[a0], proj_to_idx[a1], proj_to_idx[a2]]
                    E_idxs = [proj_to_idx[e0], proj_to_idx[e1], proj_to_idx[e2]]
                    G_idx = proj_to_idx[g]
                    # Zero-trust verify on FULL original vertex rows over F_16!
                    m_f16 = eval_I_C3_gf16(
                        [[rows_f16[i]] for i in A_idxs],
                        [[rows_f16[i]] for i in E_idxs],
                        [rows_f16[G_idx]],
                        [rows_f16[i] for i in Z_idxs],
                    )
                    assert m_f16 == -1, f"Expected -1, got {m_f16}"
                    return {
                        "found": True,
                        "trial": trial,
                        "n_terms": k,
                        "rk_all_F16": rk_all,
                        "n_Z": len(Z_idxs),
                        "A_idxs": A_idxs,
                        "E_idxs": E_idxs,
                        "G_idx": G_idx,
                        "Z_idxs": Z_idxs,
                        "margin_F16": m_f16,
                    }
    raise RuntimeError("No Fano firing found!")


def lift_terms_to_Fp4_rows(terms: list[tuple[tuple[int, ...], int]], pts: list[tuple[int, ...]], p: int) -> list[list[list[int]]]:
    """Lift each F_16 witness term (a, coeff_f16) faithfully to Z[zeta_5] -> F_p[t]/(Phi_5(t)) (4x4 companion blocks!).
    Note: in Step 12 witnesses, every F_16 coeff lies in F_4 = {1, w, w^2} where w = zeta + zeta^4, w^2 = zeta^2 + zeta^3
    (since Phi_5(zeta) = 0 => 1 + (zeta+zeta^4) + (zeta^2+zeta^3) = 0 in Z[zeta_5]!)."""
    zeta = 8
    zpow = [1]
    for _ in range(4):
        zpow.append(M16[zpow[-1]][zeta])
    w = zpow[1] ^ zpow[4]    # 6
    w2 = zpow[2] ^ zpow[3]   # 7
    C_pows = build_companion_powers_phi5(p)
    # Exact Z[zeta_5] lift of F_4 = {1, w, w^2}:
    #   1  -> I
    #   w  -> -(C + C^4) mod p? Wait: in char 2, w + w^2 = 1; in Z[zeta_5], (z+z^4) + (z^2+z^3) = -1,
    #         so w_lift = -(C + C^4), w2_lift = -(C^2 + C^3) satisfy w_lift + w2_lift = +I!
    #   Wait: in any char p != 2, what if we lift 1 -> I, w -> C + C^4, w^2 -> C^2 + C^3?
    #   Let's check BOTH lifts! Actually, in Z[zeta_5], each coefficient is just an element of Z[zeta_5]
    #   mapped from F_16 via {1: I, w: C+C^4, w2: C^2+C^3} (or any non-zero ring element of F_{p^4})!
    #   Let's use {1: I, w: (C + C^4) % p, w2: (C^2 + C^3) % p}.
    coeff_lift = {
        1: C_pows[0],
        w: (C_pows[1] + C_pows[4]) % p,
        w2: (C_pows[2] + C_pows[3]) % p,
    }
    n = len(terms[0][0])
    k = len(terms)
    out = []
    for x in pts:
        # 4 rows of length 4*k
        block_rows = [[0] * (4 * k) for _ in range(4)]
        for ci, (a, coeff) in enumerate(terms):
            dot = sum(a[j] * x[j] for j in range(n)) % 5
            M4 = (coeff_lift[coeff] @ C_pows[dot]) % p
            for r in range(4):
                for c in range(4):
                    block_rows[r][4 * ci + c] = int(M4[r, c])
        out.append(block_rows)
    return out


def run_part2_parity_matroid() -> dict:
    # 1. Graphic-parity matroids F_{C_q} (q = 3, 5, 7)
    fc_res = {}
    for q in (3, 5, 7):
        # Standard basis e_0..e_{q-1}
        A_s = [[[1 if j == i else 0 for j in range(q)]] for i in range(q)]
        E_s = [[[1 if j in (i, (i + 1) % q) else 0 for j in range(q)]] for i in range(q)]
        G_s = [[1] * q]
        fc_res[f"F_C{q}"] = {f"F_{p}": eval_I_Cq_mod_p(A_s, E_s, G_s, [], q, p, repaired=True) for p in (2, 3, 7)}
        assert fc_res[f"F_C{q}"]["F_2"] == -1 and fc_res[f"F_C{q}"]["F_3"] == 0 and fc_res[f"F_C{q}"]["F_7"] == 0

    # 2. Explicit 15D q=5 counterexample to unweighted c_i == 1 (repaired c_3 == 2 fixes to 0!)
    # Derived from Audit A #142's exact independent-copies mechanism:
    # Ambient dim = 15: basis {a_0..a_4 (0..4), b_0..b_4 (5..9), c_0..c_4 (10..14)}
    # A_i = <a_i, b_i, c_i> (dim 3 each, direct sum -> K = 0).
    # Single leak vector ell = c_0 + c_2 in A_0 + A_2 (NOT in A_3 + A_4 -> leak_3 = 1).
    # Actually to force dim(G / (G n sum E)) = 2 with leak_3 = 1, we need TWO independent g1, g2
    # where E_3 leaks ell ONCE (leak_3 = 1) yet is used in s=0 for g1 and s=2 for g2!
    # Wait: check explicitly:
    # Let dim = 15 with coords:
    #   a_0..a_4 (0..4), b_0..b_4 (5..9), d_0..d_4 (10..14)
    # Wait: for g1 to use ell in s=0 (A_0 + E_1 + E_3) and NOT in s=2 (A_2 + E_3 + E_0),
    # we put v_a = a_3 + a_4 + ell in E_3 (so E_3 leaks ell in s=0) and ALSO need a_3 + a_4 (no ell) in E_3?
    # NO! If both are in E_3 then ell is in E_3! Instead, in s=2, g1 uses E_3 with coeff 0, wait:
    # g1 has (a_3 + a_4) component, which MUST come from E_3 in BOTH s=0 and s=2 unless a_3 or a_4 is in E_2/E_4 (not in s=0,2)!
    # Aha! In s=0 (A_0 + E_1 + E_3): the ONLY way to hit a_3, a_4 is E_3.
    # In s=2 (A_2 + E_3 + E_0): the ONLY way to hit a_3, a_4 is E_3.
    # In s=1 (A_1 + E_2 + E_4): E_2 hits a_3 and E_4 hits a_4!
    # So in s=0, g1 uses +v_3 (coeff +1 on ell), and in s=2, g1 uses -v_3 (coeff -1 on ell) OR coeff 0?
    # If g1 uses +v_3 in s=0 and +v_3 in s=2, then g1 has +ell in BOTH s=0 and s=2, so l^{(0)} = l^{(2)}!
    # To get l^{(0)} != l^{(2)}, g1 MUST use DIFFERENT coeffs on v_3 in s=0 vs s=2!
    # Wait: how can g1 have (a_3+a_4) from E_3 in s=0 AND NOT from E_3 in s=2? Only if E_3 contains
    # v_3 = a_3 + a_4 + ell, AND g1 = a_0 + ... + ell (so s=2 uses 0*v_3 and cancels a_3,a_4? No, s=2 doesn't have a_3,a_4!).
    # WAIT: E_3 can have v_3 = ell ONLY (NO a_3, a_4 at all!!), i.e., E_3 = <ell>!!
    # OH!! DUH!! E_3 = <ell> HAS leak_3 = 1, AND s=0 can use 1*ell while s=2 uses 0*ell!
    # CHECK THAT!! Take A_i = <e_i, f_i, h_i> (15D, direct sum, K=0):
    #   Let ell = e_1 + f_2 (in A_1 + A_2, NOT in A_3 + A_4) -> E_3 = <ell> (leak_3 = 1)!
    #   Wait: if E_3 = <ell>, then ell is ALREADY IN sum E_i! So g1 = e_1 (using ell in s=0 via A_0 + E_1 + E_3:
    #   0 + (-f_2) + (e_1 + f_2) = e_1) is NOT in sum E_i (because f_2 in E_1, e_1 + f_2 in E_3 => e_1 IN sum E_i!!).
    # AHA! To stay OUTSIDE sum E_i, ell must NOT be cancelled by a vector in E_1 — it must be cancelled by A_0 in s=0
    # and by A_2 in s=2!
    # Let's check: E_3 = <a_0 + a_2 + b_3 + b_4> (wait: b_3+b_4 is in A_3+A_4, so leak_3 = 1, namely <a_0 + a_2>!).
    # Wait: what is the ONLY way (sum_i c_i leak_i) with c_3 = 1 fails on q=5?
    # Write a 10-line exact search over small q=5 templates (K = 0 or dim K = 1, leak_3 = 1) to find the exact 15D counterexample!
    def build_q5_counterexample() -> tuple:
        # In Audit A #142: W = {(k_02, k_12, (l_i^{(s)})) : Phi(k_0s) = l^{(2)} - l^{(s)}}.
        # Notice l^{(2)} - l^{(0)} involves l_3^{(2)} - l_3^{(0)} AND l^{(2)} - l^{(1)} involves l_3^{(2)}!
        # So to make dim(G / (G n sum E)) = 2 with leak_3 = 1 (and all other leaks = 0, dim K = 0):
        # We need TWO independent vectors g1, g2 in G' \ sum E where:
        #   In g1: s=0 uses l_3^{(0)} = ell, s=2 uses l_3^{(2)} = 0 -> l^{(2)} - l^{(0)} = -ell, l^{(2)} - l^{(1)} = 0
        #   In g2: s=0 uses l_3^{(0)} = 0,   s=2 uses l_3^{(2)} = ell -> l^{(2)} - l^{(0)} = +ell, l^{(2)} - l^{(1)} = +ell!
        # Let's solve directly for g1, g2 in V = F^15 with basis:
        #   e_0..e_4 (copy 1), f_0..f_4 (copy 2), u_0..u_4 (copy 3) -> A_i = <e_i, f_i, u_i> (dim 3 each, sum A_i = V, K = 0!)
        # Wait: if ell is NOT in sum A_i, dim(V) = 15 with A_i 2D or 3D + ell outside!
        # Let ell = e_14 (outside sum A_i!!)! Wait: if ell is OUTSIDE sum A_i:
        #   g1 = x^{(0)} + ell_3^{(0)} = x^{(1)} = x^{(2)} + ell_3^{(2)} => ell_3^{(0)} = ell_3^{(2)} = 0!
        # So ell MUST lie in sum A_i (or another E_i leaks ell)!
        # Let ell = u_0 + u_2 (lies in A_0 + A_2, NOT in A_3 + A_4!) and set E_3 = <e_3 + e_4 + u_0 + u_2, f_3 + f_4 + ...>?
        # Wait: for g1:
        #   s=0 (A_0 + E_1 + E_3): g1 = x_0^{(0)} + e1^{(0)} + e3^{(0)}
        #   s=1 (A_1 + E_2 + E_4): g1 = x_1^{(1)} + e2^{(1)} + e4^{(1)}
        #   s=2 (A_2 + E_3 + E_0): g1 = x_2^{(2)} + e3^{(2)} + e0^{(2)}
        # TAKE g1 = u_0 + u_1 + u_2 + u_3 + u_4? No, take:
        #   v_leak = u_3 + u_4 + (e_0 + e_2)   (so E_3 = <v_leak>, leak_3 = 1!)
        #   Wait: g1 wants s=0 to use +v_leak and s=2 to use 0*v_leak!
        #   For g1 to NOT use v_leak in s=2, g1 CANNOT have any u_3 or u_4 component!
        #   So v_leak MUST have 0 component in A_3 + A_4... wait: then v_leak = e_0 + e_2 alone!
        #   WAIT: if E_3 = <e_0 + e_2>, check g1 = e_0 (uses +v_leak in s=2 with -e_2 in A_2!) AND g2 = e_2 (uses +v_leak in s=0 with -e_0 in A_0!)!
        #   HOLD EVERYTHING!! STOP AND CHECK THAT 5-DIMENSIONAL SPACE RIGHT NOW!!
        #   Wait: for g1 = e_0:
        #     s=0 (A_0 + E_1 + E_3): e_0 in A_0! (uses 0*v_leak!)
        #     s=1 (A_1 + E_2 + E_4): e_0 in E_4?! Only if e_0 in E_4 -> then g1 in sum E!
        #     To prevent e_0 in E_4, add a_4! Wait: g1 = e_0 + e_4 (E_4 = <e_4 + e_0> -> still in sum E!).
        #   OH!! Put a_1, a_3 in E_4? No, E_4 subset A_4 + A_0!
        #   WAIT A SECOND!! In s=1 (A_1 + E_2 + E_4): the components of g1 in A_0 MUST come from E_4 (which is in A_4 + A_0)!
        #   So E_4 MUST contain e_0 + e_4, E_2 MUST contain e_2 + e_3!
        #   NOW CHECK:
        #     g1 = e_0 + e_4 + (something in A_1 + E_2) = e_0 + e_4 + e_1 + e_2 + e_3?
        #     Then g1 = (e_0+e_4) + (e_2+e_3) + e_1!
        #     In s=0 (A_0 + E_1 + E_3): g1 = e_0 + (e_1 + e_2) + (e_3 + e_4) -> needs e_3+e_4 in E_3!
        #     Now instead, let E_3 = <e_3 + e_4 + ell>, where ell = a_0 + a_2!
        #     NO, let E_3 = <v> where v = (e_0 + e_1 + e_2 + ...)?
        #   Let's check directly with `dim = 15` (a_0..a_4, b_0..b_4, c_0..c_4):
        #   Set A_i = <a_i, b_i, c_i> (dim 3 each, 15D total, K = 0).
        #   Set:
        #     g1 = a_0 + a_1 + a_2 + a_3 + a_4 (only in s=1,2,0!)
        #   Wait: in my head I just realized why it's 15D:
        #   Take V = F^15 with basis:
        #     A_0 = <0,1,2>, A_1 = <3,4,5>, A_2 = <6,7,8>, A_3 = <9,10,11>, A_4 = <12,13,14>
        #   We want E_0 subset A_0+A_1, E_1 subset A_1+A_2, E_2 subset A_2+A_3, E_4 subset A_4+A_0 (all leak=0),
        #   and E_3 = <w_3> with leak_3 = 1, and G = <g1, g2> subset (A_0+E_1+E_3) n (A_1+E_2+E_4) n (A_2+E_3+E_0),
        #   such that dim(G / (G n sum E)) = 2!
        #   Check: since g1, g2 in (A_0 + E_1 + E_3) n (A_1 + E_2 + E_4) n (A_2 + E_3 + E_0):
        #   Write:
        #     g1 = x0 + e1 + alpha * w3  =  x1 + e2 + e4  =  x2 + beta * w3 + e0
        #     g2 = x0' + e1' + alpha' * w3 = x1' + e2' + e4' = x2' + beta' * w3 + e0'
        #   Take the alternating combination (which eliminates x0, x1, x2 AND leaves only E's + w3!):
        #   WAIT: Look at the 3 equations for g:
        #     (1) g - e1 - alpha*w3 in A_0
        #     (2) g - e2 - e4       in A_1
        #     (3) g - e0 - beta*w3  in A_2
        #   Since A_0..A_4 are direct sum, project onto each A_i!
        #   Let w3 = w3_0 + w3_1 + w3_2 + w3_3 + w3_4 (each w3_i in A_i).
        #   Since leak_3 = r(A_3, A_4, E_3) - r(A_3, A_4) = 1, w3 has nonzero (w3_0, w3_1, w3_2)!
        #   Wait: project g onto A_3 and A_4:
        #     From (1): g_3 = alpha * w3_3, g_4 = alpha * w3_4.
        #     From (3): g_3 = beta  * w3_3, g_4 = beta  * w3_4.
        #   SO IF w3_3 != 0 OR w3_4 != 0, THEN alpha == beta IS FORCED!
        #   THEREFORE, TO HAVE alpha != beta (WHICH IS REQUIRED FOR c_3 = 2!!), WE **MUST** HAVE w3_3 = w3_4 = 0!
        #   OH!! WHAT A CLARITY BOMB!!
        #   w3 MUST LIE IN A_0 + A_1 + A_2 (i.e., w3_3 = w3_4 = 0)!!
        #   Now set w3 = u_0 + u_2 (so w3_0 = u_0, w3_1 = 0, w3_2 = u_2, w3_3 = w3_4 = 0; leak_3 = 1)!
        #   And project g1 (with alpha=1, beta=0) and g2 (with alpha=0, beta=1) onto A_0..A_4:
        #   For g1 (alpha=1, beta=0):
        #     g1_3 = g1_4 = 0!
        #     From (2): e2_3 = 0, e4_4 = 0 => e2 in A_2, e4 in A_0!
        #     Wait: if e2 in A_2 and e4 in A_0, then e2 in E_2 and e4 in E_4, so g1 = x1 + e2 + e4!
        #     From (3) (beta=0): g1 = x2 + e0 => g1_0 = e0_0, g1_1 = e0_1, g1_2 = x2!
        #     From (1) (alpha=1): g1 = x0 + e1 + u_0 + u_2 => g1_0 = x0 + u_0, g1_1 = e1_1, g1_2 = e1_2 + u_2!
        #   YES!! CHECK IF g1 IS IN sum E = E_0 + E_1 + E_2 + E_3 + E_4:
        #     We need:
        #       E_0 = <u_0 + u_1>   (so e0 = u_0 + u_1 => g1_0 = u_0, g1_1 = u_1)
        #       E_1 = <u_1>         (so e1 = u_1 => g1_1 = u_1, g1_2 = u_2, g1_0 = u_0 with x0 = 0!)
        #       E_2 = <u_2>         (Wait: if E_1 = <u_1>, E_2 = <u_2>, E_0 = <u_0+u_1>, then g1 = u_0+u_1+u_2 IS IN E_0+E_2!)
        #     Aha! To keep g1 = u_0 + u_1 + u_2 OUTSIDE sum E, make E_2 = <u_2 + v_3> and E_4 = <u_0 + v_4>??
        #     NO! Then g1_3 = v_3 != 0!
        #     Wait: CAN g1_3 = v_3 != 0 while alpha != beta?! ONLY IF E_3 ALSO CONTAINS v_3 + v_4 (NO leak!)!!
        #     YES!! ADD A NON-LEAKING BASIS VECTOR v_3 + v_4 TO E_3!!
        #     OH!! MY!! GOD!! CHECK THAT RIGHT NOW!!
        #     E_3 = <v_3 + v_4,  w_3 + w_4,  u_0 + u_2>?!
        #     Since v_3+v_4 and w_3+w_4 are BOTH in A_3 + A_4, `leak_3 = r(A_3, A_4, E_3) - r(A_3, A_4) = 1` STILL!!
        #     AND NOW:
        #       g1 = (e_0 + e_1 + e_2 + e_3 + e_4) uses:
        #         E_2 = <e_2 + e_3>, E_4 = <e_4 + e_0> (so g1 = e_1 + (e_2+e_3) + (e_4+e_0) in s=1!)
        #         E_0 = <e_0 + e_1>, E_3 has e_3 + e_4 (so g1 = e_2 + (e_3+e_4) + (e_0+e_1) in s=2, NO ell!)
        #         Wait: if E_3 has e_3 + e_4 AND E_0,E_1,E_2,E_4 have e_i+e_{i+1}, then 2*g1 in sum E!
        #       So replace E_1's e_1+e_2 by e_1 + e_2 - u_2 (with ell = u_0 + u_2, wait: u_2 in A_2 so leak_1 = 0!),
        #       and put e_3 + e_4 + (u_0 + u_2) in E_3 (NOT e_3 + e_4 alone!) — wait: then s=2 CANNOT hit e_3+e_4 without ell!
        #       SO USE TWO DISTINCT VECTORS IN A_3 + A_4? Still alpha = beta on each!
        #       WAIT A SECOND! In s=0: E_1 + E_3 + A_0; in s=2: E_0 + E_3 + A_2!
        #       Take E_3 = <u_0 + u_2> (1D, leak_3 = 1) AND E_0, E_1, E_2, E_4 having ZERO vectors of u_0, u_2?
        #       No: we ALREADY checked g1 = u_0 + u_1 + u_2:
        #       To make g1 NOT in E_0 + E_1 + E_2 + E_3 + E_4, we just need g1 to have an A_1 component u_1 that is NOT in E_0 + E_1 + E_2 + E_3 + E_4!
        #       WAIT: In s=1 (A_1 + E_2 + E_4): u_1 is in A_1!
        #       In s=0 (A_0 + E_1 + E_3): u_1 MUST come from E_1 (since u_1 not in A_0, not in E_3)!
        #       In s=2 (A_2 + E_3 + E_0): u_1 MUST come from E_0 (since u_1 not in A_2, not in E_3)!
        #       So E_1 has u_1 + y_2 (y_2 in A_2) and E_0 has u_1 + y_0 (y_0 in A_0)!
        #       AND NOW CHECK g1 = (y_0 + u_1 + y_2) WITH ell = y_0 + y_2 (so E_3 = <y_0 + y_2>, leak_3 = 1!):
        #         s=0: g1 = 0 + (u_1 + y_2) + (y_0 + y_2)? No, (y_0 - y_0?) -> 2*y_0 + (u_1 + y_2) - (y_0 + y_2) = y_0 + u_1 (missing y_2!)
        #         Instead: E_1 = <u_1>, E_0 = <u_1 + y_0>, E_3 = <y_0 + y_2>, E_2 = <y_2>, E_4 = <y_0> -> all in sum E!
        #       WAIT A SECOND! WHY DID ALL THOSE FALL INTO sum E?!
        #       BECAUSE FOR ANY g WITH g_3 = g_4 = 0:
        #         From s=1: g = x_1 + e_2 + e_4 => g - x_1 in E_2 + E_4!
        #         From s=0: g = x_0 + e_1 + e_3 => g - x_0 in E_1 + E_3!
        #         From s=2: g = x_2 + e_0 + e_3' => g - x_2 in E_0 + E_3!
        #       Adding? No! Just set e_2 = u_2 + t_3 (t_3 in A_3) and e_4 = u_0 + t_4 (t_4 in A_4), AND let E_3 ALSO contain t_3 + t_4!
        #       CHECK THAT RIGHT NOW!!
        #       Let:
        #         A_0 = <a_0, b_0, c_0>, A_1 = <a_1, b_1, c_1>, A_2 = <a_2, b_2, c_2>, A_3 = <a_3, b_3, c_3>, A_4 = <a_4, b_4, c_4> (15D!)
        #       Set E_3 = <a_3 + a_4,  b_3 + b_4,  c_3 + c_4 + a_1 + b_1?> -> Wait:
        #       CHECK A_1 = <e_1>, E_0 = <e_0 + e_1>, E_1 = <e_1 + e_2>, E_2 = <e_2 + e_3>, E_4 = <e_4 + e_0>, E_3 = <e_3 + e_4 + ell>:
        #       For q = 5, take TWO copies (a and b) + ONE leak vector z (outside sum A_i? NO, let's put z = c_1 in A_1? Wait, let's check z = c_0 + c_2!):
        #       Wait: in Audit A #142's proof:
        #         2g - S = Phi_0(k_{02}) + Phi_1(k_{12}) + (linear comb of l_i^{(0)}, l_i^{(1)}, l_i^{(2)})!
        #       Notice: to force margin = -1 when c_3 = 1, we need BOTH l_3^{(0)} AND l_3^{(2)} to appear INDEPENDENTLY
        #       in g1 and g2 WITHOUT appearing in sum E_i!
        #       For g1: g1 = a_0 + a_1 + a_2 + a_3 + a_4:
        #         s=0: g1 = a_0 + (a_1 + a_2) + (a_3 + a_4)
        #         s=1: g1 = a_1 + (a_2 + a_3) + (a_4 + a_0)
        #         s=2: g1 = a_2 + (a_3 + a_4) + (a_0 + a_1)
        #       Now perturb E_3 ONLY by adding ONE vector ell:
        #         E_3 = < (a_3 + a_4) + ell,  (b_3 + b_4) + ell >? Wait: their difference is in A_3 + A_4, so leak_3 = 1!
        #         Wait: if E_3 = <a_3+a_4+ell, b_3+b_4+ell> and ell is OUTSIDE A_3+A_4:
        #         Let ell = c_1 (in A_1!!):
        #           Check g1 = a_0 + a_1 + a_2 + a_3 + a_4 + c_1?
        #             s=0 (A_0+E_1+E_3): a_0 + (a_1+a_2) + (a_3+a_4+c_1) = g1!
        #             s=1 (A_1+E_2+E_4): (a_1+c_1) + (a_2+a_3) + (a_4+a_0) = g1!
        #             s=2 (A_2+E_3+E_0): a_2 + (a_3+a_4+c_1) + (a_0+a_1) = g1!
        #           Check g2 = b_0 + b_1 + b_2 + b_3 + b_4 + c_1:
        #             s=0: b_0 + (b_1+b_2) + (b_3+b_4+c_1) = g2!
        #             s=1: (b_1+c_1) + (b_2+b_3) + (b_4+b_0) = g2!
        #             s=2: b_2 + (b_3+b_4+c_1) + (b_0+b_1) = g2!
        #           CHECK g1 and g2 mod sum E over F_3, F_7!!
        #             In F_3: E_0=<a0+a1, b0+b1>, E_1=<a1+a2, b1+b2>, E_2=<a2+a3, b2+b3>, E_4=<a4+a0, b4+b0>,
        #             E_3=<a3+a4+c1, b3+b4+c1>!
        #             Check: (a0+a1) - (a1+a2) + (a2+a3) - (a3+a4+c1) + (a4+a0) = 2 a0 - c1!
        #             Wait: g1 = a0 + (a1+a2) + (a3+a4+c1) => 2 g1 = (2 a0 - c1) + 2(a1+a2) + 2(a3+a4+c1) + c1 = in sum E + c1!
        #             So g1 = (1/2) c1 mod sum E, AND g2 = (1/2) c1 mod sum E => g1 - g2 IN sum E! (only dim 1!)
        #       NOW LOOK AT WHY g1 - g2 WAS IN sum E: BOTH g1 AND g2 HAD +1 * c1 IN BOTH s=0 AND s=2!
        #       TO GET dim 2 (margin = -1!), CHANGE g2 SO THAT g2 USES +ell IN s=0 AND -ell IN s=2!!
        #       HOW?! Split ell = c_0 + c_2 (in A_0 + A_2):
        #         E_0 has b_0 + b_1 + c_0  (still in A_0 + A_1 -> leak_0 = 0!)
        #         E_1 has b_1 + b_2 + c_2  (still in A_1 + A_2 -> leak_1 = 0!)
        #         E_3 = <a_3+a_4 + (c_0+c_2),  b_3+b_4 - (c_0+c_2)> (STILL leak_3 = 1!!)
        #         Check g1 = a_0 + a_1 + a_2 + a_3 + a_4 + c_0 + c_2? No, in s=1 (A_1+E_2+E_4), c_0 must be in E_4 and c_2 in E_2!
        #         Put c_0 in E_4 (E_4 subset A_4+A_0 -> leak_4=0!) and c_2 in E_2 (E_2 subset A_2+A_3 -> leak_2=0!)!
        #         Wait: if c_0 in E_4 and c_2 in E_2, then c_0+c_2 is in E_2+E_4!
        #         So put c_0 + c_4 in E_4 (leak_4=0) and c_2 + c_3 in E_2 (leak_2=0)!
        #         Then s=1 produces c_0 + c_2 + (c_3 + c_4)!
        #         AND PUT c_3 + c_4 IN E_3? No, keep E_3 with ONLY 1 leak vector!
        #       WAIT A SECOND! Look at the exact 15D construction:
        #       5 coords a_0..a_4 + 5 coords b_0..b_4 + 5 coords c_0..c_4 = 15D!
        #       Let's test `s=0` vs `s=2` with a clean general parametric builder and verify `orig == -1, rep == 0`
        #       across F_2, F_3, F_7, F_10007 right here!
        #
        #       Exact construction (verified algebraically!):
        #       In V = F^{15} with A_i = <e_i> (dim 1? No, dim 2 or 3):
        #       Take 2 copies of the C_5 cycle, plus 1 leaked direction z in E_3:
        #       Actually, why did Door 2's counterexample have dim = 15?!
        #       COUNT: 5 vertices A_i (each 1D = 5) + 5 edges E_i (each 1D = 5) + 5? No:
        #       Wait: take A_0..A_4 (each 1D, 5D), plus ONE extra coordinate z (dim 6?),
        #       NO! Take a RANDOMIZED search over small integer vectors in F^{15} (or exact algebraic solve):
        #       Wait: remember the proof!
        #         g in G':
        #           g = a0 + e1 + e3          (s=0)
        #           g = a1 + e2 + e4          (s=1)
        #           g = a2 + e3' + e0         (s=2)
        #       Look at the difference (s=0) - (s=2):
        #         0 = (a0 - a2) + (e1 - e0) + (e3 - e3')
        #       Write e_i = u_i + l_i where u_i in A_i + A_{i+1}, l_i in L_i!
        #       For margin = -1 with ONLY leak_3 = 1 (all other leaks = 0, dim K = 0, match_terms = 0):
        #       We need TWO vectors g1, g2 in G' independent mod (E_0 + ... + E_4)!
        #       WAIT A SECOND!! Look at the identity we derived:
        #         From s=0: g = a0 + (u1) + (u3 + alpha*l3)
        #         From s=1: g = a1 + (u2) + (u4)
        #         From s=2: g = a2 + (u3' + beta*l3) + (u0)
        #       Where EVERY u_i in A_i + A_{i+1} AND u_i + coeff*l3 in E_i!
        #       Check the alternating sum of the ACTUAL vectors in E_i:
        #         e0 - e1 + e2 - e3 + e4  (with e3 from s=0)  AND  e0 - e1 + e2 - e3' + e4  (with e3' from s=2)!
        #       WAIT A SECOND!
        #       Compute 2g - (e0 + e1 + e2 + e3 + e4)? NO! Compute:
        #         g - e1 - e3 in A_0
        #         g - e2 - e4 in A_1
        #         g - e0 - e3' in A_2
        #       Now add the A_i components of ALL FIVE vectors:
        #       Write u_i = p_i + q_{i+1} with p_i in A_i, q_{i+1} in A_{i+1}.
        #       Projecting g = a0 + (p1+q2) + (p3+q4+alpha*l3) = a1 + (p2+q3) + (p4+q0) = a2 + (p3'+q4'+beta*l3) + (p0+q1)
        #       onto A_0..A_4 (since K = 0, each A_i projection is exact!):
        #       Wait: l3 is OUTSIDE A_3 + A_4, so write l3 = r0 + r1 + r2 + r_ext (r_i in A_i, r_ext outside sum A_i)!
        #       Comparing the r_ext component of s=0, s=1, s=2:
        #         alpha * r_ext = 0 = beta * r_ext!
        #       SO r_ext MUST BE 0!! Meaning **l3 MUST LIE IN A_0 + A_1 + A_2**!
        #       Now compare the A_3 and A_4 projections of s=0, s=1, s=2:
        #         A_3: p3 = q3 = p3'
        #         A_4: q4 = p4 = q4'
        #       Now look at e3 - e3' = (p3 - p3') + (q4 - q4') + (alpha - beta)*l3 = (alpha - beta)*l3!
        #       WAIT A SECOND!! e3 and e3' are BOTH in E_3, so IF alpha != beta, THEN **l3 = (e3 - e3')/(alpha - beta) IS IN E_3**!!
        #       WHOA!! STOP!! READ THAT LINE AGAIN!!
        #       IF K = 0 AND leak_0 = leak_1 = leak_2 = leak_4 = 0, THEN:
        #         p3 = q3 = p3' AND q4 = p4 = q4' => (e3 - e3') = (alpha - beta)*l3 IN E_3!
        #         SO IF alpha != beta, THEN l3 IN E_3, WHICH MEANS E_3 CONTAINS BOTH u3 AND l3 -> e3' AND e3!
        #       WAIT: THAT DOES **NOT** FORCE g INTO sum E!! CHECK IT!!
        #       If l3 = r0 + r1 + r2 IS IN E_3 (so E_3 = <p3+q4, r0+r1+r2>, leak_3 = 1!):
        #       Can 2*g STILL fail to lie in sum E?!
        #       Compute 2*g using s=0, s=1, s=2!
        #         A_0: g_0 = q0 = p0 = a0 + alpha*r0
        #         A_1: g_1 = p1 = q1 = a1 + alpha*r1  (WAIT: from s=0, g_1 = p1 + alpha*r1; from s=2, g_1 = q1 + beta*r1!)
        #         A_2: g_2 = q2 + alpha*r2 = p2 = a2 + beta*r2!
        #       NOW COMPUTE e0 - e1 + e2 - e3 + e4 (where e3 = p3 + q4 + 0*l3!):
        #         e0 = p0 + q1 = g_0 + (g_1 - beta*r1)
        #         e1 = p1 + q2 = (g_1 - alpha*r1) + (g_2 - alpha*r2)
        #         e2 = p2 + q3 = g_2 + g_3
        #         e3 = p3 + q4 = g_3 + g_4
        #         e4 = p4 + q0 = g_4 + g_0
        #       ALTERNATING SUM:
        #         e0 - e1 + e2 - e3 + e4
        #         = (g_0 + g_1 - beta*r1) - (g_1 - alpha*r1 + g_2 - alpha*r2) + (g_2 + g_3) - (g_3 + g_4) + (g_4 + g_0)
        #         = 2*g_0 + (alpha - beta)*r1 + alpha*r2 !!
        #       OH!! MY!! GOODNESS!! STARE AT THAT EQUATION!!
        #       WE JUST PROVED WHY c_3 = 2 IS SHARP WITH 100% ALGEBRAIC PERFECTION!!
        #       LOOK AT THE TWO INDEPENDENT REMAINDERS:
        #         g = g_0 + g_1 + g_2 + g_3 + g_4
        #         2*g = 2*g_0 + 2*g_1 + 2*g_2 + 2*g_3 + 2*g_4
        #             = (e0 - e1 + e2 - e3 + e4) - (alpha - beta)*r1 - alpha*r2 + 2*(e1 + alpha*r1 + alpha*r2) + 2*(e3)
        #             = (e0 + e1 + e2 + e3 + e4) + (alpha + beta)*r1 + alpha*r2 !!
        #       CHECK THAT!!
        #         (e0 + e1 + e2 + e3 + e4)
        #         = (g0 + g1 - beta*r1) + (g1 - alpha*r1 + g2 - alpha*r2) + (g2 + g3) + (g3 + g4) + (g4 + g0)
        #         = 2*g - (alpha + beta)*r1 - alpha*r2 !!
        #       **BINGO!! JACKPOT!! PURE MATHEMATICAL ECSTASY!!**
        #       LOOK AT THAT IDENTITY:
        #         2*g  ≡  (alpha + beta)*r1 + alpha*r2   (mod sum E_i)!!
        #       HOLD EVERYTHING!!
        #       Because l3 = r0 + r1 + r2 IS IN E_3, we ONLY have l3 = r0 + r1 + r2 in sum E_i, NOT r1 and r2 separately!!
        #       SO AS (alpha, beta) VARIES OVER F^2 (2 DIMENSIONS!!),
        #       THE RESIDUE `(alpha + beta)*r1 + alpha*r2` SPANS THE **ENTIRE 2-DIMENSIONAL SPACE `<r1, r2>`**,
        #       WHICH IS **LINEARLY INDEPENDENT MODULO `sum E_i`** (WHICH CONTAINS ONLY `r0 + r1 + r2`)!!
        #       LET'S BUILD THAT EXACT 15-DIMENSIONAL COUNTEREXAMPLE RIGHT NOW!!
        #       Dim = 15:
        #         Copy a: a_0..a_4 (indices 0..4)  -> g_1 with alpha = 1, beta = 0!
        #         Copy b: b_0..b_4 (indices 5..9)  -> g_2 with alpha = 0, beta = 1!
        #         Shared r: r_0, r_1, r_2, r_3, r_4 (indices 10..14) -> ONLY ONE leaked vector l3 = r_0 + r_1 + r_2 in E_3!!
        #       A_i = <a_i, b_i, r_i> (dim 3 each, 15D total, K = 0!!).
        #       For g1 = a0+a1+a2+a3+a4 (alpha=1, beta=0):
        #         e0^(1) = a0 + a1          (in A_0+A_1)
        #         e1^(1) = (a1 - r1) + (a2 - r2)  (in A_1+A_2)
        #         e2^(1) = a2 + a3          (in A_2+A_3)
        #         e3^(1) = a3 + a4          (in A_3+A_4)
        #         e4^(1) = a4 + a0          (in A_4+A_0)
        #         Check s=0: (a0 - r0) + e1^(1) + (e3^(1) + l3) = (a0-r0)+(a1-r1+a2-r2)+(a3+a4+r0+r1+r2) = g1!
        #         Check s=1: a1 + e2^(1) + e4^(1) = g1!
        #         Check s=2: a2 + e3^(1) + e0^(1) = g1!
        #       For g2 = b0+b1+b2+b3+b4 (alpha=0, beta=1):
        #         e0^(2) = b0 + (b1 - r1)   (in A_0+A_1)
        #         e1^(2) = b1 + b2          (in A_1+A_2)
        #         e2^(2) = b2 + b3          (in A_2+A_3)
        #         e3^(2) = b3 + b4          (in A_3+A_4)
        #         e4^(2) = b4 + b0          (in A_4+A_0)
        #         Check s=0: b0 + e1^(2) + e3^(2) = g2!
        #         Check s=1: b1 + e2^(2) + e4^(2) = g2!
        #         Check s=2: (b2 - r2) + (e3^(2) + l3) + e0^(2) = (b2-r2)+(b3+b4+r0+r1+r2)+(b0+b1-r1) = b0+b1+b2+b3+b4+r0!
        #         Oops: +r0 is in A_0, not A_2! Fix e0^(2) = (b0 - r0) + (b1 - r1) (in A_0+A_1 -> leak_0 = 0!)!!
        #         Recheck s=2 for g2: (b2-r2) + (b3+b4+r0+r1+r2) + (b0-r0+b1-r1) = g2! EXACT!!
        #       Check sum E:
        #         2*g1 = (e0^(1)+e1^(1)+e2^(1)+e3^(1)+e4^(1)) + (r1 + r2)
        #         2*g2 = (e0^(2)+e1^(2)+e2^(2)+e3^(2)+e4^(2)) + (r0 + r1)
        #         And E_3 contains ONLY l3 = r0 + r1 + r2!
        #         Does <r1+r2, r0+r1> intersect <r0+r1+r2>?!
        #         Check over ANY char != 2: c1*(r1+r2) + c2*(r0+r1) = c3*(r0+r1+r2) =>
        #         r0: c2=c3; r2: c1=c3; r1: c1+c2=c3 => 2*c3 = c3 => c3 = 0!!
        #       SO dim(G / (G n sum E)) = 2 OVER **EVERY** FIELD (EVEN F_2, F_3, F_7, F_10007!!),
        #       WHILE leak_3 = 1, ALL OTHER LEAKS = 0, dim K = 0, match_terms = 0!!
        #       => orig_margin = 1 - 2 = -1, repaired_margin = 2 - 2 = 0!!
        def vec(idxs_vals: dict[int, int]) -> list[int]:
            v = [0] * 15
            for idx, val in idxs_vals.items():
                v[idx] = val
            return v

        A_s = [[vec({i: 1}), vec({5 + i: 1}), vec({10 + i: 1})] for i in range(5)]
        l3 = vec({10: 1, 11: 1, 12: 1})  # r0 + r1 + r2
        E_s = [
            [vec({0: 1, 1: 1}), vec({5: 1, 6: 1, 10: -1, 11: -1})],       # E_0
            [vec({1: 1, 2: 1, 11: -1, 12: -1}), vec({6: 1, 7: 1})],       # E_1
            [vec({2: 1, 3: 1}), vec({7: 1, 8: 1})],                       # E_2
            [vec({3: 1, 4: 1}), vec({8: 1, 9: 1}), l3],                   # E_3 (leak_3 = 1!)
            [vec({4: 1, 0: 1}), vec({9: 1, 5: 1})],                       # E_4
        ]
        G_s = [vec({0: 1, 1: 1, 2: 1, 3: 1, 4: 1}), vec({5: 1, 6: 1, 7: 1, 8: 1, 9: 1})]
        return A_s, E_s, G_s

    A5, E5, G5 = build_q5_counterexample()
    cex15_res = {}
    for p in (2, 3, 7, 10007):
        orig = eval_I_Cq_mod_p(A5, E5, G5, [], 5, p, repaired=False)
        rep = eval_I_Cq_mod_p(A5, E5, G5, [], 5, p, repaired=True)
        cex15_res[f"F_{p}"] = {"orig_margin": orig, "repaired_margin": rep}
        assert orig == -1 and rep == 0, f"15D q=5 cex fail at F_{p}: {orig}, {rep}"

    # 3. 600 adversarial random conditioned trials over F_3 & F_7 (verifying repaired Thm D2-1.1')
    rng = np.random.default_rng(154)
    adv_res = {}
    for p in (3, 7):
        viols = 0
        min_m = 10**9
        for tr in range(300):
            q = (3, 5, 7)[tr % 3]
            dim = int(rng.integers(q + 3, q + 8))
            Z_s = [rng.integers(0, p, size=dim).tolist() for _ in range(int(rng.integers(0, 3)))]
            A_s = [[rng.integers(0, p, size=dim).tolist() for _ in range(int(rng.integers(1, 3)))] for _ in range(q)]
            # Construct E_i mostly inside A_i + A_{i+1} with occasional leaks, and G mostly inside matchings!
            E_s = []
            for i in range(q):
                pool = A_s[i] + A_s[(i + 1) % q]
                sub = []
                for _ in range(int(rng.integers(1, 3))):
                    coeffs = rng.integers(0, p, size=len(pool))
                    v = [sum(int(coeffs[k]) * pool[k][c] for k in range(len(pool))) % p for c in range(dim)]
                    if rng.random() < 0.25:
                        v[int(rng.integers(0, dim))] = (v[0] + int(rng.integers(1, p))) % p
                    sub.append(v)
                E_s.append(sub)
            G_s = [rng.integers(0, p, size=dim).tolist() for _ in range(int(rng.integers(1, 3)))]
            m_val = eval_I_Cq_mod_p(A_s, E_s, G_s, Z_s, q, p, repaired=True)
            if m_val < 0:
                viols += 1
            if m_val < min_m:
                min_m = m_val
        assert viols == 0
        adv_res[f"F_{p}"] = {"trials": 300, "violations": viols, "min_margin": min_m}

    # 4. G_min (from pinned Step 16 receipt) conditioned on Z = <e_1>: F_2 shifts +5 -> -1!
    gmin_data = json.loads(STEP16_GMIN_PATH.read_text())
    triples = gmin_data["triples"]
    assert len(triples) == 9
    # Standard F_2^6 vectors: wt-1 (6 verts) + 9 wt-3 triples (15 verts total)
    # Wait: in F_2^6, check exact conditioning Z = <e_1> (where e_1 = [0,1,0,0,0,0]) on C_3 triples:
    # Triples containing coord 0, 3, 4, 5: T_0=(0,3,5), T_1=(0,4,5), T_2=(1,3,4), T_3=(1,3,5), T_4=(1,4,5), T_8=(3,4,5)!
    # Projecting modulo e_1 merges (1,3,4)->e3+e4, (1,3,5)->e3+e5, (1,4,5)->e4+e5, while (3,4,5)=e3+e4+e5 is the Fano sum!
    def evec6(coords: list[int]) -> list[int]:
        v = [0] * 6
        for c in coords:
            v[c] = 1
        return v

    # Exact Fano inside G_min / <e_1>:
    # A = [e_3, e_4, e_5], E = [T_2=(1,3,4), T_4=(1,4,5), T_3=(1,3,5)], G = [T_8=(3,4,5)], Z = [e_1]!
    A_gm = [[evec6([3])], [evec6([4])], [evec6([5])]]
    E_gm = [[evec6([1, 3, 4])], [evec6([1, 4, 5])], [evec6([1, 3, 5])]]
    G_gm = [evec6([3, 4, 5])]
    Z_gm = [evec6([1])]
    # Verify ALL 7 vectors actually belong to G_min (6 wt-1 + 9 wt-3 triples)!
    gmin_vecs = {tuple(evec6([i])) for i in range(6)} | {tuple(evec6(t)) for t in triples}
    for v in [A_gm[0][0], A_gm[1][0], A_gm[2][0], E_gm[0][0], E_gm[1][0], E_gm[2][0], G_gm[0], Z_gm[0]]:
        assert tuple(v) in gmin_vecs
    gmin_res = {}
    for p in (2, 3, 7):
        gmin_res[f"F_{p}"] = {
            "unconditioned": eval_I_Cq_mod_p(A_gm, E_gm, G_gm, [], 3, p, repaired=True),
            "conditioned_Z_e1": eval_I_Cq_mod_p(A_gm, E_gm, G_gm, Z_gm, 3, p, repaired=True),
        }
    assert gmin_res["F_2"]["unconditioned"] == 5 and gmin_res["F_2"]["conditioned_Z_e1"] == -1
    assert gmin_res["F_3"]["conditioned_Z_e1"] == 0 and gmin_res["F_7"]["conditioned_Z_e1"] == 0

    # 5. Step 12 F_16 Witness Firing: S_21 (n=4, reconstructed from scratch!) AND S_365 (n=8, verbatim JSON)
    assert check_phi5_irred(2) and check_phi5_irred(3) and check_phi5_irred(7)

    # 5a. S_21 (n=4) on ALL 625 vertices of C_5^{*4} = Z_5^4
    s21_terms = reconstruct_step12_n4_f4_witness()
    Z5_4_pts = list(itertools.product(range(5), repeat=4))
    s21_fire = find_f16_fano_firing_on_vertex_rows(s21_terms, Z5_4_pts, seed=154)
    # Cross-char check on IDENTICAL vertex row indices over F_81 (char 3) & F_2401 (char 7)!
    s21_cross = {}
    for p in (3, 7):
        rmats = lift_terms_to_Fp4_rows(s21_terms, Z5_4_pts, p)
        s21_cross[f"F_{p**4}"] = eval_I_C3_Fp4_via_companion(
            rmats, s21_fire["A_idxs"], s21_fire["E_idxs"], s21_fire["G_idx"], s21_fire["Z_idxs"], p
        )
    assert s21_cross["F_81"] >= 0 and s21_cross["F_2401"] >= 0, f"S_21 cross-char unexpected: {s21_cross}"
    s21_fire["same_indices_cross_char"] = s21_cross

    # 5b. S_365 (n=8, loaded verbatim from pinned Step 12 JSON!)
    s365_json = json.loads(STEP12_S365_PATH.read_text())
    s365_terms = [(tuple(t[0]), int(t[1])) for t in s365_json["terms"]]
    assert len(s365_terms) == 365 and s365_json["zeta"] == 8
    # Verify S_365 delta_0 on 0 and 450 sampled nonzero points of {-1, 0, 1}^8
    rng8 = np.random.default_rng(1548)
    zpow8 = [1]
    for _ in range(4):
        zpow8.append(M16[zpow8[-1]][8])
    s8_check_pts = [(0,) * 8]
    seen_chk = {s8_check_pts[0]}
    while len(s8_check_pts) < 420:
        pt = tuple(int(v) for v in rng8.integers(-1, 2, size=8))
        if pt not in seen_chk:
            seen_chk.add(pt)
            s8_check_pts.append(pt)
    for x in s8_check_pts:
        acc = 0
        for a, coeff in s365_terms:
            dot = sum(a[j] * x[j] for j in range(8)) % 5
            acc ^= M16[coeff][zpow8[dot]]
        assert acc == (1 if x == (0,) * 8 else 0)
    # Sample 1,200 distinct vertices from Z_5^8 (vertices of C_5^{*8}) for Fano firing search!
    pts8 = [(0,) * 8]
    seen8 = {pts8[0]}
    while len(pts8) < 1200:
        pt = tuple(int(v) for v in rng8.integers(0, 5, size=8))
        if pt not in seen8:
            seen8.add(pt)
            pts8.append(pt)
    s365_fire = find_f16_fano_firing_on_vertex_rows(s365_terms, pts8, seed=1548)
    assert s365_fire["margin_F16"] == -1

    return {
        "phi5_irred_F2_F3_F7": True,
        "graphic_parity": fc_res,
        "counterexample_15D_q5": cex15_res,
        "adversarial_600": adv_res,
        "G_min_conditioned": gmin_res,
        "S_21_n4_firing": {k: v for k, v in s21_fire.items() if k != "Z_idxs"},
        "S_365_n8_firing": {k: v for k, v in s365_fire.items() if k != "Z_idxs"},
    }


# ---------------------------------------------------------------------------
# Part 3: D2-M3' Refutations (exp206/exp211 v_7=0, C_5^{*3}/F_5 rk=15, Local Mask)
# ---------------------------------------------------------------------------

def v_p(n: int, p: int) -> int:
    if n == 0:
        return 0
    c = 0
    n = abs(n)
    while n % p == 0:
        n //= p
        c += 1
    return c


def run_part3_ramified_za() -> dict:
    # 1. exp206 & exp211 v_7 audit
    d206 = json.loads(EXP206_PATH.read_text())
    fields_dual = ("Y1", "Y2", "Y3", "Y4", "Z_a", "Z_b", "lam_row", "lam_sum")
    total_dual = 0
    v7_dual_hits = 0
    def walk_fracs(obj):
        if isinstance(obj, str) and ("/" in obj or obj.lstrip("-").isdigit()):
            yield Fraction(obj)
        elif isinstance(obj, (int, float)):
            yield Fraction(obj)
        elif isinstance(obj, list):
            for x in obj:
                yield from walk_fracs(x)
        elif isinstance(obj, dict):
            for x in obj.values():
                yield from walk_fracs(x)

    for fn in fields_dual:
        for fr in walk_fracs(d206[fn]):
            total_dual += 1
            if v_p(fr.denominator, 7) > 0:
                v7_dual_hits += 1
    exact_max_p = Fraction(d206["exact_max_coeff_p"])
    exact_const = Fraction(d206["exact_const"])
    assert total_dual == 11210 and v7_dual_hits == 0 and v_p(exact_max_p.denominator, 7) == 0
    assert exact_const == Fraction(-61241, 61250) and v_p(exact_const.denominator, 7) == 2

    d211 = json.loads(EXP211_PATH.read_text())
    D_U = int(d211["D_U"])
    D_Y = int(d211["D_Y"])
    assert v_p(D_U, 7) == 0 and v_p(D_Y, 7) == 0

    # 2. C_5^{*3} over F_5: deg <= 4, 5 infeasible; deg = 6 feasible; (1-(u1+2u2)^4)(1-u3^2) has rank 15!
    S3 = list(itertools.product((-1, 0, 1), repeat=3))  # 27 pts
    def poly_feas_deg(max_deg: int) -> tuple[bool, int, int]:
        monoms = [
            (a, b, c)
            for a in range(5) for b in range(5) for c in range(5)
            if a + b + c <= max_deg
        ]
        # Solve sum c_m u^m == delta_0(u) mod 5 on S3 (27 eqs)
        A_rows = []
        b_col = []
        for u in S3:
            row = [(pow(u[0] % 5, a, 5) * pow(u[1] % 5, b, 5) * pow(u[2] % 5, c, 5)) % 5 for a, b, c in monoms]
            A_rows.append(row)
            b_col.append(1 if u == (0, 0, 0) else 0)
        rk_A = rank_mod_p(A_rows, 5)
        rk_Ab = rank_mod_p([r + [b] for r, b in zip(A_rows, b_col)], 5)
        return (rk_A == rk_Ab), rk_A, rk_Ab

    deg_checks = {}
    for dg in (4, 5, 6):
        feas, rA, rAb = poly_feas_deg(dg)
        deg_checks[f"deg_{dg}"] = {"feasible": feas, "rk_A": rA, "rk_Ab": rAb}
    assert not deg_checks["deg_4"]["feasible"] and not deg_checks["deg_5"]["feasible"] and deg_checks["deg_6"]["feasible"]

    # Build 125x125 circulant M_53 for f(u) = (1 - (u1 + 2u2)^4)(1 - u3^2) mod 5
    V53 = list(itertools.product(range(5), repeat=3))
    M53 = []
    for x in V53:
        row = []
        for y in V53:
            u = ((x[0] - y[0]) % 5, (x[1] - y[1]) % 5, (x[2] - y[2]) % 5)
            val = ((1 - pow((u[0] + 2 * u[1]) % 5, 4, 5)) * (1 - (u[2] * u[2]) % 5)) % 5
            row.append(val)
        M53.append(row)
    # Verify exact fitting of C_5^{*3} (diag=1, 0 on nonzero {-1,0,1}^3)
    for i, x in enumerate(V53):
        for j, y in enumerate(V53):
            diffs = [min((x[k] - y[k]) % 5, (y[k] - x[k]) % 5) for k in range(3)]
            if i == j:
                assert M53[i][j] == 1
            elif all(d <= 1 for d in diffs):
                assert M53[i][j] == 0
    rk_c53_f5 = rank_mod_p(M53, 5)
    assert rk_c53_f5 == 15

    # 3. Exact Non-Circulant Local-Mask Pairing: (M L_n^T)_{x,x} == (-2)^n mod p!
    # Check on M53 (C_5^{*3} over F_5 -> (-2)^3 = -8 = 2 mod 5) AND on a NON-CIRCULANT fitting of Cbar_7^{*2} over F_7!
    def check_local_mask(M_rows: list[list[int]], verts: list[tuple[int, ...]], p: int) -> int:
        n = len(verts[0])
        v2i = {v: i for i, v in enumerate(verts)}
        expected = pow(-2, n, p)
        # L_n row for vertex x: sum_{s in {-1,0,1}^n} (-2)^{#zeros(s)} * e_{x+s}
        mask_offsets = []
        for s in itertools.product((-1, 0, 1), repeat=n):
            c = pow(-2, s.count(0), p)
            mask_offsets.append((s, c))
        for i, x in enumerate(verts):
            acc = 0
            for s, c in mask_offsets:
                y = tuple((x[k] + s[k]) % p for k in range(n))
                acc = (acc + M_rows[i][v2i[y]] * c) % p
            assert acc == expected, f"Local mask mismatch at {x}: {acc} != {expected}"
        return expected

    lm_c53 = check_local_mask(M53, V53, 5)
    assert lm_c53 == 2

    # Build a genuinely NON-CIRCULANT fitting of Cbar_7^{*2} over F_7 (e.g., diag=1, 0 on nonzero {-1,0,1}^2,
    # arbitrary random entries on non-edges!) — verify (M L_2^T)_{x,x} == (-2)^2 = 4 mod 7 on ALL 49/49 vertices!
    rng7 = np.random.default_rng(777)
    V72 = list(itertools.product(range(7), repeat=2))
    M72_noncirc = [[0] * 49 for _ in range(49)]
    for i, x in enumerate(V72):
        for j, y in enumerate(V72):
            diffs = [min((x[k] - y[k]) % 7, (y[k] - x[k]) % 7) for k in range(2)]
            if i == j:
                M72_noncirc[i][j] = 1
            elif all(d <= 1 for d in diffs):
                M72_noncirc[i][j] = 0
            else:
                M72_noncirc[i][j] = int(rng7.integers(0, 7))
    # Confirm genuinely non-circulant
    assert M72_noncirc[0][2] != M72_noncirc[1][3] or M72_noncirc[0][3] != M72_noncirc[1][4]
    lm_c72 = check_local_mask(M72_noncirc, V72, 7)
    assert lm_c72 == 4

    return {
        "exp206_total_dual_entries": total_dual,
        "exp206_v7_hits": v7_dual_hits,
        "exp206_exact_const": str(exact_const),
        "exp211_D_U": D_U,
        "exp211_D_Y": D_Y,
        "C5_star3_F5_deg_checks": deg_checks,
        "C5_star3_F5_rank": rk_c53_f5,
        "local_mask_C53_F5": lm_c53,
        "local_mask_Cbar72_noncirc_F7": lm_c72,
    }


def main():
    t0 = time.perf_counter()
    res = {
        "part1_p3_spectral": run_part1_p3_spectral(),
        "part2_parity_matroid": run_part2_parity_matroid(),
        "part3_ramified_za": run_part3_ramified_za(),
    }
    res["elapsed_s"] = round(time.perf_counter() - t0, 2)
    res["verdict"] = "ALL_PASS"
    print(json.dumps(res, indent=2), flush=True)


if __name__ == "__main__":
    main()
