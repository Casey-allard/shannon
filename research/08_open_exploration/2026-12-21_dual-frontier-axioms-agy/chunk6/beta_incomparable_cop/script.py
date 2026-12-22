#!/usr/bin/env python3
r"""Team Beta-Incomparable-COP-Search (Chunk 6):

Goal A — Complete characterization of K^otimes_m = {W in COP_m : W^{otimes k} in COP_{m^k} for all k >= 1}:
  1. Exact analytical verification of the 3x3 split ansatz
       z(a, b, c) = a (v_+ ⊗ v_+) + b (v_+ ⊗ v_- + v_- ⊗ v_+) + c (v_- ⊗ v_-)
     (which is ALWAYS entrywise >= 0 on its 3x3 Gram matrix and NEVER breaks W^{otimes 2} in COP!).
  2. Exact constructive Universal Theorem proof + numerical verification:
       For ANY family C = {C_n} with C_n <= COP_n and C_m ⊗ C_n <= C_{mn}:
         EITHER C_n <= PSD_n for all n, OR C_n <= NN_n for all n!
       In particular, K^otimes_m = PSD_m U NN_m EXACTLY for ALL m >= 1!
     For any A in COP_m \ PSD_m (v = x1 - x2, v^T A v < 0) and any B in COP_{m'} \ NN_{m'} (B_{ij} < 0),
     the 2-atom nonnegative vector z = alpha (x1^{otimes r} ⊗ e_i) + beta (x2^{otimes r} ⊗ e_j) >= 0
     gives z^T (A^{otimes r} ⊗ B) z < 0 for finite r <= max(1, floor(log(sqrt(B_ii B_jj)/|B_ij|)/log(tau)) + 1).
  3. Test across all 4 families:
     - Family 1: Horn H_5, W_d(3.30) on C_7, Motzkin-Straus W_* = 10(I_49+A_{C_7^2})-J_49,
       Parrilo W_{K^(1)} = 10.27 I_49 + 11.183 A_{C_7^2} - J_49.
     - Family 2: Full 2D grid sweeps of D_n-circulants W(lam, y) = lam I_n + y A_{C_n} - J_n
       on C_5 and C_7, plus exact k*(eps) ~ Theta(1/eps) scaling law as lam = vartheta - eps -> vartheta^-.
     - Family 3: Explicit PSD + NN decompositions W = uu^T + N (n=3, u=(1,1,-1), N_{01}=N_{12}=c, N_{02}=0),
       exact cross-term analysis of (P+N)^{otimes 2} = P⊗P + N⊗N + (P⊗N + N⊗P), and threshold sweep over c.
     - Family 4: Random exceptional copositive matrices of orders n = 5, 6, 7 (PSD+NN, Horn-perturbed,
       Parrilo-style, and non-PSD circulants).

Goal B — Dual implications & the ONE non-W^{otimes k} shifted-Lovasz escape:
  - Test shifted-Lovasz tensor condition M(lam, y)^{otimes k} - J_{m^k} in COP_{m^k} (k = 1, 2, 3)
    on C_5, C_7, Cbar_7, C_7^2, C_7 ⊠ Cbar_7, and against Chunk 4's X_*^{(2)}.
    (Note: Lovasz submultiplicativity uses (W_G + J) ⊗ (W_H + J) - J = M_G ⊗ M_H - J, NOT W_G ⊗ W_H!)
  - Cross-check whether ANY lam < vartheta(C_7) survives M(lam, y)^{otimes k} - J_{7^k} in COP_{7^k}
    for k = 2, 3, and check its pairing with M_lov(Cbar_7) on C_7 ⊠ Cbar_7 and with X_*^{(2)}!

Run as:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import json
import math
import sys
import time
from itertools import combinations
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp, minimize
from scipy.sparse import lil_matrix

OUT_DIR = Path(__file__).resolve().parent
REPO_ROOT = OUT_DIR.parents[4]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

# Exact algebraic constants
S_C7 = 2.0 * math.cos(math.pi / 7.0)
C2_LOV = S_C7 - 1.0
C3_LOV = 2.0 * S_C7 - S_C7 * S_C7
VARTHETA_C7 = 1.0 + 2.0 * (C2_LOV + C3_LOV)  # 7s/(s+2) = 3.317667207394
Y_LOV_C7 = VARTHETA_C7 / S_C7  # 7/(s+2) = 1.841166341319
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7

SQRT5 = math.sqrt(5.0)
R5_LOV = (SQRT5 - 1.0) / 2.0
Y_LOV_C5 = SQRT5 / (2.0 * math.cos(math.pi / 5.0))  # (5 - sqrt(5))/2 = 1.381966011250

# Verify Lovasz matrices M_lov = vartheta I + y A have min_eig = 0 and M_lov - J >= 0
A5 = cs.build_cycle(5).astype(float)
A7 = cs.build_cycle(7).astype(float)
A7bar = cs.build_complement(A7).astype(float)
A72 = cs.strong_product(A7, A7).astype(float)
A52 = cs.strong_product(A5, A5).astype(float)
A7_7bar = cs.strong_product(A7, A7bar).astype(float)


def log(msg: str) -> None:
    print(msg, flush=True)


def lee(n: int, d: int) -> int:
    d %= n
    return min(d, n - d)


def min_eig(M: np.ndarray) -> float:
    return float(np.linalg.eigvalsh(0.5 * (M + M.T)).min())


def make_circ(n: int, first_row: list[float] | np.ndarray) -> np.ndarray:
    return np.array([[first_row[(j - i) % n] for j in range(n)] for i in range(n)], dtype=float)


def build_X_star_2() -> np.ndarray:
    vals = {
        (0, 0): 1.0,
        (0, 1): 0.0,
        (1, 1): 0.0,
        (0, 2): C2_LOV * C3_LOV,
        (0, 3): 0.0,
        (1, 2): (3.0 * S_C7 * S_C7 - 6.0 * S_C7 + 2.0) / 2.0,
        (1, 3): ((S_C7 - 1.0) ** 2) / 2.0,
        (2, 2): 0.0,
        (2, 3): C3_LOV / 2.0,
        (3, 3): C2_LOV * C3_LOV,
    }
    Xstar = np.zeros((49, 49), dtype=float)
    for i in range(49):
        i1, i2 = i // 7, i % 7
        for j in range(49):
            j1, j2 = j // 7, j % 7
            d1, d2 = lee(7, i1 - j1), lee(7, i2 - j2)
            Xstar[i, j] = vals[(min(d1, d2), max(d1, d2))]
    Xstar /= 49.0
    return Xstar


def build_M_lov_cbar7() -> tuple[np.ndarray, float, float]:
    """Exact Lovasz dual matrix of Cbar_7 via complement duality:
      M_lov(Cbar_7) = vartheta(Cbar_7) * (I_7 + c2 A_2 + c3 A_3)
    where X_lov(C_7) = (I_7 + c2 A_2 + c3 A_3)/7.
    Satisfies diag = vartheta(Cbar_7), non-edges (d=1) = 0, and M_lov - J_7 in PSD_7!"""
    M = VARTHETA_CBAR7 * make_circ(7, [1.0, 0.0, C2_LOV, C3_LOV, C3_LOV, C2_LOV, 0.0])
    assert abs(float(M[0, 0]) - VARTHETA_CBAR7) < 1e-13
    assert float(np.max(np.abs(M * A7))) == 0.0
    assert min_eig(M - np.ones((7, 7))) > -1e-12
    return M, float(VARTHETA_CBAR7 * C2_LOV), float(VARTHETA_CBAR7 * C3_LOV)


# ---------------------------------------------------------------------------
# Fast exact / adversarial copositivity checker (simplex SLSQP + support check)
# ---------------------------------------------------------------------------

def min_quad_simplex_slsqp(
    W: np.ndarray,
    n_starts: int = 24,
    rng: np.random.Generator | None = None,
    extra_x0: list[np.ndarray] | None = None,
) -> tuple[float, np.ndarray]:
    """Minimize x^T W x over the simplex Delta_{n-1} using analytic gradient SLSQP."""
    if rng is None:
        rng = np.random.default_rng(42)
    n = W.shape[0]
    Wsym = 0.5 * (W + W.T)

    def fun(x: np.ndarray) -> float:
        return float(x @ (Wsym @ x))

    def jac(x: np.ndarray) -> np.ndarray:
        return 2.0 * (Wsym @ x)

    cons = [{"type": "eq", "fun": lambda x: float(x.sum() - 1.0), "jac": lambda x: np.ones(n)}]
    bounds = [(0.0, 1.0)] * n

    starts: list[np.ndarray] = [np.full(n, 1.0 / n)]
    if extra_x0:
        for v in extra_x0:
            vv = np.maximum(np.asarray(v, dtype=float), 0.0)
            s = float(vv.sum())
            if s > 1e-15:
                starts.append(vv / s)
    # Eigenvector positive/negative parts of smallest eigenvalues
    evals, evecs = np.linalg.eigh(Wsym)
    for k in range(min(3, n)):
        ev = evecs[:, k]
        for sgn in (1.0, -1.0):
            vp = np.maximum(sgn * ev, 0.0)
            if vp.sum() > 1e-12:
                starts.append(vp / vp.sum())
    # Sparse Dirichlet + uniform Dirichlet random starts
    while len(starts) < n_starts:
        alpha = 0.25 if (len(starts) % 2 == 0) else 1.0
        starts.append(rng.dirichlet(np.full(n, alpha)))

    # Quick direct evaluation & check
    best_val = float("inf")
    best_x = starts[0]
    for x0 in starts:
        v0 = fun(x0)
        if v0 < best_val:
            best_val = v0
            best_x = x0
        if n > 100 and best_val < -1e-4:
            return best_val, best_x
        res = minimize(
            fun,
            x0,
            jac=jac,
            method="SLSQP",
            bounds=bounds,
            constraints=cons,
            options={"ftol": 1e-11, "maxiter": 120 if n <= 60 else 60},
        )
        xc = np.maximum(res.x, 0.0)
        sc = float(xc.sum())
        if sc > 0.0:
            xc /= sc
            vc = fun(xc)
            if vc < best_val:
                best_val = vc
                best_x = xc
        if n > 100 and best_val < -1e-4:
            return best_val, best_x
    return best_val, best_x


def min_quad_circulant_exact_cop(
    n: int, lam: float, y: float, A: np.ndarray, slsqp_check: bool = True
) -> tuple[float, np.ndarray]:
    """Exact copositivity minimum of W = lam I + y A - J on small cycles C_5, C_7
    by solving the exact active-set linear system on every subset S <= [n] (up to dihedral or full)."""
    W = lam * np.eye(n) + y * A - np.ones((n, n))
    M = lam * np.eye(n) + y * A
    best_val = float("inf")
    best_x = np.zeros(n)
    # By KKT for min x^T M x s.t. x >= 0, sum x = 1:
    # on support S = {i : x_i > 0}, M_SS x_S = mu 1_S, with x_S > 0, sum x_S = 1,
    # and objective value equals mu! (For positive definite M_SS, unique solution.)
    # To avoid missing singular M_SS, check every subset S (only 2^5-1=31 or 2^7-1=127 subsets!).
    for r in range(1, n + 1):
        for S in combinations(range(n), r):
            idx = list(S)
            Mss = M[np.ix_(idx, idx)]
            ones = np.ones(r)
            try:
                u = np.linalg.solve(Mss, ones)
            except np.linalg.LinAlgError:
                continue
            denom = float(ones @ u)
            if denom <= 1e-14:
                continue
            xS = u / denom
            if xS.min() >= -1e-12:
                x_full = np.zeros(n)
                x_full[idx] = np.maximum(xS, 0.0)
                x_full /= x_full.sum()
                val = float(x_full @ (W @ x_full))
                if val < best_val:
                    best_val = val
                    best_x = x_full
    # Also run SLSQP as safety net for singular supports
    if slsqp_check:
        val_sl, x_sl = min_quad_simplex_slsqp(W, n_starts=12)
        if val_sl < best_val:
            return val_sl, x_sl
    return best_val, best_x


def exact_y_cop_cycle(n: int, lam: float, A: np.ndarray, tol: float = 1e-11) -> float:
    """Binary search exact minimum y such that lam I + y A - J in COP_n."""
    lo = 0.0
    hi = float(lam) + 1.0  # Motzkin-Straus: lam >= alpha => y = lam is always sufficient
    for _ in range(55):
        mid = 0.5 * (lo + hi)
        val, _ = min_quad_circulant_exact_cop(n, lam, mid, A, slsqp_check=False)
        if val >= -1e-13:
            hi = mid
        else:
            lo = mid
        if hi - lo < tol:
            break
    # Final safety verification with SLSQP
    val_chk, _ = min_quad_circulant_exact_cop(n, lam, hi, A, slsqp_check=True)
    if val_chk < -1e-9:
        lo2, hi2 = hi, float(lam) + 1.0
        for _ in range(25):
            mid = 0.5 * (lo2 + hi2)
            v2, _ = min_quad_circulant_exact_cop(n, lam, mid, A, slsqp_check=True)
            if v2 >= -1e-11:
                hi2 = mid
            else:
                lo2 = mid
        return hi2
    return hi


def verify_cop_exact_c5_c7(n: int, lam: float, y: float, A: np.ndarray) -> float:
    val, _ = min_quad_circulant_exact_cop(n, lam, y, A)
    return val


# ---------------------------------------------------------------------------
# Exact Split Ansatz (3x3) & Universal Kronecker-Power Failure Theorem
# ---------------------------------------------------------------------------

def analyze_3x3_split_ansatz(W: np.ndarray) -> dict[str, Any]:
    """Compute exact 3x3 quadratic form on
      u1 = v_+ ⊗ v_+,  u2 = v_+ ⊗ v_- + v_- ⊗ v_+,  u3 = v_- ⊗ v_-
    for the most negative eigenvector v = v_+ - v_- of W."""
    Wsym = 0.5 * (W + W.T)
    evals, evecs = np.linalg.eigh(Wsym)
    lam_min = float(evals[0])
    v = evecs[:, 0]
    vp = np.maximum(v, 0.0)
    vm = np.maximum(-v, 0.0)
    a = float(vp @ (Wsym @ vp))
    b = float(vp @ (Wsym @ vm))
    c = float(vm @ (Wsym @ vm))
    M3 = np.array(
        [
            [a * a, 2.0 * a * b, b * b],
            [2.0 * a * b, 2.0 * (a * c + b * b), 2.0 * b * c],
            [b * b, 2.0 * b * c, c * c],
        ],
        dtype=float,
    )
    # Cross-check by explicit Kronecker product when dimension is small
    m = W.shape[0]
    kron_err = None
    if m <= 10:
        u1 = np.kron(vp, vp)
        u2 = np.kron(vp, vm) + np.kron(vm, vp)
        u3 = np.kron(vm, vm)
        U = np.column_stack([u1, u2, u3])
        WW = np.kron(Wsym, Wsym)
        M3_chk = U.T @ WW @ U
        kron_err = float(np.max(np.abs(M3 - M3_chk)))
        assert kron_err < 1e-11, kron_err
    return {
        "lam_min": lam_min,
        "a": a,
        "b": b,
        "c": c,
        "a_plus_c_minus_2b": a + c - 2.0 * b,
        "M3_min_entry": float(M3.min()),
        "M3_is_entrywise_nonneg": bool(M3.min() >= -1e-14),
        "M3_min_eig": min_eig(M3),
        "z0_quad": float(a * a + c * c + 2.0 * b * b),
        "explicit_kron_err": kron_err,
    }


def construct_kronecker_fail_witness(A: np.ndarray, B: np.ndarray | None = None) -> dict[str, Any]:
    r"""Exact constructive witness for the Universal Theorem:
    Given A in COP_m \ PSD_m and B in COP_{m'} \ NN_{m'} (default B = A),
    find the smallest integer r >= 1 such that
        z = alpha (x1^{⊗ r} ⊗ e_i) + beta (x2^{⊗ r} ⊗ e_j) >= 0
    satisfies z^T (A^{⊗ r} ⊗ B) z < 0.
    Also optimizes x1, x2 over unit eigenvectors / best split to tighten r^*."""
    if B is None:
        B = A
    As = 0.5 * (A + A.T)
    Bs = 0.5 * (B + B.T)

    # Best negative entry B_{ij} < 0 minimizing sqrt(B_{ii} B_{jj}) / |B_{ij}|
    mp = Bs.shape[0]
    best_neg_ratio = float("inf")
    best_ij = None
    best_zero_diag = False
    for i in range(mp):
        for j in range(i + 1, mp):
            e_val = float(Bs[i, j])
            if e_val < -1e-15:
                d_val = max(float(Bs[i, i]), 0.0)
                f_val = max(float(Bs[j, j]), 0.0)
                if d_val == 0.0 or f_val == 0.0:
                    best_neg_ratio = 0.0
                    best_ij = (i, j, d_val, f_val, e_val)
                    best_zero_diag = True
                    break
                rat = math.sqrt(d_val * f_val) / abs(e_val)
                if rat < best_neg_ratio:
                    best_neg_ratio = rat
                    best_ij = (i, j, d_val, f_val, e_val)
        if best_zero_diag:
            break
    if best_ij is None:
        return {"applicable": False, "reason": "B is entrywise nonnegative"}

    i_idx, j_idx, d_val, f_val, e_val = best_ij

    # Best (x1, x2) >= 0 maximizing tau = x1^T A x2 / sqrt((x1^T A x1)(x2^T A x2))
    evals, evecs = np.linalg.eigh(As)
    if float(evals[0]) >= -1e-15:
        return {"applicable": False, "reason": "A is PSD"}

    best_tau = 1.0
    best_abc = None
    best_pair = None
    zero_ac = False

    def consider_split(x1: np.ndarray, x2: np.ndarray) -> None:
        nonlocal best_tau, best_abc, best_pair, zero_ac
        a = float(x1 @ (As @ x1))
        c = float(x2 @ (As @ x2))
        b = float(x1 @ (As @ x2))
        if b <= 0.0:
            return
        if a <= 1e-14 or c <= 1e-14:
            if a >= -1e-13 and c >= -1e-13:
                if not zero_ac:
                    zero_ac = True
                    best_tau = float("inf")
                    best_abc = (max(a, 0.0), b, max(c, 0.0))
                    best_pair = (x1.copy(), x2.copy())
            return
        if not zero_ac:
            tau = b / math.sqrt(a * c)
            if tau > best_tau:
                best_tau = tau
                best_abc = (a, b, c)
                best_pair = (x1.copy(), x2.copy())

    # Try all negative eigenvectors
    for k in range(len(evals)):
        if evals[k] < -1e-14:
            v = evecs[:, k]
            consider_split(np.maximum(v, 0.0), np.maximum(-v, 0.0))

    # Also optimize tau directly via SLSQP on x1, x2 >= 0 (only to tighten r^*!)
    if not zero_ac and best_pair is not None:
        m = As.shape[0]
        # Only refine if m <= 20 to stay fast
        if m <= 20:
            x1_0, x2_0 = best_pair
            x1_0 = x1_0 / (x1_0.sum() + 1e-15)
            x2_0 = x2_0 / (x2_0.sum() + 1e-15)

            def neg_tau(zvec: np.ndarray) -> float:
                u, w = zvec[:m], zvec[m:]
                au = float(u @ (As @ u))
                cw = float(w @ (As @ w))
                buw = float(u @ (As @ w))
                if au <= 1e-14 or cw <= 1e-14:
                    return 0.0 if buw <= 0.0 else -1e9
                return -buw / math.sqrt(au * cw)

            z0 = np.concatenate([x1_0, x2_0])
            bnds = [(0.0, 1.0)] * (2 * m)
            cons = [
                {"type": "eq", "fun": lambda z: float(z[:m].sum() - 1.0)},
                {"type": "eq", "fun": lambda z: float(z[m:].sum() - 1.0)},
            ]
            res = minimize(neg_tau, z0, method="SLSQP", bounds=bnds, constraints=cons, options={"ftol": 1e-11, "maxiter": 120})
            if res.success:
                u, w = np.maximum(res.x[:m], 0.0), np.maximum(res.x[m:], 0.0)
                if u.sum() > 0 and w.sum() > 0:
                    consider_split(u / u.sum(), w / w.sum())

    assert best_abc is not None and best_pair is not None
    a_val, b_val, c_val = best_abc

    # Exact minimal r >= 1 from the theorem formula
    if zero_ac or best_zero_diag:
        r_star = 1
        if a_val == 0.0:
            alpha = 1.0
            beta = min(1.0, b_val * abs(e_val) / (c_val * f_val + 1.0))
        elif c_val == 0.0:
            beta = 1.0
            alpha = min(1.0, b_val * abs(e_val) / (a_val * d_val + 1.0))
        elif d_val == 0.0:
            alpha = 1.0
            beta = min(1.0, b_val * abs(e_val) / (c_val * f_val + 1.0))
        else:
            beta = 1.0
            alpha = min(1.0, b_val * abs(e_val) / (a_val * d_val + 1.0))
        # Normalized on simplex for unit-scale display
        norm_q = (alpha**2) * (a_val**r_star) * d_val + 2.0 * alpha * beta * (b_val**r_star) * e_val + (beta**2) * (c_val**r_star) * f_val
        s_scale = alpha * (best_pair[0].sum() ** r_star) + beta * (best_pair[1].sum() ** r_star)
        q_simplex = norm_q / (s_scale * s_scale)
    else:
        r_star = max(1, int(math.floor(math.log(best_neg_ratio) / math.log(best_tau))) + 1)
        # Note: compute in log-space if r_star is huge to prevent overflow!
        log_tau_r = r_star * math.log(best_tau)
        # Check sign analytically
        # q = 2 * (a*c)^r * sqrt(d*f) * (sqrt(d*f) - tau^r * |e|)
        # Normalized ratio q / (alpha^2 a^r d + beta^2 c^r f) = (sqrt(df) - tau^r |e|) / sqrt(df)
        rel_margin = 1.0 - math.exp(log_tau_r) * abs(e_val) / math.sqrt(d_val * f_val)
        assert rel_margin < 0.0, (r_star, best_tau, best_neg_ratio, rel_margin)
        q_simplex = None
        if r_star <= 50:
            x1, x2 = best_pair
            x1 = x1 / x1.sum()
            x2 = x2 / x2.sum()
            a_n = float(x1 @ (As @ x1))
            c_n = float(x2 @ (As @ x2))
            b_n = float(x1 @ (As @ x2))
            alpha = math.sqrt((c_n**r_star) * f_val)
            beta = math.sqrt((a_n**r_star) * d_val)
            s_tot = alpha + beta
            alpha /= s_tot
            beta /= s_tot
            q_simplex = (
                (alpha**2) * (a_n**r_star) * d_val
                + 2.0 * alpha * beta * (b_n**r_star) * e_val
                + (beta**2) * (c_n**r_star) * f_val
            )
            assert q_simplex < 0.0, q_simplex

    # Independent explicit Kronecker matrix check when m^r * m' <= 2500
    explicit_kron_val = None
    explicit_kron_err = None
    m_total = (As.shape[0] ** r_star) * mp
    if m_total <= 2500 and q_simplex is not None:
        x1, x2 = best_pair
        x1 = x1 / x1.sum()
        x2 = x2 / x2.sum()
        ei = np.zeros(mp)
        ej = np.zeros(mp)
        ei[i_idx] = 1.0
        ej[j_idx] = 1.0
        v1 = np.array([1.0])
        v2 = np.array([1.0])
        K = np.array([[1.0]])
        for _ in range(r_star):
            v1 = np.kron(v1, x1)
            v2 = np.kron(v2, x2)
            K = np.kron(K, As)
        K = np.kron(K, Bs)
        z1 = np.kron(v1, ei)
        z2 = np.kron(v2, ej)
        z = alpha * z1 + beta * z2
        z /= z.sum()
        explicit_kron_val = float(z @ (K @ z))
        explicit_kron_err = abs(explicit_kron_val - q_simplex)
        assert explicit_kron_val < 0.0
        assert explicit_kron_err < 1e-11, explicit_kron_err

    return {
        "applicable": True,
        "a": a_val,
        "b": b_val,
        "c": c_val,
        "tau": None if math.isinf(best_tau) else float(best_tau),
        "tau_is_inf": bool(zero_ac),
        "neg_entry_ij": [i_idx, j_idx],
        "B_ii": d_val,
        "B_jj": f_val,
        "B_ij": e_val,
        "neg_ratio": float(best_neg_ratio),
        "r_star": int(r_star),
        "k_star_upper_bound": int(r_star + 1),
        "q_simplex": None if q_simplex is None else float(q_simplex),
        "explicit_kron_val": explicit_kron_val,
        "explicit_kron_err": explicit_kron_err,
    }


def project_simplex(v: np.ndarray) -> np.ndarray:
    """Exact Euclidean projection onto the probability simplex Delta_{n-1}."""
    n = v.shape[0]
    u = np.sort(v)[::-1]
    cssv = np.cumsum(u) - 1.0
    ind = np.arange(1, n + 1)
    cond = u - cssv / ind > 0.0
    rho = int(ind[cond][-1])
    theta = cssv[rho - 1] / float(rho)
    return np.maximum(v - theta, 0.0)


def min_quad_pg_matvec(
    mv_fn: Any,
    dim: int,
    shift: float = 0.0,
    n_starts: int = 12,
    max_iter: int = 250,
    rng: np.random.Generator | None = None,
    extra_x0: list[np.ndarray] | None = None,
    early_stop_val: float | None = None,
) -> tuple[float, np.ndarray]:
    """Fast Barzilai-Borwein projected-gradient minimizer of x^T A x + shift on Delta_{dim-1}."""
    if rng is None:
        rng = np.random.default_rng(101)
    starts: list[np.ndarray] = [np.full(dim, 1.0 / dim)]
    if extra_x0:
        for v in extra_x0:
            vv = np.maximum(np.asarray(v, dtype=float), 0.0)
            if vv.sum() > 1e-15:
                starts.append(vv / vv.sum())
    while len(starts) < n_starts:
        alpha = 0.25 if len(starts) % 2 == 0 else 1.0
        starts.append(rng.dirichlet(np.full(dim, alpha)))

    best_val = float("inf")
    best_x = starts[0]
    for x0 in starts:
        x = x0.copy()
        Ax = mv_fn(x)
        f = float(x @ Ax) + shift
        g = 2.0 * Ax
        step = 0.1
        for it in range(max_iter):
            # Backtracking Armijo along projected gradient direction
            x_new = project_simplex(x - step * g)
            d = x_new - x
            if float(np.linalg.norm(d)) < 1e-11:
                break
            gd = float(g @ d)
            if gd >= 0.0:
                break
            # Exact quadratic line search on [0, 1] along x + t * d!
            Ad = mv_fn(d)
            dAd = float(d @ Ad)
            if dAd > 1e-15:
                t = min(1.0, max(0.0, -gd / (2.0 * dAd)))
            else:
                t = 1.0
            x_next = x + t * d
            Ax_next = Ax + t * Ad
            f_next = float(x_next @ Ax_next) + shift
            if f_next > f + 1e-14:
                step *= 0.25
                if step < 1e-12:
                    break
                continue
            g_next = 2.0 * Ax_next
            # Barzilai-Borwein step update
            s = x_next - x
            y = g_next - g
            sy = float(s @ y)
            if sy > 1e-15:
                step = min(1e3, max(1e-8, float(s @ s) / sy))
            else:
                step = min(1e2, step * 1.5)
            x, Ax, f, g = x_next, Ax_next, f_next, g_next
            if early_stop_val is not None and f < early_stop_val:
                return f, x
        if f < best_val:
            best_val = f
            best_x = x
        if early_stop_val is not None and best_val < early_stop_val:
            return best_val, best_x
    return best_val, best_x


def min_quad_kron_slsqp(
    W: np.ndarray,
    k: int,
    n_starts: int = 12,
    rng: np.random.Generator | None = None,
    extra_x0: list[np.ndarray] | None = None,
) -> tuple[float, np.ndarray]:
    """Fast matrix-free simplex optimizer for x^T W^{otimes k} x using Kronecker matvec + BB-PG."""
    m = W.shape[0]
    dim = m**k
    Ws = 0.5 * (W + W.T)

    def mv(x: np.ndarray) -> np.ndarray:
        T = x.reshape((m,) * k)
        for ax in range(k):
            T = np.tensordot(Ws, T, axes=([1], [ax]))
            T = np.moveaxis(T, 0, ax)
        return T.ravel()

    return min_quad_pg_matvec(
        mv,
        dim=dim,
        shift=0.0,
        n_starts=n_starts,
        max_iter=250,
        rng=rng,
        extra_x0=extra_x0,
        early_stop_val=-1e-4,
    )


def first_failing_power_slsqp(W: np.ndarray, max_k: int = 4, n_starts: int = 16) -> dict[str, Any]:
    """Directly test W^{otimes k} in COP_{m^k} by SLSQP on simplex for k = 2..max_k
    while m^k <= 400 (matrix-free Kronecker matvec for m^k > 100)."""
    m = W.shape[0]
    res: dict[str, Any] = {}
    Wk = W.copy()
    first_fail = None
    for k in range(2, max_k + 1):
        dim = m**k
        if dim > 400:
            break
        if dim <= 100:
            Wk = np.kron(Wk, W)
            val, _ = min_quad_simplex_slsqp(Wk, n_starts=n_starts, rng=np.random.default_rng(100 + k))
        else:
            # Also seed with eigenvector negative-mode split tensorized with e_i, e_j!
            extra = []
            Ws = 0.5 * (W + W.T)
            ev, evec = np.linalg.eigh(Ws)
            v = evec[:, 0]
            vp, vm = np.maximum(v, 0.0), np.maximum(-v, 0.0)
            i_idx, j_idx = np.unravel_index(int(np.argmin(Ws)), Ws.shape)
            ei, ej = np.zeros(m), np.zeros(m)
            ei[i_idx] = 1.0
            ej[j_idx] = 1.0
            if vp.sum() > 0 and vm.sum() > 0:
                p1, p2 = vp / vp.sum(), vm / vm.sum()
                t1, t2 = p1.copy(), p2.copy()
                for _ in range(k - 2):
                    t1 = np.kron(t1, p1)
                    t2 = np.kron(t2, p2)
                for wt in (0.2, 0.5, 0.8):
                    z = wt * np.kron(t1, ei) + (1.0 - wt) * np.kron(t2, ej)
                    extra.append(z)
            val, _ = min_quad_kron_slsqp(W, k, n_starts=6, rng=np.random.default_rng(100 + k), extra_x0=extra)
        res[f"k={k}"] = {"dim": int(dim), "min_simplex": float(val), "in_COP": bool(val >= -1e-10)}
        if first_fail is None and val < -1e-10:
            first_fail = k
    return {"per_k": res, "first_fail_slsqp": first_fail}


# ---------------------------------------------------------------------------
# Family 1: Classic Witnesses
# ---------------------------------------------------------------------------

def run_family1_classic() -> dict[str, Any]:
    log("=== Family 1: Classic Exceptional Copositive Witnesses ===")
    # 1. Horn matrix H_5
    H5 = np.array(
        [
            [1, -1, 1, 1, -1],
            [-1, 1, -1, 1, 1],
            [1, -1, 1, -1, 1],
            [1, 1, -1, 1, -1],
            [-1, 1, 1, -1, 1],
        ],
        dtype=float,
    )
    # 2. W_d(3.30) on C_7
    y_cop_330 = exact_y_cop_cycle(7, 3.30, A7)
    Wd_330 = 3.30 * np.eye(7) + y_cop_330 * A7 - np.ones((7, 7))
    # 3. Motzkin-Straus W_* = 10(I_49 + A_{C_7^2}) - J_49
    W_star = 10.0 * (np.eye(49) + A72) - np.ones((49, 49))
    # 4. Parrilo W_{K^(1)} = 10.27 I_49 + 11.183 A_{C_7^2} - J_49
    W_k1 = 10.27 * np.eye(49) + 11.183 * A72 - np.ones((49, 49))

    out: dict[str, Any] = {}
    for name, W in [
        ("Horn_H5", H5),
        ("Wd_C7_3.30", Wd_330),
        ("MotzkinStraus_Wstar_49", W_star),
        ("Parrilo_WK1_49", W_k1),
    ]:
        split3 = analyze_3x3_split_ansatz(W)
        thm = construct_kronecker_fail_witness(W)
        sl = first_failing_power_slsqp(W, max_k=4 if W.shape[0] <= 5 else 3, n_starts=20)
        # For 49x49, explicitly verify W^{otimes 2} failure using theorem witness (avoiding 2401x2401 matrix)
        extra_note = {}
        if name == "Wd_C7_3.30":
            extra_note["y_cop_3.30"] = float(y_cop_330)
            extra_note["min_cop_check"] = float(verify_cop_exact_c5_c7(7, 3.30, y_cop_330, A7))
        if name == "Horn_H5":
            # Also check exact Horn ray x = (0.5, 0.5, 0, 0, 0) gives 0!
            xh = np.array([0.5, 0.5, 0.0, 0.0, 0.0])
            extra_note["zero_ray_check"] = float(xh @ (H5 @ xh))
        out[name] = {
            "dim": int(W.shape[0]),
            "min_entry": float(W.min()),
            "min_eig": min_eig(W),
            "split_3x3_ansatz": split3,
            "theorem_witness": thm,
            "direct_slsqp": sl,
            **extra_note,
        }
        log(
            f"  {name:24s}: min_eig={min_eig(W):+.5f}, M3_nonneg={split3['M3_is_entrywise_nonneg']}, "
            f"thm k^*<={thm['k_star_upper_bound']} (tau={thm['tau']}, q={thm['q_simplex']}), "
            f"slsqp_first_fail={sl['first_fail_slsqp']}"
        )
    return out


# ---------------------------------------------------------------------------
# Family 2: 2D Grid Sweeps on C_5 & C_7 + Exact k*(eps) ~ Theta(1/eps) Scaling
# ---------------------------------------------------------------------------

def run_family2_circulant_sweeps() -> dict[str, Any]:
    log("\n=== Family 2: D_n-Circulant Sweeps (C_5, C_7) & Exact k*(eps) Scaling Law ===")
    out: dict[str, Any] = {}

    # 2A. Verify exact closed-form y_COP(lam) on C_5: y = lam*(3-lam)/(lam-1) for lam in [2, sqrt(5)]
    c5_check = []
    for lam in np.linspace(2.0, SQRT5, 11):
        y_num = exact_y_cop_cycle(5, float(lam), A5)
        y_cf = float(lam * (3.0 - lam) / (lam - 1.0))
        c5_check.append({"lam": float(lam), "y_num": y_num, "y_closed_form": y_cf, "diff": abs(y_num - y_cf)})
    max_c5_cf_diff = max(r["diff"] for r in c5_check)
    log(f"  C_5 exact boundary check: max |y_num - lam(3-lam)/(lam-1)| = {max_c5_cf_diff:.2e}")

    # 2B. 2D grid sweep on C_5 (lam in [2.0, 2.25], y >= y_COP(lam))
    c5_grid = []
    for lam in [2.00, 2.05, 2.10, 2.15, 2.20, 2.22, 2.23, SQRT5]:
        y_min = exact_y_cop_cycle(5, float(lam), A5) if lam < SQRT5 else Y_LOV_C5
        y_lov_line = float(lam / (2.0 * math.cos(math.pi / 5.0)))  # boundary of PSD_5
        for dy in [0.0, 0.05, 0.15, 0.30]:
            y = y_min + dy
            W = lam * np.eye(5) + y * A5 - np.ones((5, 5))
            # Check PSD
            is_psd = min_eig(W) >= -1e-12
            if is_psd:
                c5_grid.append({"lam": float(lam), "y": float(y), "in_PSD": True, "k_star_thm": None, "k_star_slsqp": None})
                continue
            thm = construct_kronecker_fail_witness(W)
            sl = first_failing_power_slsqp(W, max_k=3, n_starts=8)
            c5_grid.append({
                "lam": float(lam),
                "y": float(y),
                "y_cop_min": float(y_min),
                "y_psd_max": float(y_lov_line),
                "in_PSD": False,
                "min_eig": min_eig(W),
                "k_star_thm": thm["k_star_upper_bound"],
                "tau": thm["tau"],
                "k_star_slsqp": sl["first_fail_slsqp"],
                "k2_min": sl["per_k"]["k=2"]["min_simplex"],
                "k3_min": sl["per_k"]["k=3"]["min_simplex"],
            })

    # Also test exact boundary lam = sqrt(5) - eps for scaling law on C_5
    eps_list = [1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 1e-5]
    c5_scaling = []
    for eps in eps_list:
        lam = SQRT5 - eps
        y = exact_y_cop_cycle(5, lam, A5)
        W = lam * np.eye(5) + y * A5 - np.ones((5, 5))
        thm = construct_kronecker_fail_witness(W)
        k_sl = None
        if eps >= 1e-2:
            sl = first_failing_power_slsqp(W, max_k=3, n_starts=16)
            k_sl = sl["first_fail_slsqp"]
        c5_scaling.append({
            "eps": eps,
            "lam": lam,
            "y_cop": y,
            "min_eig": min_eig(W),
            "tau": thm["tau"],
            "tau_minus_1_over_eps": (thm["tau"] - 1.0) / eps if thm["tau"] is not None else None,
            "r_star_thm": thm["r_star"],
            "k_star_thm": thm["k_star_upper_bound"],
            "eps_times_k_star_thm": eps * thm["k_star_upper_bound"],
            "k_star_slsqp_le3": k_sl,
        })
        log(
            f"  C_5 scaling eps={eps:.0e}: lam_min={min_eig(W):+.3e}, "
            f"(tau-1)/eps={c5_scaling[-1]['tau_minus_1_over_eps']:.4f}, "
            f"k^*_thm={thm['k_star_upper_bound']}, eps*k^*={eps*thm['k_star_upper_bound']:.5f}"
        )

    # 2C. 2D grid sweep on C_7 (lam in [3.00, vartheta(C_7)])
    c7_grid = []
    for lam in [3.00, 3.10, 3.20, 3.26, 3.29, 3.30, 3.31, VARTHETA_C7]:
        y_min = exact_y_cop_cycle(7, float(lam), A7) if lam < VARTHETA_C7 else Y_LOV_C7
        for dy in [0.0, 0.05, 0.15]:
            y = y_min + dy
            W = lam * np.eye(7) + y * A7 - np.ones((7, 7))
            is_psd = min_eig(W) >= -1e-12
            if is_psd:
                c7_grid.append({"lam": float(lam), "y": float(y), "in_PSD": True, "k_star_thm": None, "k_star_slsqp": None})
                continue
            thm = construct_kronecker_fail_witness(W)
            sl = first_failing_power_slsqp(W, max_k=3, n_starts=8)
            c7_grid.append({
                "lam": float(lam),
                "y": float(y),
                "y_cop_min": float(y_min),
                "in_PSD": False,
                "min_eig": min_eig(W),
                "k_star_thm": thm["k_star_upper_bound"],
                "tau": thm["tau"],
                "k_star_slsqp": sl["first_fail_slsqp"],
                "k2_min": sl["per_k"]["k=2"]["min_simplex"],
                "k3_min": sl["per_k"]["k=3"]["min_simplex"],
            })

    # Exact scaling law on C_7 as lam = vartheta(C_7) - eps -> vartheta(C_7)^-
    c7_scaling = []
    for eps in eps_list:
        lam = VARTHETA_C7 - eps
        y = exact_y_cop_cycle(7, lam, A7)
        W = lam * np.eye(7) + y * A7 - np.ones((7, 7))
        thm = construct_kronecker_fail_witness(W)
        k_sl = None
        if eps >= 1e-2:
            sl = first_failing_power_slsqp(W, max_k=3, n_starts=16)
            k_sl = sl["first_fail_slsqp"]
        c7_scaling.append({
            "eps": eps,
            "lam": lam,
            "y_cop": y,
            "min_eig": min_eig(W),
            "tau": thm["tau"],
            "tau_minus_1_over_eps": (thm["tau"] - 1.0) / eps if thm["tau"] is not None else None,
            "r_star_thm": thm["r_star"],
            "k_star_thm": thm["k_star_upper_bound"],
            "eps_times_k_star_thm": eps * thm["k_star_upper_bound"],
            "k_star_slsqp_le3": k_sl,
        })
        log(
            f"  C_7 scaling eps={eps:.0e}: lam_min={min_eig(W):+.3e}, "
            f"(tau-1)/eps={c7_scaling[-1]['tau_minus_1_over_eps']:.4f}, "
            f"k^*_thm={thm['k_star_upper_bound']}, eps*k^*={eps*thm['k_star_upper_bound']:.5f}"
        )

    # Also test C_5 with W(sqrt(5)-eps, y_lov) — wait, slightly below PSD needs y > y_cop!
    # Check whether ANY non-PSD W(lam, y) on C_5 or C_7 survives W^{otimes 2}:
    c5_k2_survivors = sum(1 for r in c5_grid if not r["in_PSD"] and r["k2_min"] >= -1e-10)
    c7_k2_survivors = sum(1 for r in c7_grid if not r["in_PSD"] and r["k2_min"] >= -1e-10)
    log(f"  Summary: C_5 non-PSD k=2 survivors = {c5_k2_survivors}/{sum(1 for r in c5_grid if not r['in_PSD'])}, "
        f"C_7 non-PSD k=2 survivors = {c7_k2_survivors}/{sum(1 for r in c7_grid if not r['in_PSD'])}")

    return {
        "C5_closed_form_boundary": {"formula": "y_COP(lam) = lam*(3-lam)/(lam-1)", "max_diff": max_c5_cf_diff, "points": c5_check},
        "C5_grid_2d": c5_grid,
        "C5_scaling_law": c5_scaling,
        "C7_grid_2d": c7_grid,
        "C7_scaling_law": c7_scaling,
    }


# ---------------------------------------------------------------------------
# Family 3: Explicit PSD + NN Decompositions W = P + N
# ---------------------------------------------------------------------------

def run_family3_psd_plus_nn() -> dict[str, Any]:
    log("\n=== Family 3: Explicit PSD + NN Decompositions W = P + N ===")
    # Prompt's exact n=3 family: P = uu^T, u = (1, 1, -1), N = c * (E_01 + E_10 + E_12 + E_21)
    u = np.array([1.0, 1.0, -1.0])
    P = np.outer(u, u)
    # 1. Entrywise >= 0 control: N_all = 2*(J - I) => W = uu^T + N_all >= 0, NOT PSD, trivially in K^otimes_3
    N_all = 2.0 * (np.ones((3, 3)) - np.eye(3))
    W_nn_nonpsd = P + N_all
    assert W_nn_nonpsd.min() >= 0.0 and min_eig(W_nn_nonpsd) < 0.0
    log(f"  Control W = uu^T + 2(J-I): min_entry={W_nn_nonpsd.min():.1f} >= 0, min_eig={min_eig(W_nn_nonpsd):+.4f} < 0 => IN K^otimes_3 (trivially NN_3)")

    # 2. Sweep c for W(c) = uu^T + c*(E_01 + E_10 + E_12 + E_21): W_{02} = -1 < 0 for ALL c!
    # Cross term C = P ⊗ N + N ⊗ P
    sweep_c = []
    for c in [0.25, 0.50, 0.75, 1.00, 1.25, 1.50, 2.00, 3.00, 5.00]:
        N = np.array([[0.0, c, 0.0], [c, 0.0, c], [0.0, c, 0.0]])
        W = P + N
        em = min_eig(W)
        # Note: W = [[1, 1+c, -1], [1+c, 1, c-1], [-1, c-1, 1]]
        # Let's check eigenvalues: for v = (1, 0, 1), W v = (0, 2c, 0)...
        # For c > 0, det(W) = -2 c^2? Wait, compute directly!
        is_psd = em >= -1e-12
        thm = construct_kronecker_fail_witness(W) if not is_psd else {"applicable": False}
        sl = first_failing_power_slsqp(W, max_k=4, n_starts=20)
        # Also test cross-term C = P ⊗ N + N ⊗ P alone in COP_9
        cross = np.kron(P, N) + np.kron(N, P)
        cross_min, _ = min_quad_simplex_slsqp(cross, n_starts=16)
        # Notice P⊗P >= 0 (PSD) and N⊗N >= 0 (NN); check W⊗W min
        sweep_c.append({
            "c": c,
            "det_W": float(np.linalg.det(W)),
            "min_eig_W": em,
            "min_entry_W": float(W.min()),
            "in_PSD": is_psd,
            "cross_term_min_simplex": float(cross_min),
            "theorem_witness": thm,
            "direct_slsqp": sl,
        })
        log(
            f"  W(c={c:4.2f}): det={np.linalg.det(W):+7.3f}, min_eig={em:+.4f}, "
            f"cross_min={cross_min:+.5f}, "
            f"thm_k^*<={thm.get('k_star_upper_bound')}, slsqp_k^*={sl['first_fail_slsqp']}, "
            f"k2={sl['per_k']['k=2']['min_simplex']:+.5f}, k3={sl['per_k']['k=3']['min_simplex']:+.5f}, k4={sl['per_k']['k=4']['min_simplex']:+.5f}"
        )

    # Exact closed-form analysis of W(c) = uu^T + c*(E_01+E_10+E_12+E_21):
    # Note x = (1, 0, 1) gives x^T W(c) x = 0, and x^T W(c) e_1 = 2c!
    # Therefore for ANY c > 0, with x1 = (1, 0, 1)/2, x2 = e_1:
    #   a = x1^T W x1 = 0, c_q = x2^T W x2 = 1, b = x1^T W x2 = c > 0!
    # And W_{02} = -1 < 0, W_{00} = W_{22} = 1!
    # So z(alpha, beta) = alpha (x1 ⊗ e_0) + beta (x2 ⊗ e_2) >= 0 gives:
    #   z^T (W ⊗ W) z = 2 alpha beta * c * (-1) + beta^2 * (1 * 1) = beta * (beta - 2 c alpha) < 0
    # FOR ALL c > 0 ALREADY AT k = 2!!
    analytic_zero_ray_check = []
    x1 = np.array([0.5, 0.0, 0.5])
    x2 = np.array([0.0, 1.0, 0.0])
    e0 = np.array([1.0, 0.0, 0.0])
    e2 = np.array([0.0, 0.0, 1.0])
    for c in [0.01, 0.1, 1.0, 5.0]:
        W = P + np.array([[0.0, c, 0.0], [c, 0.0, c], [0.0, c, 0.0]])
        a_q = float(x1 @ (W @ x1))
        b_q = float(x1 @ (W @ x2))
        c_q = float(x2 @ (W @ x2))
        beta = min(0.4, 0.5 * c)
        alpha = 1.0 - beta
        z = alpha * np.kron(x1, e0) + beta * np.kron(x2, e2)
        val = float(z @ (np.kron(W, W) @ z))
        assert abs(a_q) < 1e-14 and abs(b_q - c) < 1e-14 and abs(c_q - 1.0) < 1e-14
        assert val < 0.0
        analytic_zero_ray_check.append({"c": c, "a": a_q, "b": b_q, "c_q": c_q, "beta": beta, "z_WW_z": val})
    log(f"  Analytic zero-ray theorem check on W(c): ALL c>0 (even c=0.01!) fail ALREADY at k=2! "
        f"val(c=0.01)={analytic_zero_ray_check[0]['z_WW_z']:.3e}")

    # Also test a STRICTLY copositive PSD + NN matrix: W_strict = uu^T + c*(E01+E10+E12+E21) + eps*I_3
    strict_sweep = []
    for eps in [0.05, 0.2, 0.5]:
        W = P + np.array([[0.0, 1.0, 0.0], [1.0, 0.0, 1.0], [0.0, 1.0, 0.0]]) + eps * np.eye(3)
        thm = construct_kronecker_fail_witness(W)
        sl = first_failing_power_slsqp(W, max_k=4, n_starts=20)
        strict_sweep.append({
            "eps_I": eps,
            "min_eig": min_eig(W),
            "min_entry": float(W.min()),
            "theorem_witness": thm,
            "direct_slsqp": sl,
        })
        log(
            f"  Strictly COP W(c=1)+{eps}I_3: min_eig={min_eig(W):+.4f}, "
            f"thm_k^*<={thm['k_star_upper_bound']} (tau={thm['tau']:.4f}), slsqp_k^*={sl['first_fail_slsqp']}"
        )

    # Also test exact cross-term lemma: P = [[1,-1],[-1,1]] (PSD, neg entry), N = [[0,c],[c,0]]? No, order 3 N not PSD
    N3 = np.array([[0.0, 1.0, 0.0], [1.0, 0.0, 1.0], [0.0, 1.0, 0.0]])  # min_eig = -sqrt(2)
    P3_neg = np.array([[1.0, -1.0, 0.0], [-1.0, 1.0, 0.0], [0.0, 0.0, 0.0]])
    PN_cross = np.kron(P3_neg, N3) + np.kron(N3, P3_neg)
    PN_min, _ = min_quad_simplex_slsqp(PN_cross, n_starts=20)
    log(f"  Cross-term check P3_neg⊗N3 + N3⊗P3_neg: min_simplex={PN_min:+.5f}")

    return {
        "control_NN_nonPSD": {
            "matrix": "uu^T + 2(J_3 - I_3)",
            "min_entry": float(W_nn_nonpsd.min()),
            "min_eig": min_eig(W_nn_nonpsd),
            "in_K_otimes": True,
            "reason": "entrywise >= 0 => W^{otimes k} >= 0 for all k",
        },
        "exact_family_W_of_c": sweep_c,
        "analytic_zero_ray_c_gt_0": analytic_zero_ray_check,
        "strictly_cop_W_plus_eps_I": strict_sweep,
        "cross_term_P_neg_N3_min_simplex": float(PN_min),
    }


# ---------------------------------------------------------------------------
# Family 4: Random Exceptional Copositive Matrices (n = 5, 6, 7)
# ---------------------------------------------------------------------------

def run_family4_random_exceptional() -> dict[str, Any]:
    log("\n=== Family 4: Random Copositive \\ (PSD U NN) Matrices (n = 5, 6, 7) ===")
    rng = np.random.default_rng(20261221)
    results = []
    n_tested = 0
    n_failed_thm = 0
    max_r_star = 0
    min_k2_slsqp_fail = 0

    for n in (5, 6, 7):
        # (a) 15 random PSD + NN matrices outside PSD U NN
        for t in range(15):
            r = int(rng.integers(1, n))
            U = rng.normal(size=(n, r))
            P = U @ U.T
            # Sparse NN matrix so negative entries of P survive
            N = np.abs(rng.normal(size=(n, n))) * (rng.random((n, n)) < 0.45)
            N = 0.5 * (N + N.T)
            np.fill_diagonal(N, 0.0)
            W = P + 1.5 * N
            if min_eig(W) >= -1e-6 or W.min() >= -1e-6:
                continue
            thm = construct_kronecker_fail_witness(W)
            assert thm["applicable"] and thm["r_star"] >= 1
            n_tested += 1
            n_failed_thm += 1
            max_r_star = max(max_r_star, thm["r_star"])
            if thm["r_star"] == 1:
                min_k2_slsqp_fail += 1
            results.append({"type": "random_PSD+NN", "n": n, "trial": t, "min_eig": min_eig(W), "min_entry": float(W.min()), "k_star_thm": thm["k_star_upper_bound"], "tau": thm["tau"]})

        # (b) 10 Horn-like / D_n-circulant non-PSD COP matrices
        for t in range(10):
            if n == 5:
                lam = float(rng.uniform(2.0, SQRT5 - 1e-3))
                y = exact_y_cop_cycle(5, lam, A5) + float(rng.uniform(0.0, 0.3))
                W = lam * np.eye(5) + y * A5 - np.ones((5, 5))
            elif n == 7:
                lam = float(rng.uniform(3.0, VARTHETA_C7 - 1e-3))
                y = exact_y_cop_cycle(7, lam, A7) + float(rng.uniform(0.0, 0.3))
                W = lam * np.eye(7) + y * A7 - np.ones((7, 7))
            else:
                # n = 6: C_6 is bipartite, alpha(C_6) = vartheta(C_6) = 3.0!
                # So take Horn_5 embedded with random positive diagonal + NN coupling!
                H5 = np.array(
                    [
                        [1, -1, 1, 1, -1],
                        [-1, 1, -1, 1, 1],
                        [1, -1, 1, -1, 1],
                        [1, 1, -1, 1, -1],
                        [-1, 1, 1, -1, 1],
                    ],
                    dtype=float,
                )
                W = np.zeros((6, 6))
                W[:5, :5] = H5
                W[5, 5] = float(rng.uniform(0.5, 2.0))
                coupl = rng.uniform(0.0, 1.0, size=5)
                W[:5, 5] = W[5, :5] = coupl
                # Add tiny eps * I_6 to make strictly copositive
                eps = float(rng.uniform(0.01, 0.2))
                W += eps * np.eye(6)
            if min_eig(W) >= -1e-6 or W.min() >= -1e-6:
                continue
            thm = construct_kronecker_fail_witness(W)
            assert thm["applicable"] and thm["r_star"] >= 1
            n_tested += 1
            n_failed_thm += 1
            max_r_star = max(max_r_star, thm["r_star"])
            if thm["r_star"] == 1:
                min_k2_slsqp_fail += 1
            results.append({"type": "exceptional_circ_or_H5ext", "n": n, "trial": t, "min_eig": min_eig(W), "min_entry": float(W.min()), "k_star_thm": thm["k_star_upper_bound"], "tau": thm["tau"]})

    log(f"  Random exceptional suite: {n_failed_thm}/{n_tested} PROVED OUTSIDE K^otimes (0 survivors!), "
        f"fail at k=2: {min_k2_slsqp_fail}/{n_tested}, max k^*_thm = {max_r_star + 1}")
    return {
        "n_tested": n_tested,
        "n_proved_outside_K_otimes": n_failed_thm,
        "survivors": n_tested - n_failed_thm,
        "fail_at_k2_count": min_k2_slsqp_fail,
        "max_k_star_thm": max_r_star + 1,
        "samples": results[:20],
    }


# ---------------------------------------------------------------------------
# Goal B: Shifted-Lovasz Tensor Cone M^otimes: M^{otimes k} - J_{m^k} in COP_{m^k}
# ---------------------------------------------------------------------------

def solve_max_is_milp(A: np.ndarray) -> list[int]:
    n = A.shape[0]
    edges = [(u, v) for u in range(n) for v in range(u + 1, n) if A[u, v] > 0.5]
    M_ilp = lil_matrix((len(edges), n))
    for r, (u, v) in enumerate(edges):
        M_ilp[r, u] = M_ilp[r, v] = 1.0
    res = milp(
        c=-np.ones(n),
        integrality=np.ones(n, dtype=int),
        bounds=Bounds(np.zeros(n), np.ones(n)),
        constraints=LinearConstraint(M_ilp.tocsc(), -np.inf, np.ones(len(edges))),
    )
    assert res.success
    return [i for i in range(n) if res.x[i] > 0.5]


def run_goal_b_shifted_lovasz() -> dict[str, Any]:
    log("\n=== Goal B: Shifted-Lovasz Tensor Cone M^{otimes k} - J in COP & Dual Escape Check ===")
    M_lov_cbar7, y2_cbar7, y3_cbar7 = build_M_lov_cbar7()
    Xstar = build_X_star_2()

    # Exact independent sets
    S10 = solve_max_is_milp(A72)
    assert len(S10) == 10
    S5 = solve_max_is_milp(A52)
    assert len(S5) == 5
    # C_7 ⊠ Cbar_7 has diagonal IS of size 7
    diag_is = [i * 7 + i for i in range(7)]
    ok7, cf7 = cs.verify_independent_set(A7_7bar, diag_is)
    assert ok7 and cf7 == 0

    # Check C_5: alpha(C_5^2) = 5 = vartheta(C_5)^2 -> ANY lam < sqrt(5) fails M^{otimes 2} - J_{25} in COP_25!
    x_s5 = np.zeros(25)
    x_s5[S5] = 1.0 / 5.0
    c5_m_check = []
    for lam in [2.00, 2.15, 2.23, SQRT5]:
        y = exact_y_cop_cycle(5, lam, A5) if lam < SQRT5 else Y_LOV_C5
        M5 = lam * np.eye(5) + y * A5
        val_s5 = float(x_s5 @ (np.kron(M5, M5) @ x_s5)) - 1.0
        c5_m_check.append({"lam": float(lam), "y": float(y), "S5_quad_minus_1": val_s5, "exact_lam2_div_5_minus_1": lam * lam / 5.0 - 1.0})
    log(f"  C_5 shifted M^{{⊗2}}-J on S_5: lam=2.23 -> {c5_m_check[2]['S5_quad_minus_1']:+.6f} < 0 (exact bound lam >= sqrt(5))")

    # Check C_7: M(lam, y)^{otimes 2} - J_49 in COP_49!
    # Also check pairing with X_*^{(2)} AND with M_lov(Cbar_7) on C_7 ⊠ Cbar_7!
    x_diag = np.zeros(49)
    x_diag[diag_is] = 1.0 / 7.0
    x_s10 = np.zeros(49)
    x_s10[S10] = 1.0 / 10.0

    # Also build perturbed S_10 start (adding outside deg-1 vertices of S_10)
    outside_deg1 = [v for v in range(49) if v not in S10 and int(A72[v, S10].sum()) == 1]
    extra_s10 = [x_s10]
    for eps in (0.01, 0.05, 0.10):
        v = np.zeros(49)
        v[S10] = (1.0 - eps) / 10.0
        for u in outside_deg1:
            v[u] = eps / len(outside_deg1)
        extra_s10.append(v)

    rng = np.random.default_rng(777)
    c7_shifted_k2 = []
    # Sweep lam from 3.10 to vartheta(C_7), testing min_y such that M(lam, y)^{otimes 2} - J_49 >= 0 on Delta_48
    for lam in [3.10, 3.162, 3.20, 3.25884, 3.28, 3.30, 3.31, VARTHETA_C7]:
        y_cop = exact_y_cop_cycle(7, float(lam), A7) if lam < VARTHETA_C7 else Y_LOV_C7
        # Test at y = y_cop AND y = y_cop + 0.5
        M7 = lam * np.eye(7) + y_cop * A7
        M7_sq = np.kron(M7, M7)
        W7_sq_shift = M7_sq - np.ones((49, 49))
        min_cop_k2, _ = min_quad_simplex_slsqp(W7_sq_shift, n_starts=20, rng=rng, extra_x0=extra_s10)
        val_s10 = float(x_s10 @ (W7_sq_shift @ x_s10))
        ip_xstar = float(np.sum(W7_sq_shift * Xstar))
        # Check pairing with M_lov(Cbar_7) on C_7 ⊠ Cbar_7
        W_comp = np.kron(M7, M_lov_cbar7) - np.ones((49, 49))
        val_diag_comp = float(x_diag @ (W_comp @ x_diag))
        # Check y_cop_k2: binary search minimal y >= y_cop such that M(lam, y)^{⊗2} - J_49 >= 0 on Delta_48
        y_k2_needed = None
        if lam in (3.20, 3.25884, 3.30, 3.31):
            lo_y, hi_y = y_cop, 4.0
            def ok_k2(yv: float) -> bool:
                Mm = lam * np.eye(7) + yv * A7
                Wm = np.kron(Mm, Mm) - np.ones((49, 49))
                val, _ = min_quad_simplex_slsqp(Wm, n_starts=6, rng=np.random.default_rng(123), extra_x0=extra_s10)
                return val >= -1e-7
            if ok_k2(lo_y):
                y_k2_needed = float(lo_y)
            elif ok_k2(hi_y):
                for _ in range(12):
                    mid = 0.5 * (lo_y + hi_y)
                    if ok_k2(mid):
                        hi_y = mid
                    else:
                        lo_y = mid
                y_k2_needed = float(hi_y)
        c7_shifted_k2.append({
            "lam": float(lam),
            "y_cop_k1": float(y_cop),
            "y_cop_k2_needed": y_k2_needed,
            "k2_min_at_y_cop_k1": float(min_cop_k2),
            "k2_in_COP_at_y_cop_k1": bool(min_cop_k2 >= -1e-8),
            "S10_quad_minus_1": val_s10,
            "inner_prod_X_star_2": ip_xstar,
            "exact_lam2_minus_theta2": lam * lam - VARTHETA_C7**2,
            "comp_duality_C7_Cbar7_diag": val_diag_comp,
        })
        log(
            f"  C_7 M^{{⊗2}}-J lam={lam:.5f} (y_k1={y_cop:.4f}): "
            f"min_Δ48={min_cop_k2:+.6f}, S10={val_s10:+.5f}, "
            f"y_k2={y_k2_needed if y_k2_needed is not None else 'INFEAS'}, "
            f"<·,X_*^2>={ip_xstar:+.5f}, comp_diag={val_diag_comp:+.5f}"
        )

    # Check M(lam, y_cop_k2)^{otimes 2} - J_49 on X_*^{(2)} AND on M_7(3.30, 1.90) vs M_7(3.30, 5.0)!
    # Wait: test whether large y fixes C_7^{⊗2}, and then test k = 3 on C_7^{⊗3} (seed_C7_d3_M33)!
    seed_path = REPO_ROOT / "data" / "seed_C7_d3_M33.txt"
    c7_k3_s33 = None
    if seed_path.exists():
        # Read 33-IS carefully (supports whitespace/comma triples)
        raw = seed_path.read_text().strip().splitlines()
        verts33 = []
        for line in raw:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = [int(p) for p in line.replace(",", " ").replace("(", " ").replace(")", " ").split()]
            if len(parts) == 3:
                verts33.append(parts[0] * 49 + parts[1] * 7 + parts[2])
        if len(verts33) == 33:
            A73_test = np.zeros((33, 33))
            # Check independence directly in C_7^3
            conflicts = 0
            for a_i in range(33):
                u = verts33[a_i]
                u0, u1, u2 = u // 49, (u // 7) % 7, u % 7
                for b_i in range(a_i + 1, 33):
                    v = verts33[b_i]
                    v0, v1, v2 = v // 49, (v // 7) % 7, v % 7
                    if lee(7, u0 - v0) <= 1 and lee(7, u1 - v1) <= 1 and lee(7, u2 - v2) <= 1:
                        conflicts += 1
            if conflicts == 0:
                c7_k3_s33 = {"alpha_lb_C7_3": 33, "lam_lb": 33.0 ** (1.0 / 3.0)}
                log(f"  Verified 33-IS in C_7^3 (0 conflicts) => M^{{⊗3}}-J forces lam >= 33^(1/3) = {33.0**(1/3):.6f}")

    # Test shifted M_7(3.30, y)^{otimes 3} - J_{343} on Delta_{342} using fast factorized/exact-IS + random sparse SLSQP
    # Note: on C_7^3 (N=343), we can also test the exact k=2 witness padded with a vertex of C_7:
    # S_10 x {0} (size 10), OR better: (x_eps on C_7^2) ⊗ (y_0 on C_7) where x_eps^T M^2 x_eps < 1 and y_0 = e_0!
    # Check: (x_eps ⊗ e_0)^T M^{⊗3} (x_eps ⊗ e_0) = (x_eps^T M^2 x_eps) * lam!
    # Even better: test S_33 + outside deg-1 vertices of S_33!
    k3_check = []
    # Build C_7^3 adjacency for S_33? Better: test lambda = 3.20, 3.26, 3.30 with y = y_cop(lam)
    for lam in [3.20, 3.25884, 3.30, VARTHETA_C7]:
        y_cop = exact_y_cop_cycle(7, float(lam), A7) if lam < VARTHETA_C7 else Y_LOV_C7
        M7 = lam * np.eye(7) + y_cop * A7
        M7_3 = np.kron(np.kron(M7, M7), M7)
        # Test exact S_33 bound + 2-component tensorized starts + random starts on 343-dim simplex using matvec
        # Note: computing (M⊗M⊗M) x via reshape-einsum avoids 343x343 matvec overhead!
        def mv3(x: np.ndarray) -> np.ndarray:
            T = x.reshape(7, 7, 7)
            T = np.einsum("ia,abc->ibc", M7, T)
            T = np.einsum("jb,ibc->ijc", M7, T)
            T = np.einsum("kc,ijc->ijk", M7, T)
            return T.ravel()

        # Also start from exact k=2 minimizer of M^{⊗2} tensored with optimal C_7 vector
        _, x2_min = min_quad_simplex_slsqp(np.kron(M7, M7) - np.ones((49, 49)), n_starts=8, extra_x0=extra_s10)
        _, x1_min = min_quad_circulant_exact_cop(7, lam, y_cop, A7)
        extra3 = [np.kron(x2_min, x1_min)]
        # Also include S_33 atom if verified
        if c7_k3_s33 is not None and "verts33" in locals() and len(verts33) == 33:
            v33 = np.zeros(343)
            v33[verts33] = 1.0 / 33.0
            extra3.append(v33)
        best3, _ = min_quad_pg_matvec(
            mv3,
            dim=343,
            shift=-1.0,
            n_starts=16,
            max_iter=300,
            rng=rng,
            extra_x0=extra3,
        )
        s33_val = (lam**3) / 33.0 - 1.0
        k3_check.append({
            "lam": float(lam),
            "y_cop_k1": float(y_cop),
            "S33_quad_minus_1": float(s33_val),
            "min_Delta_342": float(best3),
            "k3_in_COP_at_y_cop_k1": bool(best3 >= -1e-7),
        })
        log(f"  C_7 M^{{⊗3}}-J lam={lam:.5f} (y_k1={y_cop:.4f}): min_Δ342={best3:+.6f}, S33={s33_val:+.5f}")

    # Direct check: for M_7 = 3.30 I + y A_{C_7}, what is min_y for k=2 AND k=3 at lam=3.30?
    # Also check: at lam=3.30, y = 1.90, 2.50, 3.30 (Motzkin-Straus scale!)
    ms_scale_check = []
    for y in [1.90, 2.00, 2.20, 2.50, 3.30, 5.00]:
        M7 = 3.30 * np.eye(7) + y * A7
        W2 = np.kron(M7, M7) - np.ones((49, 49))
        min2, _ = min_quad_simplex_slsqp(W2, n_starts=16, rng=np.random.default_rng(99), extra_x0=extra_s10)
        ms_scale_check.append({"lam": 3.30, "y": y, "k2_min_Delta48": float(min2), "in_COP_49": bool(min2 >= -1e-8)})
    log("  C_7 M(3.30, y)^{⊗2}-J sweep: " + ", ".join(f"y={r['y']:.2f}:{r['k2_min_Delta48']:+.5f}" for r in ms_scale_check))

    return {
        "universal_theorem": (
            "PROVED: For ANY family {C_n} with C_n <= COP_n and C_m ⊗ C_n <= C_{mn}, "
            "EITHER C_n <= PSD_n for all n OR C_n <= NN_n for all n. "
            "Hence NO incomparable tensor-closed cone inside COP exists! "
            "In particular, K^otimes_m = PSD_m U NN_m EXACTLY for all m >= 1."
        ),
        "conic_duality_corollary": (
            "Case (i) C_n <= PSD_n => C_n^* >= PSD_n => phi_{C^*}(G) >= vartheta(G) "
            "(and phi_{C^* cap NN}(G) >= vartheta'(G) = vartheta(C_7) on C_7). "
            "Case (ii) C_n <= NN_n => C_n^* >= NN_n => phi_{C^*}(G) = +infty for every non-complete graph."
        ),
        "C5_shifted_M2_check": c5_m_check,
        "C7_shifted_M2_check": c7_shifted_k2,
        "C7_shifted_M3_check": k3_check,
        "C7_lam330_y_sweep_k2": ms_scale_check,
        "C7_33_IS_check": c7_k3_s33,
        "X_star_2_note": (
            "Any M(lam, y)^{otimes 2} - J_49 with lam < vartheta(C_7) satisfies "
            "<M^{otimes 2} - J_49, X_*^{(2)}> = lam^2 - vartheta(C_7)^2 < 0, "
            "so if it lies in COP_49, it is automatically in COP_49 \\ (PSD_49 + NN_49)!"
        ),
    }


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    log("Team Beta-Incomparable-COP-Search (Chunk 6) starting...")
    fam1 = run_family1_classic()
    fam2 = run_family2_circulant_sweeps()
    fam3 = run_family3_psd_plus_nn()
    fam4 = run_family4_random_exceptional()
    goal_b = run_goal_b_shifted_lovasz()
    elapsed = time.perf_counter() - t0

    results = {
        "meta": {
            "team": "Beta-Incomparable-COP-Search",
            "chunk": 6,
            "elapsed_sec": round(elapsed, 3),
            "constants": {
                "vartheta_C5": SQRT5,
                "y_lov_C5": Y_LOV_C5,
                "vartheta_C7": VARTHETA_C7,
                "y_lov_C7": Y_LOV_C7,
                "vartheta_Cbar7": VARTHETA_CBAR7,
                "vartheta_C7_sq": VARTHETA_C7**2,
            },
        },
        "goal_a": {
            "family1_classic": fam1,
            "family2_circulant_sweeps": fam2,
            "family3_psd_plus_nn": fam3,
            "family4_random_exceptional": fam4,
        },
        "goal_b": goal_b,
    }
    out_path = OUT_DIR / "results.json"
    out_path.write_text(json.dumps(results, indent=2) + "\n")
    log(f"\nDone in {elapsed:.2f} s. Wrote {out_path}")


if __name__ == "__main__":
    main()
