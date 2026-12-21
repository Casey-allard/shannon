#!/usr/bin/env python3
"""p1_qi_w1 — Non-signaling vs entanglement-assisted vs classical zero-error separation norms.

Tests all 3 Species 2 gates across:
  1. Reference hierarchy: classical alpha(G), Lovasz/DSW vartheta(G), Schrijver vartheta'(G),
     Szegedy vartheta+(G), and CLMW/Shannon-feedback non-signaling alpha_NS(G) = chi_bar_f(G).
  2. Separable / PPT-constrained primal Lovasz SDP across strong-product cuts G | H
     (certified analytically + numerically via explicit separable decomposition of X_G* (x) X_H*).
  3. Maximally correlated state negativity ||rho_X^{T_B}||_1 = ||X||_{l1}, l1-coherence,
     and relative entropy of coherence 2^{C_rel.ent(X*)}.
  4. Complement-projector entanglement check: Pentagon UPB (C5^2) vs C7^2 (d=5, I_10).
  5. Ternary Bell-local correlation cone LOC_n^(0) = cone{s s^T : s in {-1,0,1}^n}
     (plus nonnegative intersection and k=2 alphabet on C5), with exact analytic odd-cycle witnesses.
  6. Symmetric Bell-cut quadratic norm phi_symcut(G) = (1/n) min max_{s in {+-1}^n} s^T M s
     (unconstrained and PSD variants), with explicit submultiplicativity refutations.

Runs cleanly under:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

REPO_ROOT = Path(__file__).resolve().parents[9]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
THETA_C7_LOWER_LEAN = 3.258840066218353


def evaluate_species2_gates(vals: dict[str, float | None]) -> dict:
    """Evaluate all 3 Species 2 gates (matching checks/verify_candidate.py tolerances)."""
    req = ("Kbar_2", "Kbar_3", "Kbar_4", "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7")
    checks: dict[str, dict] = {}
    for m in (2, 3, 4):
        k = f"Kbar_{m}"
        v = vals.get(k)
        checks[f"gate1.validity.{k}"] = {
            "passed": v is not None and v >= m - 1e-12,
            "observed": v,
            "required": f">= {m}",
        }
    for lhs_k, a_k, b_k in (
        ("C5_sq", "C5", "C5"),
        ("C7_sq", "C7", "C7"),
        ("C7_x_Cbar7", "C7", "Cbar7"),
    ):
        lhs, a, b = vals.get(lhs_k), vals.get(a_k), vals.get(b_k)
        if lhs is None or a is None or b is None:
            checks[f"gate1.submultiplicative.{lhs_k}"] = {
                "passed": None,
                "observed": {"lhs": lhs, "rhs": None if (a is None or b is None) else a * b},
                "required": f"{lhs_k} <= {a_k} * {b_k}",
            }
        else:
            rhs = a * b
            checks[f"gate1.submultiplicative.{lhs_k}"] = {
                "passed": lhs <= rhs + 1e-12,
                "observed": {"lhs": lhs, "rhs": rhs, "excess": lhs - rhs},
                "required": f"{lhs_k} <= {a_k} * {b_k}",
            }
    c5 = vals.get("C5")
    checks["gate2.C5"] = {
        "passed": c5 is not None and c5 >= SQRT5 - 1e-12,
        "observed": c5,
        "required": f">= sqrt(5) = {SQRT5:.16f}",
    }
    c7 = vals.get("C7")
    checks["gate3.C7_below_vartheta"] = {
        "passed": c7 is not None and c7 < VARTHETA_C7,
        "observed": c7,
        "required": f"< vartheta(C7) = {VARTHETA_C7:.16f}",
    }
    c7_sound = c7 is not None and c7 >= THETA_C7_LOWER_LEAN - 1e-12
    checks["soundness.C7_ge_lean_lower"] = {
        "passed": c7_sound,
        "observed": c7,
        "required": f">= Theta_LB(C7) = {THETA_C7_LOWER_LEAN:.15f}",
    }
    cb7 = vals.get("Cbar7")
    checks["gate3.Cbar7_above_vartheta"] = {
        "passed": cb7 is not None and cb7 > VARTHETA_C7_COMP,
        "observed": cb7,
        "required": f"> vartheta(Cbar7) = {VARTHETA_C7_COMP:.16f}",
    }
    prod = None if (c7 is None or cb7 is None) else c7 * cb7
    checks["complement_duality.C7_Cbar7"] = {
        "passed": prod is not None and prod >= 7.0 - 1e-9,
        "observed": prod,
        "required": ">= 7.0",
    }
    all_present = all(vals.get(k) is not None for k in req)
    all_passed = all_present and all(c["passed"] is True for c in checks.values())
    failed = [k for k, c in checks.items() if c["passed"] is False]
    return {"all_passed": all_passed, "failed_checks": failed, "checks": checks}


def lovasz_primal(A: np.ndarray, nonnegative: bool = False, szegedy: bool = False) -> tuple[float, np.ndarray]:
    """Exact Lovasz vartheta, Schrijver vartheta' (X>=0), or Szegedy vartheta+ (X_uv<=0 on E)."""
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) > 0:
        if szegedy:
            cons.append(X[edges[:, 0], edges[:, 1]] <= 0)
        else:
            cons.append(X[edges[:, 0], edges[:, 1]] == 0)
    if nonnegative:
        cons.append(X >= 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL)
    assert prob.status == cp.OPTIMAL, f"CLARABEL status: {prob.status}"
    return float(prob.value), np.asarray(X.value, dtype=float)


def fractional_packing_lp(A: np.ndarray) -> float:
    """Exact alpha_f(G) = chi_bar_f(G) = CLMW non-signaling capacity alpha_NS(N_G)."""
    n = A.shape[0]
    adj = [set(np.flatnonzero(A[i])) for i in range(n)]
    cliques: list[set[int]] = []

    def bk(R: set[int], P: set[int], X: set[int]) -> None:
        if not P and not X:
            cliques.append(R)
            return
        u = next(iter(P | X))
        for v in list(P - adj[u]):
            bk(R | {v}, P & adj[v], X & adj[v])
            P.remove(v)
            X.add(v)

    bk(set(), set(range(n)), set())
    A_ub = np.zeros((len(cliques), n))
    for i, cl in enumerate(cliques):
        for v in cl:
            A_ub[i, v] = 1.0
    res = linprog(-np.ones(n), A_ub=A_ub, b_ub=np.ones(len(cliques)), bounds=(0, 1), method="highs")
    assert res.success, res.message
    return float(-res.fun)


def exact_alpha_small(A: np.ndarray) -> int:
    """Exact independence number via bitmask branch-and-bound."""
    n = A.shape[0]
    adj = [int(sum((1 << j) for j in range(n) if A[i, j])) for i in range(n)]
    best = 0

    def dfs(avail: int, size: int) -> None:
        nonlocal best
        if size + avail.bit_count() <= best:
            return
        if avail == 0:
            best = max(best, size)
            return
        lsb = avail & -avail
        v = lsb.bit_length() - 1
        dfs(avail & ~adj[v] & ~lsb, size + 1)
        dfs(avail & ~lsb, size)

    dfs((1 << n) - 1, 0)
    return best


def separable_product_certificate(A1: np.ndarray, A2: np.ndarray) -> dict:
    """Certify X1* (x) X2* is feasible for BOTH vartheta_SEP and vartheta_PPT on G1 boxtimes G2."""
    v1, X1 = lovasz_primal(A1)
    v2, X2 = lovasz_primal(A2)
    X_prod = np.kron(X1, X2)
    d1, d2 = A1.shape[0], A2.shape[0]
    A_prod = cs.strong_product(A1, A2)
    edges = np.argwhere(np.triu(A_prod, k=1) == 1)
    max_edge = float(np.max(np.abs(X_prod[edges[:, 0], edges[:, 1]]))) if len(edges) else 0.0
    X_pt = X_prod.reshape(d1, d2, d1, d2).transpose(0, 3, 2, 1).reshape(d1 * d2, d1 * d2)
    e1, U1 = np.linalg.eigh(X1)
    e2, U2 = np.linalg.eigh(X2)
    recon = sum(
        (max(e1[i], 0.0) * max(e2[j], 0.0))
        * np.outer(np.kron(U1[:, i], U2[:, j]), np.kron(U1[:, i], U2[:, j]))
        for i in range(d1)
        for j in range(d2)
        if e1[i] > 1e-12 and e2[j] > 1e-12
    )
    obj = float(np.sum(X_prod))
    return {
        "vartheta_product": v1 * v2,
        "certified_separable_obj": obj,
        "trace": float(np.trace(X_prod)),
        "max_edge_violation": max_edge,
        "min_eig_X_prod": float(np.linalg.eigvalsh(X_prod).min()),
        "min_eig_partial_transpose": float(np.linalg.eigvalsh(X_pt).min()),
        "explicit_separable_recon_err": float(np.max(np.abs(X_prod - recon))),
        "equals_vartheta_product": abs(obj - v1 * v2) < 1e-7,
    }


def coherence_and_negativity_diagnostics(graphs: dict[str, np.ndarray]) -> dict:
    """Maximally correlated state negativity ||rho_X^{T_B}||_1 = ||X||_l1 and C_rel.ent(X*)."""
    def vn_entropy(M: np.ndarray) -> float:
        ev = np.linalg.eigvalsh(M)
        ev = ev[ev > 1e-14]
        return float(-np.sum(ev * np.log2(ev)))

    out = {}
    for name, A in graphs.items():
        val, X = lovasz_primal(A)
        d = np.diag(X)
        d = d[d > 1e-14]
        S_diag = float(-np.sum(d * np.log2(d)))
        S_X = vn_entropy(X)
        c_rel = S_diag - S_X
        l1_coh = float(np.sum(np.abs(X)) - np.trace(X))
        # Direct partial transpose check on rho_X = sum X_uv |uu><vv|
        n = A.shape[0]
        rho_pt = np.zeros((n * n, n * n))
        for u in range(n):
            for v in range(n):
                rho_pt[u * n + v, v * n + u] = X[u, v]
        pt_trace_norm = float(np.sum(np.abs(np.linalg.eigvalsh(rho_pt))))
        out[name] = {
            "vartheta": val,
            "min_X_entry": float(X.min()),
            "is_entrywise_nonneg": bool(X.min() >= -1e-9),
            "l1_coherence": l1_coh,
            "rho_X_PT_trace_norm": pt_trace_norm,
            "matches_l1_norm_err": abs(pt_trace_norm - float(np.sum(np.abs(X)))),
            "matches_vartheta_err": abs(pt_trace_norm - val),
            "S_Delta_X": S_diag,
            "S_X": S_X,
            "C_rel_ent_bits": c_rel,
            "two_pow_C_rel_ent": float(2.0 ** c_rel),
        }
    return out


def complement_projector_entanglement_audit() -> dict:
    """Compare I - P_I on C5^2 (Pentagon UPB in R^3 x R^3) and C7^2 (I_10 in R^5 x R^5)."""
    def pt(M: np.ndarray, d: int) -> np.ndarray:
        return M.reshape(d, d, d, d).transpose(0, 3, 2, 1).reshape(d * d, d * d)

    def realign(M: np.ndarray, d: int) -> np.ndarray:
        return M.reshape(d, d, d, d).transpose(0, 2, 1, 3).reshape(d * d, d * d)

    # C5^2: exact 3D Lovasz orthonormal rep of C5 (self-complementary)
    c5 = math.cos(math.pi / 5.0)
    ct5 = math.sqrt(c5 / (1.0 + c5))
    st5 = math.sqrt(1.0 - ct5 * ct5)
    a5 = 4.0 * math.pi / 5.0
    U5 = np.array([[ct5, st5 * math.cos(a5 * k), st5 * math.sin(a5 * k)] for k in range(5)])
    A5 = cs.build_cycle(5)
    ne5 = np.argwhere(np.triu(1 - A5 - np.eye(5, dtype=np.int8), k=1) == 1)
    # U5 has edges orthogonal (angle 4pi/5), so 2-step indexing gives non-edges orthogonal:
    W5 = np.array([U5[(2 * k) % 5] for k in range(5)])
    assert float(np.max(np.abs((W5 @ W5.T)[ne5[:, 0], ne5[:, 1]]))) < 1e-12
    I5 = [(i, (2 * i) % 5) for i in range(5)]
    ok5, _ = cs.verify_independent_set(cs.strong_product(A5, A5), [a * 5 + b for a, b in I5])
    assert ok5
    vecs5 = np.array([np.kron(W5[a], W5[b]) for a, b in I5])
    assert float(np.max(np.abs(vecs5 @ vecs5.T - np.eye(5)))) < 1e-12
    P5 = vecs5.T @ vecs5
    rho5 = (np.eye(9) - P5) / 4.0
    ccnr5 = float(np.sum(np.linalg.svd(realign(rho5, 3), compute_uv=False)))
    pt5_min = float(np.linalg.eigvalsh(pt(rho5, 3)).min())

    # C7^2: exact 5D Lovasz orthonormal rep of C7 extracted from X*(Cbar7)
    A7 = cs.build_cycle(7)
    A7c = cs.build_complement(A7)
    _, X7c = lovasz_primal(A7c)
    ev7c, U7c = np.linalg.eigh(X7c)
    idx = np.flatnonzero(ev7c > 1e-8)
    W7 = U7c[:, idx] * np.sqrt(ev7c[idx])
    W7 = W7 / np.linalg.norm(W7, axis=1, keepdims=True)
    d7 = W7.shape[1]
    ne7 = np.argwhere(np.triu(A7c, k=1) == 1)
    max_ne7 = float(np.max(np.abs((W7 @ W7.T)[ne7[:, 0], ne7[:, 1]])))
    I10 = [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
    ok10, _ = cs.verify_independent_set(cs.strong_product(A7, A7), [a * 7 + b for a, b in I10])
    assert ok10
    vecs10 = np.array([np.kron(W7[a], W7[b]) for a, b in I10])
    max_g10_err = float(np.max(np.abs(vecs10 @ vecs10.T - np.eye(10))))
    P10 = vecs10.T @ vecs10
    rho15 = (np.eye(d7 * d7) - P10) / (d7 * d7 - 10)
    ccnr15 = float(np.sum(np.linalg.svd(realign(rho15, d7), compute_uv=False)))
    pt15_min = float(np.linalg.eigvalsh(pt(rho15, d7)).min())
    evals_rho15 = np.linalg.eigvalsh(rho15)

    return {
        "C5_sq_pentagon_UPB": {
            "local_dim": 3,
            "code_size": 5,
            "complement_rank": int(np.sum(np.linalg.eigvalsh(rho5) > 1e-7)),
            "pt_min_eig": pt5_min,
            "is_PPT": bool(pt5_min >= -1e-9),
            "ccnr_norm": ccnr5,
            "entangled_by_CCNR": bool(ccnr5 > 1.0 + 1e-9),
        },
        "C7_sq_I10_complement": {
            "local_dim": int(d7),
            "code_size": 10,
            "max_non_edge_ip": max_ne7,
            "I10_gram_max_err": max_g10_err,
            "complement_rank_tol_1e7": int(np.sum(evals_rho15 > 1e-7)),
            "pt_min_eig": pt15_min,
            "is_PPT": bool(pt15_min >= -1e-9),
            "ccnr_norm": ccnr15,
            "entangled_by_CCNR": bool(ccnr15 > 1.0 + 1e-9),
        },
    }


def bell_local_cone_lp(A: np.ndarray, k: int = 1, nonneg_entries: bool = False) -> dict:
    """Exact max { <J, X> : X in cone{s s^T : s in {-k..k}^n}, tr X = 1, X_uv = 0 on E }."""
    n = A.shape[0]
    vecs = []
    for s in itertools.product(range(-k, k + 1), repeat=n):
        for x in s:
            if x != 0:
                if x > 0:
                    vecs.append(s)
                break
    S = np.array(vecs, dtype=float)
    if k > 1:
        prim = []
        for row in S:
            g = 0
            for v in row.astype(int):
                g = math.gcd(g, abs(v))
            if g == 1:
                prim.append(row)
        S = np.array(prim, dtype=float)
    K = S.shape[0]
    norms2 = (S * S).sum(axis=1)
    edges = np.argwhere(np.triu(A, k=1) == 1)
    A_eq = np.zeros((1 + len(edges), K))
    b_eq = np.zeros(1 + len(edges))
    A_eq[0, :] = norms2
    b_eq[0] = 1.0
    for idx, (u, v) in enumerate(edges):
        A_eq[1 + idx, :] = S[:, u] * S[:, v]
    A_ub = b_ub = None
    if nonneg_entries:
        non_edges = np.argwhere(np.triu(1 - A - np.eye(n, dtype=np.int8), k=1) == 1)
        A_ub = np.zeros((len(non_edges), K))
        b_ub = np.zeros(len(non_edges))
        for idx, (u, v) in enumerate(non_edges):
            A_ub[idx, :] = -(S[:, u] * S[:, v])
    res = linprog(-(S.sum(axis=1) ** 2), A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
    assert res.success, res.message
    val = float(-res.fun)
    frac = Fraction(val).limit_denominator(10000)
    nz = np.flatnonzero(res.x > 1e-10)
    X = sum(res.x[i] * np.outer(S[i], S[i]) for i in nz)
    return {
        "value": val,
        "exact_fraction": f"{frac.numerator}/{frac.denominator}",
        "frac_err": abs(val - float(frac)),
        "num_atoms": K,
        "num_active_atoms": int(len(nz)),
        "min_X_entry": float(X.min()),
        "max_edge_violation": float(np.max(np.abs(X[edges[:, 0], edges[:, 1]]))) if len(edges) else 0.0,
    }


def verify_analytic_odd_cycle_bell_witness(k: int) -> dict:
    """Verify exact cyclic witness on C_{2k+1} achieving (4k^2 - 2k - 1) / (4k - 3)."""
    n = 2 * k + 1
    A = cs.build_cycle(n)
    pat = np.array([1 if i % 2 == 0 else -1 for i in range(2 * k - 1)] + [0, 0], dtype=float)
    shifts = [np.roll(pat, r) for r in range(n)]
    # Exact weights: a = 1 / (4k - 3), b = (2k - 2) / (n * (4k - 3))
    a = 1.0 / (4 * k - 3)
    b = (2 * k - 2) / (n * (4 * k - 3))
    X = (a / n) * sum(np.outer(s, s) for s in shifts) + b * np.ones((n, n))
    edges = np.argwhere(np.triu(A, k=1) == 1)
    exact_val = (4 * k * k - 2 * k - 1) / (4 * k - 3)
    return {
        "graph": f"C_{n}",
        "k": k,
        "value": float(X.sum()),
        "exact_formula": f"{4 * k * k - 2 * k - 1}/{4 * k - 3}",
        "formula_err": abs(float(X.sum()) - exact_val),
        "trace_err": abs(float(np.trace(X)) - 1.0),
        "max_edge_err": float(np.max(np.abs(X[edges[:, 0], edges[:, 1]]))),
        "min_X_entry": float(X.min()),
        "vartheta": n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n)),
    }


def symcut_norm_lp(A: np.ndarray) -> tuple[float, np.ndarray]:
    """Exact phi_symcut(G) = (1/n) min max_{s in {+-1}^n} s^T M s s.t. M_uv = 1 (u not~ v), M sym."""
    n = A.shape[0]
    S = np.array([s for s in itertools.product((-1.0, 1.0), repeat=n) if s[0] > 0])
    edges = np.argwhere(np.triu(A, k=1) == 1)
    m = len(edges)
    if m == 0:
        return float(n), np.ones((n, n))
    # LP vars: [t, y_0, ..., y_{m-1}], minimize t / n
    c = np.zeros(1 + m)
    c[0] = 1.0 / n
    A_ub = np.zeros((S.shape[0], 1 + m))
    A_ub[:, 0] = -1.0
    A_ub[:, 1:] = 2.0 * S[:, edges[:, 0]] * S[:, edges[:, 1]]
    b_ub = -(S.sum(axis=1) ** 2)
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=[(None, None)] * (1 + m), method="highs")
    assert res.success, res.message
    M = np.ones((n, n))
    for idx, (u, v) in enumerate(edges):
        M[u, v] = M[v, u] = 1.0 + float(res.x[1 + idx])
    return float(res.fun), M


def symcut_submultiplicativity_refutations(M5: np.ndarray) -> dict:
    """Explicit counterexamples showing max_{s in {+-1}^n} s^T M s fails tensor submultiplicativity."""
    H2 = np.array([[1.0, 1.0], [1.0, -1.0]])
    H4 = np.kron(H2, H2)

    def exact_symcut(M: np.ndarray) -> float:
        n = M.shape[0]
        S = np.array([s for s in itertools.product((-1.0, 1.0), repeat=n) if s[0] > 0])
        return float(np.max(np.einsum("ki,ij,kj->k", S, M, S)))

    h2_val = exact_symcut(H2)
    h4_val = exact_symcut(H4)
    q5 = exact_symcut(M5)
    M25 = np.kron(M5, M5)
    rng = np.random.default_rng(7)
    best_q25 = 0.0
    best_s: list[int] = []
    for _ in range(250):
        s = rng.choice([-1.0, 1.0], size=25)
        while True:
            g = M25 @ s
            delta = -4.0 * s * (g - np.diag(M25) * s)
            idx = int(np.argmax(delta))
            if delta[idx] > 1e-12:
                s[idx] = -s[idx]
            else:
                break
        val = float(s @ (M25 @ s))
        if val > best_q25:
            best_q25 = val
            best_s = [int(x) for x in s]
    return {
        "hadamard": {
            "symcut_H2": h2_val,
            "symcut_H2_sq": h2_val * h2_val,
            "symcut_H4": h4_val,
            "violates": bool(h4_val > h2_val * h2_val + 1e-9),
        },
        "M5_opt_tensor_M5_opt": {
            "q5": q5,
            "q5_div_5": q5 / 5.0,
            "q5_sq": q5 * q5,
            "q5_sq_div_25": (q5 * q5) / 25.0,
            "witness_q25": best_q25,
            "witness_q25_div_25": best_q25 / 25.0,
            "witness_sign_vec": best_s,
            "violates": bool(best_q25 > q5 * q5 + 1e-9),
        },
    }


def main() -> None:
    t0 = time.monotonic()
    A5 = cs.build_cycle(5)
    A7 = cs.build_cycle(7)
    A7c = cs.build_complement(A7)
    base_graphs = {
        "Kbar_2": np.zeros((2, 2), dtype=np.int8),
        "Kbar_3": np.zeros((3, 3), dtype=np.int8),
        "Kbar_4": np.zeros((4, 4), dtype=np.int8),
        "C5": A5,
        "C7": A7,
        "Cbar7": A7c,
    }

    # 1. Hierarchy table
    hierarchy = {}
    for name, A in base_graphs.items():
        v_cl = exact_alpha_small(A)
        v_th, _ = lovasz_primal(A)
        v_th_p, _ = lovasz_primal(A, nonnegative=True)
        v_th_plus, _ = lovasz_primal(A, szegedy=True)
        v_ns = fractional_packing_lp(A)
        hierarchy[name] = {
            "alpha_classical": v_cl,
            "vartheta_prime_Schrijver": v_th_p,
            "vartheta_Lovasz_DSW": v_th,
            "vartheta_plus_Szegedy": v_th_plus,
            "alpha_NS_CLMW_frac_packing": v_ns,
            "gap_EA_minus_cl": v_th - v_cl,
            "gap_NS_minus_EA": v_ns - v_th,
        }

    # 2. Separable / PPT cut check on strong products
    sep_ppt_cuts = {
        "C5_sq": separable_product_certificate(A5, A5),
        "C7_sq": separable_product_certificate(A7, A7),
        "C7_x_Cbar7": separable_product_certificate(A7, A7c),
    }

    # 3. Bell-local ternary cone LOC_n^(0) (and nonnegative + k=2 C5 check)
    bell_raw = {name: bell_local_cone_lp(A, k=1, nonneg_entries=False) for name, A in base_graphs.items()}
    bell_nn = {name: bell_local_cone_lp(base_graphs[name], k=1, nonneg_entries=True) for name in ("C5", "C7", "Cbar7")}
    bell_k2_c5 = bell_local_cone_lp(A5, k=2, nonneg_entries=False)
    bell_vals: dict[str, float | None] = {name: d["value"] for name, d in bell_raw.items()}
    # Certified lower bounds from exact independent sets 1_I in {0,1}^n subset {-1,0,1}^n
    bell_vals["C5_sq"] = 5.0  # alpha(C5^2) = 5 = vartheta(C5^2)
    bell_vals["C7_sq"] = 10.0  # alpha(C7^2) = 10 <= phi_Bell(C7^2)
    bell_vals["C7_x_Cbar7"] = 7.0  # diagonal IS of size 7 <= phi_Bell(C7 x Cbar7) <= vartheta = 7

    # 4. Symmetric Bell-cut quadratic norm (unconstrained LP + PSD variant proof)
    symcut_raw = {}
    M5_opt = None
    for name, A in base_graphs.items():
        val, M = symcut_norm_lp(A)
        symcut_raw[name] = {
            "value": val,
            "min_eig_M": float(np.linalg.eigvalsh(M).min()),
            "M_first_row": [round(float(x), 6) for x in M[0]],
        }
        if name == "C5":
            M5_opt = M
    assert M5_opt is not None
    symcut_vals: dict[str, float | None] = {name: d["value"] for name, d in symcut_raw.items()}
    symcut_vals["C5_sq"] = None
    symcut_vals["C7_sq"] = None
    symcut_vals["C7_x_Cbar7"] = None

    symcut_psd_vals: dict[str, float | None] = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": 5.0,
        "C7": 7.0,
        "Cbar7": 7.0,
        "C5_sq": 25.0,
        "C7_sq": 49.0,
        "C7_x_Cbar7": 49.0,
    }

    # 5. Species 2 gate scorecards
    ns_vals: dict[str, float | None] = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": 2.5,
        "C7": 3.5,
        "Cbar7": 7.0 / 3.0,
        "C5_sq": 6.25,
        "C7_sq": 12.25,
        "C7_x_Cbar7": 49.0 / 6.0,
    }
    vartheta_vals: dict[str, float | None] = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": hierarchy["C5"]["vartheta_Lovasz_DSW"],
        "C7": hierarchy["C7"]["vartheta_Lovasz_DSW"],
        "Cbar7": hierarchy["Cbar7"]["vartheta_Lovasz_DSW"],
        "C5_sq": sep_ppt_cuts["C5_sq"]["certified_separable_obj"],
        "C7_sq": sep_ppt_cuts["C7_sq"]["certified_separable_obj"],
        "C7_x_Cbar7": sep_ppt_cuts["C7_x_Cbar7"]["certified_separable_obj"],
    }

    output = {
        "agent": "p1_qi_w1",
        "pod": "pod1_transplant",
        "subteam": "quantum_information",
        "constants": {
            "sqrt5": SQRT5,
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_C7_COMP,
            "Theta_C7_lower_Lean": THETA_C7_LOWER_LEAN,
            "vartheta_C7_times_Cbar7": VARTHETA_C7 * VARTHETA_C7_COMP,
            "alpha_NS_C7_times_Cbar7": 3.5 * (7.0 / 3.0),
        },
        "hierarchy": hierarchy,
        "separable_ppt_product_cuts": sep_ppt_cuts,
        "coherence_and_negativity": coherence_and_negativity_diagnostics(
            {"C5": A5, "C7": A7, "Cbar7": A7c}
        ),
        "complement_projector_entanglement": complement_projector_entanglement_audit(),
        "bell_local_ternary_cone": {
            "per_graph": bell_raw,
            "nonnegative_intersection_per_graph": bell_nn,
            "k2_alphabet_C5": bell_k2_c5,
            "analytic_odd_cycle_witnesses": [
                verify_analytic_odd_cycle_bell_witness(k) for k in (2, 3, 4)
            ],
            "product_lower_bounds_note": (
                "Because LOC^(0) is primal tensor-closed and contains 1_I 1_I^T, "
                "phi_LOC(C5^2) = 5 > (11/5)^2 = 4.84, phi_LOC(C7^2) >= 10, phi_LOC(C7 x Cbar7) = 7."
            ),
        },
        "symcut_norm": {
            "unconstrained_per_graph": symcut_raw,
            "submultiplicativity_refutations": symcut_submultiplicativity_refutations(M5_opt),
            "psd_variant_proof": (
                "For M >= 0 with M_uu = M_vv = M_uv = 1 on every non-edge uv, (e_u - e_v)^T M (e_u - e_v) = 0 "
                "forces M e_u = M e_v. Since G-bar is connected for C5, C7, Cbar7, M = J_n is uniquely feasible, "
                "so phi_symcut_PSD(G) = n identically."
            ),
        },
        "species2_gate_results": {
            "alpha_NS_frac_packing": evaluate_species2_gates(ns_vals),
            "vartheta_SEP_PPT_product": evaluate_species2_gates(vartheta_vals),
            "phi_LOC_ternary_Bell": evaluate_species2_gates(bell_vals),
            "phi_symcut_pm1": evaluate_species2_gates(symcut_vals),
            "phi_symcut_pm1_PSD": evaluate_species2_gates(symcut_psd_vals),
        },
        "runtime_seconds": round(time.monotonic() - t0, 4),
    }
    out_path = Path(__file__).resolve().with_name("output.json")
    out_path.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
