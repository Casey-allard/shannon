#!/usr/bin/env python3
"""p1_qi_lead — Independent synthesis verification & audit for quantum_information subteam.

Synthesizes p1_qi_w1, p1_qi_w2, and p1_qi_w3, independently verifies every key exact
and numerical claim, catches cross-worker discrepancies/bugs, maps all families to
Buckets 2, 3, 10, 28 (plus 1, 4, 15, 24), and checks all three Species 2 gates.

Run with:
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
from scipy.optimize import linprog, minimize

HERE = Path(__file__).resolve().parent
SUBTEAM_DIR = HERE.parent
REPO_ROOT = HERE
for _ in range(12):
    if (REPO_ROOT / "scripts" / "calibration_suite.py").is_file():
        break
    REPO_ROOT = REPO_ROOT.parent
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
THETA_C7_LOWER_LEAN = 3.258840066218353

SPECIES2_KEYS = (
    "Kbar_2",
    "Kbar_3",
    "Kbar_4",
    "C5",
    "C7",
    "Cbar7",
    "C5_sq",
    "C7_sq",
    "C7_x_Cbar7",
)

TEMPLATE_KEYS = {
    "agent",
    "pod",
    "subteam",
    "claim",
    "status",
    "is_candidate",
    "gate_passed",
    "scripts",
    "outputs",
    "files",
    "falsifier",
    "closed_bucket_check",
}

VALID_STATUSES = {
    "proved (Lean)",
    "proved (written proof)",
    "computer-assisted (exact arithmetic)",
    "numerical",
    "refuted",
    "conjecture",
    "killed",
}


def lovasz_primal(A: np.ndarray, nonneg: bool = False) -> tuple[float, np.ndarray]:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0)
    if nonneg:
        cons.append(X >= 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    assert prob.status == cp.OPTIMAL, f"CLARABEL status {prob.status}"
    return float(prob.value), np.asarray(X.value, dtype=float)


def optimal_umbrella(A: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
    n = A.shape[0]
    t = cp.Variable()
    Z = cp.Variable((n, n), symmetric=True)
    cons = [t * np.eye(n) + Z - np.ones((n, n)) >> 0]
    for i in range(n):
        cons.append(Z[i, i] == 0)
        for j in range(i + 1, n):
            if A[i, j] == 0:
                cons.append(Z[i, j] == 0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    assert prob.status == cp.OPTIMAL, f"CLARABEL status {prob.status}"
    t_val = float(t.value)
    M = 0.5 * ((t_val * np.eye(n) + Z.value - np.ones((n, n))) + (t_val * np.eye(n) + Z.value - np.ones((n, n))).T)
    ev, evec = np.linalg.eigh(M)
    keep = ev > 1e-8
    V = np.diag(np.sqrt(ev[keep])) @ evec[:, keep].T
    U = np.vstack([np.ones((1, n)) / math.sqrt(t_val), V / math.sqrt(t_val)])
    c = np.zeros(U.shape[0])
    c[0] = 1.0
    return t_val, U, c


def exact_umbrella_renyi(A: np.ndarray, mode: str, alpha: float) -> dict:
    """Exact Renyi radius for Lovasz umbrella via full PSD SDP (for Petz 0.5, Petz 2, Sand inf/BS)
    plus exact 1-parameter handle-vs-perp formula and diagonal-spectrum Nelder-Mead refinement."""
    t_val, U, c = optimal_umbrella(A)
    d, n = U.shape
    if (mode == "petz" and alpha == 2.0) or (mode == "sandwiched" and math.isinf(alpha)):
        sigma = cp.Variable((d, d), symmetric=True)
        lam = cp.Variable()
        cons = [sigma >> 0, cp.trace(sigma) == 1]
        for x in range(n):
            ux = U[:, x : x + 1]
            cons.append(cp.bmat([[cp.reshape(lam, (1, 1), order="C"), ux.T], [ux, sigma]]) >> 0)
        prob = cp.Problem(cp.Minimize(lam), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        assert prob.status == cp.OPTIMAL
        return {"exact": float(prob.value), "method": "full_PSD_SDP", "umbrella_dim": int(d)}

    if mode == "petz":
        s = alpha - 1.0
        exp_out = 1.0 / s
    else:
        s = (alpha - 1.0) / alpha
        exp_out = alpha / (alpha - 1.0)

    a = 1.0 / t_val
    b = 1.0 - a
    r = d - 1.0
    # Stationary point of a*p^{-s} + b*r^s*(1-p)^{-s}
    ratio = (a / (b * (r ** s))) ** (1.0 / (s + 1.0))
    p_exact = ratio / (1.0 + ratio)
    val_1param = float((a * (p_exact ** (-s)) + b * (r ** s) * ((1.0 - p_exact) ** (-s))) ** exp_out)

    # Full convex PSD SDP for Petz 0.5: max min_x u_x^T M u_x s.t. M >= 0, ||M||_F^2 <= 1 (M = sigma^{1/2}).
    exact_sdp_val = None
    if mode == "petz" and abs(alpha - 0.5) < 1e-12:
        M = cp.Variable((d, d), symmetric=True)
        lam = cp.Variable()
        cons = [M >> 0, cp.sum_squares(M) <= 1.0]
        for x in range(n):
            ux = U[:, x]
            cons.append(cp.quad_form(ux, M) >= lam)
        prob = cp.Problem(cp.Maximize(lam), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        assert prob.status == cp.OPTIMAL
        exact_sdp_val = float(prob.value) ** (-2.0)

    # Check eigenvalues of (I - cc^T) (U U^T / n) (I - cc^T) (isotropy diagnostic)
    perp_gram = (U[1:, :] @ U[1:, :].T) / n
    perp_eigs = [float(x) for x in np.linalg.eigvalsh(perp_gram)]

    # Nelder-Mead on diagonal spectrum in U's eigenbasis (best over several starts)
    def eval_diag(logits: np.ndarray) -> float:
        w = np.exp(logits - np.max(logits))
        w /= np.sum(w)
        vals_x = (U * U).T @ (w ** (-s))
        return float(np.max(vals_x) ** exp_out) if s > 0 else float(np.min(vals_x) ** exp_out)

    nm_best = val_1param
    rng = np.random.default_rng(0)
    inits = [np.zeros(d), np.array([math.log(max(p_exact, 1e-6))] + [math.log(max((1.0 - p_exact) / r, 1e-6))] * (d - 1))]
    inits.extend(rng.normal(size=d) for _ in range(5))
    for init in inits:
        res = minimize(eval_diag, init, method="Nelder-Mead", options={"maxiter": 2000, "xatol": 1e-10, "fatol": 1e-10})
        nm_best = min(nm_best, float(res.fun))

    if exact_sdp_val is not None:
        return {
            "exact": exact_sdp_val,
            "method": "full_PSD_SDP",
            "umbrella_dim": int(d),
            "handle_1param_formula": val_1param,
            "diag_nm_best": float(nm_best),
            "perp_gram_eigs": perp_eigs,
        }
    return {
        "exact": float(min(val_1param, nm_best)),
        "method": "1param_and_diag_nm",
        "umbrella_dim": int(d),
        "handle_1param_formula": val_1param,
        "diag_nm_best": float(nm_best),
        "perp_gram_eigs": perp_eigs,
    }


def eval_true_dd_star_dual(A: np.ndarray) -> float:
    """TRUE DD* dual LP: min max_i B_{ii} s.t. B in Z(G), diag(B-J)>=0,
    and (B_{ii}-1) + (B_{jj}-1) +/- 2(B_{ij}-1) >= 0 for ALL i < j (edges AND non-edges!)."""
    n = A.shape[0]
    B = cp.Variable((n, n), symmetric=True)
    lam = cp.Variable()
    cons = [cp.diag(B) <= lam, cp.diag(B) >= 1.0]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) > 0:
        cons.append(B[edges[:, 0], edges[:, 1]] == 0)
    ii, jj = np.triu_indices(n, k=1)
    cons.append((B[ii, ii] - 1.0) + (B[jj, jj] - 1.0) + 2.0 * (B[ii, jj] - 1.0) >= 0)
    cons.append((B[ii, ii] - 1.0) + (B[jj, jj] - 1.0) - 2.0 * (B[ii, jj] - 1.0) >= 0)
    prob = cp.Problem(cp.Minimize(lam), cons)
    prob.solve(solver=cp.HIGHS)
    assert prob.status == cp.OPTIMAL
    return float(prob.value)


def eval_2x2_psd_exact(A: np.ndarray) -> tuple[float, float]:
    """Exact max <J, X> s.t. X in Z(G), Tr(X)=1, X_ii >= 0, X_ii X_jj >= X_ij^2.
    Returns (sdp_value, explicit_uniform_witness_value)."""
    n = A.shape[0]
    p = cp.Variable(n, nonneg=True)
    non_edges = np.argwhere(np.triu(1 - A - np.eye(n, dtype=np.int8), k=1) == 1)
    cons = [cp.sum(p) == 1]
    if len(non_edges) == 0:
        return 1.0, 1.0
    z = cp.Variable(len(non_edges), nonneg=True)
    for idx, (i, j) in enumerate(non_edges):
        cons.append(cp.geo_mean(cp.hstack([p[i], p[j]])) >= z[idx])
    prob = cp.Problem(cp.Maximize(1.0 + 2.0 * cp.sum(z)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert prob.status == cp.OPTIMAL
    X_unif = (np.eye(n) + (1.0 - A - np.eye(n))) / n
    # Verify X_unif in FW_2*
    for i in range(n):
        for j in range(i + 1, n):
            assert X_unif[i, i] * X_unif[j, j] - X_unif[i, j] ** 2 >= -1e-15
    return float(prob.value), float(np.sum(X_unif))


def check_worker_submissions() -> dict:
    report = {}
    for wid in ("p1_qi_w1", "p1_qi_w2", "p1_qi_w3"):
        wdir = SUBTEAM_DIR / wid
        sub_path = wdir / "submission.json"
        out_path = wdir / "output.json"
        scr_path = wdir / "script.py"
        rdm_path = wdir / "README.md"
        sub = json.loads(sub_path.read_text(encoding="utf-8"))
        out = json.loads(out_path.read_text(encoding="utf-8"))
        missing_keys = sorted(TEMPLATE_KEYS - set(sub.keys()))
        extra_keys = sorted(set(sub.keys()) - TEMPLATE_KEYS)
        report[wid] = {
            "files_present": {
                "submission.json": sub_path.is_file(),
                "script.py": scr_path.is_file(),
                "output.json": out_path.is_file(),
                "README.md": rdm_path.is_file(),
            },
            "template_missing_keys": missing_keys,
            "template_extra_keys": extra_keys,
            "status": sub.get("status"),
            "status_valid": sub.get("status") in VALID_STATUSES,
            "is_candidate": sub.get("is_candidate"),
            "gate_passed": sub.get("gate_passed"),
            "closest_buckets": sub.get("closed_bucket_check", {}).get("closest_buckets"),
            "output_json_bytes": out_path.stat().st_size,
            "output_has_results": isinstance(out, dict) and len(out) > 0,
        }
    return report


def verify_exact_odd_cycle_loc_and_cbar7() -> dict:
    # Exact Fraction verification of (4k^2-2k-1)/(4k-3) for C5, C7, C9
    exact_checks = {}
    for k in (2, 3, 4):
        n = 2 * k + 1
        A = cs.build_cycle(n)
        pat = [Fraction(1 if i % 2 == 0 else -1) for i in range(2 * k - 1)] + [Fraction(0), Fraction(0)]
        a = Fraction(1, 4 * k - 3)
        b = Fraction(2 * k - 2, n * (4 * k - 3))
        X = [[b for _ in range(n)] for _ in range(n)]
        for r in range(n):
            sr = pat[-r:] + pat[:-r]
            for i in range(n):
                for j in range(n):
                    X[i][j] += (a / n) * sr[i] * sr[j]
        tr = sum(X[i][i] for i in range(n))
        total = sum(X[i][j] for i in range(n) for j in range(n))
        max_edge = max(abs(X[i][j]) for i in range(n) for j in range(n) if A[i, j] == 1)
        min_ent = min(X[i][j] for i in range(n) for j in range(n))
        expected = Fraction(4 * k * k - 2 * k - 1, 4 * k - 3)
        assert tr == 1 and max_edge == 0 and min_ent >= 0 and total == expected
        exact_checks[f"C{n}"] = {
            "fraction": f"{total.numerator}/{total.denominator}",
            "float": float(total),
            "trace_exact_1": True,
            "edge_exact_0": True,
            "entrywise_nonneg": True,
        }

    # Verify exact Cbar7 LP value 61/29 in LOC^(0)
    def loc_lp(A: np.ndarray, k_alpha: int = 1) -> tuple[float, str, float]:
        n = A.shape[0]
        vecs = []
        for s in itertools.product(range(-k_alpha, k_alpha + 1), repeat=n):
            for x in s:
                if x != 0:
                    if x > 0:
                        vecs.append(s)
                    break
        if k_alpha > 1:
            vecs = [s for s in vecs if math.gcd(*[abs(v) for v in s]) == 1]
        S = np.array(vecs, dtype=float)
        K = S.shape[0]
        edges = np.argwhere(np.triu(A, k=1) == 1)
        A_eq = np.zeros((1 + len(edges), K))
        b_eq = np.zeros(1 + len(edges))
        A_eq[0, :] = (S * S).sum(axis=1)
        b_eq[0] = 1.0
        for idx, (u, v) in enumerate(edges):
            A_eq[1 + idx, :] = S[:, u] * S[:, v]
        res = linprog(-(S.sum(axis=1) ** 2), A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
        assert res.success
        val = float(-res.fun)
        fr = Fraction(val).limit_denominator(1000)
        return val, f"{fr.numerator}/{fr.denominator}", abs(val - float(fr))

    A5 = cs.build_cycle(5)
    A7c = cs.build_complement(cs.build_cycle(7))
    cb7_val, cb7_fr, cb7_err = loc_lp(A7c, 1)
    c5k2_val, c5k2_fr, c5k2_err = loc_lp(A5, 2)
    return {
        "exact_odd_cycle_witnesses": exact_checks,
        "Cbar7_LOC0_lp": {"value": cb7_val, "fraction": cb7_fr, "err": cb7_err},
        "C5_LOC_k2_lp": {"value": c5k2_val, "fraction": c5k2_fr, "err": c5k2_err},
    }


def verify_symcut_witnesses() -> dict:
    # Hadamard H2 vs H4
    H2 = np.array([[1.0, 1.0], [1.0, -1.0]])
    H4 = np.kron(H2, H2)
    s2 = np.array(list(itertools.product((-1.0, 1.0), repeat=2)))
    s4 = np.array(list(itertools.product((-1.0, 1.0), repeat=4)))
    q_h2 = float(np.max(np.einsum("ki,ij,kj->k", s2, H2, s2)))
    q_h4 = float(np.max(np.einsum("ki,ij,kj->k", s4, H4, s4)))
    # w1's M5_opt tensor M5_opt witness
    w1_out = json.loads((SUBTEAM_DIR / "p1_qi_w1" / "output.json").read_text(encoding="utf-8"))
    row = w1_out["symcut_norm"]["unconstrained_per_graph"]["C5"]["M_first_row"]
    M5 = np.array([[row[(j - i) % 5] for j in range(5)] for i in range(5)], dtype=float)
    s5 = np.array(list(itertools.product((-1.0, 1.0), repeat=5)))
    q5 = float(np.max(np.einsum("ki,ij,kj->k", s5, M5, s5)))
    sw = np.array(w1_out["symcut_norm"]["submultiplicativity_refutations"]["M5_opt_tensor_M5_opt"]["witness_sign_vec"], dtype=float)
    M25 = np.kron(M5, M5)
    q25 = float(sw @ (M25 @ sw))
    assert q_h2 == 2.0 and q_h4 == 8.0 and abs(q5 - 10.0) < 1e-12 and abs(q25 - 130.0) < 1e-12
    return {
        "H2_symcut": q_h2,
        "H4_symcut": q_h4,
        "H4_gt_H2_sq": q_h4 > q_h2 * q_h2,
        "M5_q5": q5,
        "M5_q5_sq": q5 * q5,
        "M25_witness_q25": q25,
        "M25_gt_q5_sq": q25 > q5 * q5,
    }


def verify_max_rains_dual_certificate(graphs: dict[str, np.ndarray]) -> dict:
    """Independently verify exact dual witness W = |Phi_+><Phi_+| for Max-Rains on rho_{X_th}."""
    out = {}
    for name in ("C5", "C7", "Cbar7"):
        A = graphs[name]
        n = A.shape[0]
        v_th, X_th = lovasz_primal(A)
        rho = np.zeros((n * n, n * n), dtype=float)
        phi = np.zeros(n * n, dtype=float)
        for i in range(n):
            phi[i * n + i] = 1.0
            for j in range(n):
                rho[i * n + i, j * n + j] = X_th[i, j]
        W = np.outer(phi, phi)
        W_pt = W.reshape(n, n, n, n).transpose(0, 3, 2, 1).reshape(n * n, n * n)
        w_min_eig = float(np.linalg.eigvalsh(W).min())
        w_pt_norm = float(np.max(np.abs(np.linalg.eigvalsh(W_pt))))
        dual_val = float(np.trace(W @ rho))
        # Upper bound via tau = rho (since X_th >= 0)
        rho_pt = rho.reshape(n, n, n, n).transpose(0, 3, 2, 1).reshape(n * n, n * n)
        primal_val = float(np.sum(np.abs(np.linalg.eigvalsh(rho_pt))))
        assert w_min_eig >= -1e-12 and abs(w_pt_norm - 1.0) < 1e-12
        assert abs(dual_val - v_th) < 1e-8 and abs(primal_val - v_th) < 1e-8
        out[name] = {
            "vartheta": v_th,
            "min_X_entry": float(X_th.min()),
            "W_min_eig": w_min_eig,
            "W_PT_op_norm": w_pt_norm,
            "dual_lb_Tr_W_rho": dual_val,
            "primal_ub_tau_eq_rho": primal_val,
            "duality_gap": abs(primal_val - dual_val),
        }
    return out


def verify_stab_nodft_exact_identity(graphs: dict[str, np.ndarray]) -> dict:
    """Verify 1 + R_g^{STAB_p \\ DFT_p}(X_th) = vartheta(G) on C5, C7, Cbar7 (dual Y = J_p, primal uniform)."""
    out = {}
    for p, name in ((5, "C5"), (7, "C7"), (7, "Cbar7")):
        v_th, X_th = lovasz_primal(graphs[name])
        omega = np.exp(2j * np.pi / p)
        xs = np.arange(p)
        S_nodft = []
        for j in range(p):
            v = np.zeros(p, dtype=np.complex128)
            v[j] = 1.0
            S_nodft.append(np.outer(v, v.conj()))
        for a in range(1, p):
            for b in range(p):
                v = (omega ** ((a * xs * xs + b * xs) % p)) / math.sqrt(p)
                S_nodft.append(np.outer(v, v.conj()))
        assert len(S_nodft) == p * p
        avg = sum(S_nodft) / (p * p)
        assert np.allclose(avg, np.eye(p) / p, atol=1e-12)
        Y = np.ones((p, p), dtype=np.complex128)
        max_YS = max(float(np.real(np.trace(Y @ S))) for S in S_nodft)
        assert abs(max_YS - 1.0) < 1e-12
        lam_max = float(np.max(np.linalg.eigvalsh(X_th)))
        primal_ub = p * lam_max
        dual_lb = float(np.real(np.trace(Y @ X_th)))
        assert abs(primal_ub - v_th) < 1e-8 and abs(dual_lb - v_th) < 1e-8
        out[name] = {
            "num_states_noDFT": len(S_nodft),
            "vartheta": v_th,
            "p_times_lambda_max_Xth": primal_ub,
            "Tr_J_Xth": dual_lb,
            "max_Tr_J_S": max_YS,
            "gap": abs(primal_ub - dual_lb),
        }
    return out


def verify_k10_plus_kbar2_and_ln2(graphs: dict[str, np.ndarray]) -> dict:
    # K_10 disjoint union Kbar_2 counterexample to ||I+A||_1 / ||I+A||_inf >= alpha(G)
    A_ce = np.zeros((12, 12), dtype=float)
    A_ce[:10, :10] = np.ones((10, 10)) - np.eye(10)
    ev = np.linalg.eigvalsh(np.eye(12) + A_ce)
    ratio = float(np.sum(np.abs(ev)) / np.max(np.abs(ev)))
    assert abs(ratio - 1.2) < 1e-12

    # 2-copy bijection log-negativity on C5^2 (size 5) and C7^2 (size 7)
    c5_bij = [(t, (2 * t) % 5) for t in range(5)]
    c7_bij = [(t, (2 * t) % 7) for t in range(7)]
    ok5, _ = cs.verify_independent_set(graphs["C5_sq"], [a * 5 + b for a, b in c5_bij])
    ok7, _ = cs.verify_independent_set(graphs["C7_sq"], [a * 7 + b for a, b in c7_bij])
    assert ok5 and ok7

    # Exact C7^2 10-set verification (shared by w1 and w3)
    I10 = [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
    ok10, conf10 = cs.verify_independent_set(graphs["C7_sq"], [a * 7 + b for a, b in I10])
    assert ok10 and conf10 == 0

    return {
        "K10_plus_Kbar2": {"alpha": 2, "ratio": ratio, "exact": "12/10 = 6/5"},
        "LN2_C5_bijection_verified": ok5,
        "LN2_C7_bijection_verified": ok7,
        "C7_sq_I10_verified": ok10,
    }


def main() -> None:
    t0 = time.monotonic()
    C5 = cs.build_cycle(5)
    C7 = cs.build_cycle(7)
    Cb7 = cs.build_complement(C7)
    graphs = {
        "Kbar_2": np.zeros((2, 2), dtype=np.int8),
        "Kbar_3": np.zeros((3, 3), dtype=np.int8),
        "Kbar_4": np.zeros((4, 4), dtype=np.int8),
        "C5": C5,
        "C7": C7,
        "Cbar7": Cb7,
        "C5_sq": cs.strong_product(C5, C5),
        "C7_sq": cs.strong_product(C7, C7),
        "C7_x_Cbar7": cs.strong_product(C7, Cb7),
    }

    # 1. Worker submission schema audit
    worker_audit = check_worker_submissions()

    # 2. Catch 1: Recompute p1_qi_w2 PSD Petz_0.5, Sand_1.5, and BS_all/Petz_2/Sand_inf
    #    and verify Petz_0.5(G) == 1 / Tr(X*(Gbar)^2) (Bucket 26 / w3 inv_purity_Xth link)
    w2_out = json.loads((SUBTEAM_DIR / "p1_qi_w2" / "output.json").read_text(encoding="utf-8"))
    renyi_audit = {}
    for gname in ("C5", "C7", "Cbar7"):
        p05 = exact_umbrella_renyi(graphs[gname], "petz", 0.5)
        s15 = exact_umbrella_renyi(graphs[gname], "sandwiched", 1.5)
        bs2 = exact_umbrella_renyi(graphs[gname], "sandwiched", float("inf"))
        _, X_comp = lovasz_primal(cs.build_complement(graphs[gname]))
        inv_pur_comp = 1.0 / float(np.sum(X_comp * X_comp))
        assert abs(p05["exact"] - inv_pur_comp) < 1e-6, (gname, p05["exact"], inv_pur_comp)
        renyi_audit[gname] = {
            "petz_0.5": {
                **p05,
                "inv_purity_Xth_complement": inv_pur_comp,
                "diff_vs_inv_purity_comp": abs(p05["exact"] - inv_pur_comp),
                "w2_output_json": w2_out["family0_psd_baseline_bucket3"]["petz_0.5"]["values"][gname],
                "diff_vs_w2_json": abs(p05["exact"] - w2_out["family0_psd_baseline_bucket3"]["petz_0.5"]["values"][gname]),
            },
            "sand_1.5": {
                **s15,
                "w2_output_json": w2_out["family0_psd_baseline_bucket3"]["sand_1.5"]["values"][gname],
                "diff_vs_w2_json": abs(s15["exact"] - w2_out["family0_psd_baseline_bucket3"]["sand_1.5"]["values"][gname]),
            },
            "bs_all_petz2_sandinf": {
                **bs2,
                "w2_output_json": w2_out["family0_psd_baseline_bucket3"]["bs_all"]["values"][gname],
                "diff_vs_w2_json": abs(bs2["exact"] - w2_out["family0_psd_baseline_bucket3"]["bs_all"]["values"][gname]),
            },
        }

    # 3. Catch 2: Resolve FW2*_GlobalLovasz (w2) vs two_by_two_PSD_SOCP (w3) discrepancy
    w3_out = json.loads((SUBTEAM_DIR / "p1_qi_w3" / "output.json").read_text(encoding="utf-8"))
    fw2_discrepancy = {}
    for gname in ("C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7"):
        sdp_val, unif_val = eval_2x2_psd_exact(graphs[gname])
        fw2_discrepancy[gname] = {
            "independent_sdp": sdp_val,
            "uniform_FW2star_witness": unif_val,
            "w2_reported": w2_out["family4_fw2_star_global_lovasz"]["values"][gname],
            "w3_reported": w3_out["family4_theta_free_asymmetric_robustness"]["two_by_two_PSD_SOCP"]["values"][gname],
            "w2_matches_exact": abs(w2_out["family4_fw2_star_global_lovasz"]["values"][gname] - sdp_val) < 1e-4,
            "w3_matches_exact": abs(w3_out["family4_theta_free_asymmetric_robustness"]["two_by_two_PSD_SOCP"]["values"][gname] - sdp_val) < 1e-4,
        }

    # 4. Catch 3: True DD* dual LP (with edge constraints included!)
    dd_star_audit = {}
    for gname in SPECIES2_KEYS:
        true_val = eval_true_dd_star_dual(graphs[gname])
        w3_val = w3_out["family4_theta_free_asymmetric_robustness"]["DD_star_dual_LP"]["values"][gname]
        dd_star_audit[gname] = {
            "true_DD_star_dual": true_val,
            "w3_nonedge_only_reported": w3_val,
            "diff": abs(true_val - w3_val),
        }

    # 5. Catch 4: Exact dual witness proof for Max-Rains on rho_{X_th} (closes C7, Cbar7)
    rains_audit = verify_max_rains_dual_certificate(graphs)

    # 6. Exact checks for STAB_p \ DFT_p, LOC^(0), symcut, K10+Kbar2, LN2, I10
    stab_nodft_audit = verify_stab_nodft_exact_identity(graphs)
    loc_audit = verify_exact_odd_cycle_loc_and_cbar7()
    symcut_audit = verify_symcut_witnesses()
    k10_ln2_audit = verify_k10_plus_kbar2_and_ln2(graphs)

    # 7. Ground-truth calibration check on G27 and C5^4 nonlinear keyed-flat
    _, G27 = cs.build_g27()
    v_g27 = cs.lovasz_vartheta_sdp(G27)
    c54 = cs.c5_nonlinear_keyed_flat_4d()
    c54_ok = len(c54) == 25 and cs.verify_independent_set(cs.strong_power(C5, 4), [
        ((p[0] * 5 + p[1]) * 5 + p[2]) * 5 + p[3] for p in c54
    ])[0]

    # 8. Duplication & Obstruction Matrix across Buckets 2, 3, 10, 28 (plus 1, 4, 15, 24)
    bucket_matrix = {
        "Bucket_1_nonnegative_packing": [
            "w1: alpha_NS(G) = CLMW = bar{chi}_f(G) (C7=3.5, C7*Cbar7=49/6)",
            "w2: Diag_DNN & sigma=I/n collapse identically to bar{chi}_f(G) (C7=3.5)",
        ],
        "Bucket_2_GL_Haemers_EA_Op": [
            "w1: separates classical-only constructions from entanglement-assisted O_p(G) / DSW vartheta(G)",
            "w3: verified Haemers G27 control (rank 7 < 9 = vartheta); confirms zero rank/field/minrk functionals used",
        ],
        "Bucket_3_Hilbert_PSD_Renyi": [
            "w1: vartheta_SEP/PPT(G x H) = vartheta(G)*vartheta(H) (X_G* (x) X_H* separable & PPT)",
            "w1: phi_symcut_PSD(G) = n identically on connected G-bar",
            "w2: Petz_0 = Sand_0.5 = vartheta; Petz_0.5, Sand_1.5, Petz_2 = Sand_inf = BS_all >= vartheta",
            "w3: STAB_p & Wigner-pos collapse to vartheta (X_th circulant => diagonal in DFT basis); exact 1 + R_g^{STAB\\DFT}(X_th) = vartheta",
        ],
        "Bucket_4_and_15_Banach_asymmetric_operator_norms": [
            "w1: phi_symcut (pm1 cut norm) genuinely breaks PSD, fails Gate 2 (C5=2, C7=3), soundness, duality, and tensor submultiplicativity (H4=8>4, M5xM5 q25=130>100)",
        ],
        "Bucket_10_non_self_dual_cones_vartheta_prime": [
            "w1 & w3 (duplicate convergence): MC-state PT trace norm ||rho_X^{TB}||_1 = ||X||_l1 = vartheta'(G) = vartheta(G) on C5, C7, Cbar7",
            "w3 + lead proof: Max-Rains exp(R_max(rho_{X_th})) = vartheta(G) exactly (dual witness W = |Phi_+><Phi_+|, W^{TB} = SWAP)",
            "w1: LOC^(0) = cone{ss^T : s in {-1,0,1}^n} gives C5=11/5, C7=29/9, Cbar7=61/29, C9=55/13 (supermultiplicative: C5^2=5>4.84, C7*Cbar7=7>61/9)",
            "w2: Diag_PSD (C5=2.1425, C7=3.2234, Cbar7=2.0587), Diag_DNN* & Parrilo K^(1) (=alpha=2,3,2), FW2*_Sand_1/2 & FW2*_BS_2 (Kbar_2=1<2), L_{d,p} (Kbar_2<2)",
            "w2 & w3 (duplicate, w2 product bug caught): FW2*_GlobalLovasz == two_by_two_PSD_SOCP (C5=3, C7=5, Cbar7=3, C5_sq=17, C7_sq=41, C7*Cbar7=35)",
            "w3 (lead caught missing edge constraints in DD*): DD_primal <= 2, DD_dual = 1+Delta(G) (Kbar_m=1), true DD_star_dual = 1 on Kbar_m and 2 whenever E != empty",
        ],
        "Bucket_24_cone_Bessel": [
            "w2: non-self-dual L_{d,p}/L_{d,q} cone D_max fails Kbar_2 validity (1.6300, 1.7071, 1.7937 < 2; embedding u_x in R^d rather than rank-1 projectors gives 1+1/sqrt(2)=1.7071 even at p=2)",
        ],
        "Bucket_26_UOR_degree4_frame": [
            "w2 & w3 (lead-discovered cross-bucket identity): PSD Petz_0.5(G) on Lovasz umbrella gives exact convex SDP optima C5=2.834576, C7=4.331798, Cbar7=2.754867, verified equal to 1/Tr(X*(Gbar)^2) = w3 inv_purity_Xth(Gbar) and matching Bucket 26 F_all = 7/lambda_max(G^{o2}) = 4.3318",
        ],
        "Bucket_28_catalytic_Haemers_UPB_tropical_LeeYang": [
            "w1: confirms Pentagon UPB bound entanglement on C5^2 (I-P_I5)/4 (rank 4, PPT, CCNR=1.097537>1); C7^2 (I-P_I10)/15 is PPT with CCNR=0.519270<1 (inconclusive by CCNR)",
            "w3: zero rank/catalytic Haemers used; tests WH_dual (Kbar_m=1), WH_primal (C7=19.54, supermultiplicative), swap PT ||I+A||_1/||I+A||_inf (C7=3.4026; refuted by K10+Kbar2 = 1.2 < 2), LN_2 bijection ceiling (C5=5, C7=7, sqrt(Kbar_m)=sqrt(m)<m), and asym_l1_coherence (Kbar_2=1.825<2)",
        ],
    }

    output = {
        "agent": "p1_qi_lead",
        "pod": "pod1_transplant",
        "subteam": "quantum_information",
        "synthesized_workers": ["p1_qi_w1", "p1_qi_w2", "p1_qi_w3"],
        "constants": {
            "sqrt5": SQRT5,
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_C7_COMP,
            "Theta_C7_lower_Lean": THETA_C7_LOWER_LEAN,
            "vartheta_G27": v_g27,
            "C5_4d_nonlinear_keyed_flat_verified": bool(c54_ok),
        },
        "any_viable_candidate": False,
        "is_candidate": False,
        "gate_passed": False,
        "worker_schema_audit": worker_audit,
        "lead_audit_catches": {
            "catch1_w2_readme_vs_output_renyi": renyi_audit,
            "catch1_note": (
                "C7's optimal Lovasz umbrella lives in R^5 with non-isotropic perp Gram eigenvalues "
                "(0.107574 x2, 0.241717 x2), so the 1-parameter ansatz is suboptimal (4.697997 / 4.894912). "
                "Exact convex SDP gives PSD Petz_0.5(C7) = 4.331798 (matching w3 inv_purity_Xth(Cbar7) = 4.331798 and Bucket 26's 4.3318), "
                "whereas w2/README.md reports 4.3597 and w2/output.json stalled at 4.452179 (+0.120381). "
                "Multi-start Nelder-Mead gives PSD Sand_1.5(C7) = 4.694085 (matching w2/README.md 4.6941), "
                "whereas w2/output.json stalled at 4.713537 (+0.019452). C5 and Cbar7 (R^3, isotropic) match to <2e-6."
            ),
            "catch2_w2_vs_w3_fw2_global_lovasz": fw2_discrepancy,
            "catch2_note": (
                "w2 FW2*_GlobalLovasz and w3 two_by_two_PSD_SOCP define the exact same program. "
                "w2 line 672 erroneously multiplied single-graph optima (9, 25, 15) claiming submultiplicativity; "
                "because FW_2* is primal Kronecker-closed, the product witness is only a LOWER bound. "
                "Exact optima are 17, 41, 35 (matching w3), proving Gate 1 submultiplicativity FAILS."
            ),
            "catch3_w3_dd_star_missing_edges": dd_star_audit,
            "catch3_note": (
                "p1_qi_w3/script.py lines 534-538 omitted edge constraints (i,j in E) from M = B - J in DD*. "
                "With all constraints enforced, DD_star_dual = 1 on Kbar_m and 2 on every graph with an edge "
                "(still killed by Gate 1 Kbar_m=1<m, Gate 2 C5=2<sqrt(5), soundness C7=2<3.25884, duality 4<7)."
            ),
            "catch4_w3_max_rains_exact_proof": rains_audit,
            "catch4_note": (
                "Closed w3's numerical-only gap on C7 and Cbar7 with exact dual witness W = |Phi_+><Phi_+| "
                "(W >= 0, W^{TB} = SWAP => ||W^{TB}||_inf = 1, Tr(W rho_{X_th}) = vartheta(G)), matching tau=rho_{X_th} to <1e-8."
            ),
            "catch5_w1_loc_and_symcut_notes": {
                "note": (
                    "Verified exact rational odd-cycle LOC^(0) witnesses (11/5, 29/9, 55/13), Cbar7=61/29, C5(k=2)=29/13, "
                    "and symcut refutations (H4=8>4, M5xM5 q25=130>100). Noted w1 product entries for LOC^(0) are exact "
                    "for C5^2=5 and C7xCbar7=7 (via LOC^(0) subset PSD) and lower bound >=10 for C7^2 (not LP-solved)."
                ),
                "loc_audit": loc_audit,
                "symcut_audit": symcut_audit,
            },
        },
        "additional_exact_verifications": {
            "stab_nodft_exact_identity": stab_nodft_audit,
            "k10_plus_kbar2_and_ln2_and_I10": k10_ln2_audit,
        },
        "bucket_duplication_matrix": bucket_matrix,
        "runtime_seconds": round(time.monotonic() - t0, 4),
    }

    out_path = HERE / "output.json"
    out_path.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path} in {output['runtime_seconds']:.3f}s")
    print(f"Catch 1 (w2 petz_0.5 C7): exact={renyi_audit['C7']['petz_0.5']['exact']:.6f} (1param={renyi_audit['C7']['petz_0.5']['handle_1param_formula']:.6f}), w2_json={renyi_audit['C7']['petz_0.5']['w2_output_json']:.6f}")
    print(f"Catch 1 (w2 sand_1.5 C7): exact={renyi_audit['C7']['sand_1.5']['exact']:.6f} (1param={renyi_audit['C7']['sand_1.5']['handle_1param_formula']:.6f}), w2_json={renyi_audit['C7']['sand_1.5']['w2_output_json']:.6f}")
    print(f"Catch 2 (FW2* C5_sq/C7_sq/C7xCb7): exact=({fw2_discrepancy['C5_sq']['independent_sdp']:.1f}, {fw2_discrepancy['C7_sq']['independent_sdp']:.1f}, {fw2_discrepancy['C7_x_Cbar7']['independent_sdp']:.1f}) vs w2=({fw2_discrepancy['C5_sq']['w2_reported']:.1f}, {fw2_discrepancy['C7_sq']['w2_reported']:.1f}, {fw2_discrepancy['C7_x_Cbar7']['w2_reported']:.1f})")
    print(f"Catch 3 (true DD* C5/C7/Cbar7/Kbar_2): ({dd_star_audit['C5']['true_DD_star_dual']:.1f}, {dd_star_audit['C7']['true_DD_star_dual']:.1f}, {dd_star_audit['Cbar7']['true_DD_star_dual']:.1f}, {dd_star_audit['Kbar_2']['true_DD_star_dual']:.1f})")
    print(f"Catch 4 (Max-Rains duality gap C7/Cbar7): ({rains_audit['C7']['duality_gap']:.2e}, {rains_audit['Cbar7']['duality_gap']:.2e})")
    print(f"Any viable candidate: {output['any_viable_candidate']}")


if __name__ == "__main__":
    main()
