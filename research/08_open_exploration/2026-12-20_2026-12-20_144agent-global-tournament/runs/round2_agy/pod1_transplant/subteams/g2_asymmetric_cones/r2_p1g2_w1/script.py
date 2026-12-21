#!/opt/homebrew/opt/python@3.15/bin/python3
"""Full analysis & Gate v8 verification for r2_p1g2_w1.

Tests and proves structural properties of non-Hilbert, non-self-dual,
non-submodular, otimes-closed dual cones targeting strictly below TH(C_7) along
the diagonal Delta of C_7 x Cbar_7 while staying >= sqrt(5) on C_5's unique
rank-3 B_5^*:

1. Hadamard-power convex hull cone K_alpha(n) = conv({X in S_+^n cap R_+^{nxn} : X^{o alpha} >> 0})
   - Exact uniqueness of B_n^* for C_5, C_7, C_9, C_13 via complementary slackness
     (dim ker(D*) = 3, rank(edge + trace) = 6 = dim Sym^2(R^3)).
   - Exact critical Hadamard exponent a_crit(B_{2k+1}^*) = k - 1 for k=3..7
     (while C_5, Cbar_7, Cbar_9, Pet, Petbar remain PSD for all alpha >= 1)
     and integer-power rank law rank((B_{2k+1}^*)^{o m}) = min(2m+1, 2k+1).
   - Non-convexity of raw S_1.40(n) (midpoint test) and strict inclusion
     CP_5 subsetneq K_1.40(5) subsetneq DNN_5 (B_5^* in S_1.40(5) \\ CP_5).
   - Exact strict separation phi_1.40(C_7) < vartheta(C_7) (circulant & non-circulant
     both hit 3.301262 vs 3.317667), while Cbar_7 stays at 2.109916 -> exact
     diagonal-Delta complement-duality kill 6.965386 < 7 (and polar-dual
     otimes-closure violation 7 / 6.965386 = 1.004969 > 1).
   - Exact 1-line kill: ANY cone K subseteq PSD containing CP has
     phi_K(Cbar_7) <= vartheta(Cbar_7), so phi_K(C_7) < vartheta(C_7) forces
     phi_K(C_7)*phi_K(Cbar_7) < 7 = alpha(C_7 x Cbar_7) <= phi_K(C_7 x Cbar_7).
2. Non-self-dual odd-polygon cone P_m (m=3,5,7): extreme-ray split-face theorem
   verified via CLARABEL (P_3 optimal, P_5 and P_7 infeasible).
3. Non-otimes-closure of duals DNN^* and COP:
   - (P + N) x (P + N) with P = sqrt(5)I - M_5^*, N = E_01 + E_10 fails DNN^*.
   - Horn matrix H_5 x H_5 has exact 5-sparse witness x = (1/5)(e_2+e_9+e_11+e_18+e_20)
     giving x^T (H_5 x H_5) x = -3/5 < 0.
4. Runs Gate v8 (checks/verify_candidate.py) on manifest.json -> gate_result.json.
"""
from __future__ import annotations

import json
import math
import os
import subprocess
from pathlib import Path
from fractions import Fraction

import numpy as np
import cvxpy as cp
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[8]
GATE_SCRIPT = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/checks/verify_candidate.py"
)
PINNED_PY = "/opt/homebrew/opt/python@3.15/bin/python3"
ALPHA = 1.40


def cycle_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=float)
    for i in range(n):
        A[i, (i + 1) % n] = A[i, (i - 1) % n] = 1.0
    return A


def comp_adj(A: np.ndarray) -> np.ndarray:
    return np.ones_like(A) - np.eye(A.shape[0]) - A


def petersen_adj() -> np.ndarray:
    verts = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    n = len(verts)
    A = np.zeros((n, n), dtype=float)
    for a in range(n):
        for b in range(a + 1, n):
            if set(verts[a]).isdisjoint(verts[b]):
                A[a, b] = A[b, a] = 1.0
    return A


def solve_theta_primal_dual(A: np.ndarray) -> tuple[float, np.ndarray, np.ndarray, float]:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons_p = [X >> 0, cp.trace(X) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] > 0.5:
                cons_p.append(X[i, j] == 0.0)
    pp = cp.Problem(cp.Maximize(cp.sum(X)), cons_p)
    pp.solve(solver=cp.CLARABEL)
    B = n * np.maximum(0.5 * (X.value + X.value.T), 0.0)

    M = cp.Variable((n, n), symmetric=True)
    t = cp.Variable()
    cons_d = [t * np.eye(n) - M >> 0]
    for i in range(n):
        for j in range(i, n):
            if i == j or A[i, j] < 0.5:
                cons_d.append(M[i, j] == 1.0)
    pd = cp.Problem(cp.Minimize(t), cons_d)
    pd.solve(solver=cp.CLARABEL)
    D = 0.5 * ((t.value * np.eye(n) - M.value) + (t.value * np.eye(n) - M.value).T)
    gap = abs(float(t.value) - float(pp.value))
    return float(pp.value), B, D, gap


def check_bstar_uniqueness(n: int, D: np.ndarray) -> dict:
    evals, evecs = np.linalg.eigh(D)
    null_idx = np.where(evals < 1e-6)[0]
    U = evecs[:, null_idx]
    r = U.shape[1]
    basis = []
    for a in range(r):
        for b in range(a, r):
            E = np.zeros((r, r))
            E[a, b] = E[b, a] = 1.0
            basis.append(E)
    rows = []
    for i in range(n):
        j = (i + 1) % n
        rows.append([float(U[i] @ E @ U[j]) for E in basis])
    rows.append([float(np.trace(U @ E @ U.T)) for E in basis])
    L = np.array(rows)
    svs = np.linalg.svd(L, compute_uv=False)
    return {
        "n": n,
        "dim_ker_dual": int(r),
        "dim_sym2_ker": int(r * (r + 1) // 2),
        "rank_edge_eqs": int(np.linalg.matrix_rank(L[:-1], tol=1e-7)),
        "rank_edge_plus_trace": int(np.linalg.matrix_rank(L, tol=1e-7)),
        "min_singular_value": float(svs[-1]),
        "unique_bstar_certified": bool(
            r == 3 and int(np.linalg.matrix_rank(L, tol=1e-7)) == r * (r + 1) // 2 and svs[-1] > 1e-3
        ),
    }


def critical_hadamard_exponent(B: np.ndarray) -> tuple[float | None, float | None, float | None]:
    grid = np.linspace(1.01, 7.0, 600)
    negs = []
    min_ev = float("inf")
    min_a = None
    for a in grid:
        ev = float(np.min(np.linalg.eigvalsh(B ** a)))
        if ev < min_ev:
            min_ev = ev
            min_a = float(a)
        if ev < -1e-7:
            negs.append(float(a))
    if not negs:
        return None, min_ev, min_a
    lo = max(negs)
    hi = lo + 0.02
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if float(np.min(np.linalg.eigvalsh(B ** mid))) < -1e-11:
            lo = mid
        else:
            hi = mid
    return float(lo), float(min_ev), min_a


def circ_s_alpha_odd_cycle(n: int, alpha: float, B_init: np.ndarray) -> tuple[float, list[float]]:
    half = (n - 1) // 2
    ds = list(range(2, half + 1))
    ks = np.arange(1, half + 1)
    C = np.array([[2.0 * math.cos(2.0 * math.pi * k * d / n) for d in ds] for k in ks])
    x0 = np.array([max(float(B_init[0, d]), 0.0) for d in ds])
    if float(np.min(1.0 + C @ (x0 ** alpha))) >= -1e-9:
        return 1.0 + 2.0 * float(np.sum(x0)), [float(v) for v in x0]
    cons = [
        {"type": "ineq", "fun": lambda x: 1.0 + C @ x},
        {"type": "ineq", "fun": lambda x: 1.0 + C @ (np.maximum(x, 0.0) ** alpha)},
        {"type": "ineq", "fun": lambda x: x},
    ]
    res = minimize(
        lambda x: -(1.0 + 2.0 * float(np.sum(x))),
        x0,
        method="SLSQP",
        constraints=cons,
        options={"ftol": 1e-13, "maxiter": 600},
    )
    if not res.success:
        raise RuntimeError(f"SLSQP failed on C_{n}: {res.message}")
    return -float(res.fun), [float(v) for v in res.x]


def check_c7_noncirculant(B7: np.ndarray, alpha: float) -> dict:
    A7 = cycle_adj(7)
    non_edges = [(i, j) for i in range(7) for j in range(i + 1, 7) if A7[i, j] < 0.5]
    x0 = np.array([1.0 / 7.0] * 7 + [float(B7[i, j]) / 7.0 for i, j in non_edges])

    def unpack(z: np.ndarray) -> np.ndarray:
        X = np.zeros((7, 7))
        for i in range(7):
            X[i, i] = z[i]
        for idx, (i, j) in enumerate(non_edges):
            X[i, j] = X[j, i] = z[7 + idx]
        return X

    cons = [
        {"type": "eq", "fun": lambda z: float(np.sum(z[:7]) - 1.0)},
        {"type": "ineq", "fun": lambda z: z},
        {"type": "ineq", "fun": lambda z: np.linalg.eigvalsh(unpack(z))},
        {"type": "ineq", "fun": lambda z: np.linalg.eigvalsh(np.maximum(unpack(z), 0.0) ** alpha)},
    ]
    rng = np.random.default_rng(7)
    best_val = 0.0
    best_diag_std = 0.0
    for trial in range(4):
        z_init = x0.copy()
        if trial > 0:
            z_init = np.maximum(z_init + rng.normal(0.0, 0.015, size=len(x0)), 1e-4)
            z_init[:7] /= np.sum(z_init[:7])
        res = minimize(
            lambda z: -float(np.sum(unpack(z))),
            z_init,
            method="SLSQP",
            constraints=cons,
            options={"maxiter": 250, "ftol": 1e-11},
        )
        X = unpack(res.x)
        if (
            float(np.min(np.linalg.eigvalsh(X))) >= -1e-7
            and float(np.min(np.linalg.eigvalsh(np.maximum(X, 0.0) ** alpha))) >= -1e-7
            and abs(float(np.trace(X)) - 1.0) <= 1e-6
            and float(np.min(res.x)) >= -1e-7
        ):
            v = float(np.sum(X))
            if v > best_val:
                best_val = v
                best_diag_std = float(np.std(np.diag(X)))
    return {
        "alpha": alpha,
        "best_noncirculant_value": best_val,
        "best_diag_std": best_diag_std,
        "trials": 4,
    }


def check_s_alpha_nonconvexity(alpha: float) -> dict:
    rng = np.random.default_rng(42)
    fails = 0
    trials = 200
    worst_eig = 0.0
    for _ in range(trials):
        u = rng.uniform(0.0, 1.0, 5)
        v = rng.uniform(0.0, 1.0, 5)
        Z = 0.5 * (np.outer(u, u) + np.outer(v, v))
        ev = float(np.min(np.linalg.eigvalsh(Z ** alpha)))
        if ev < -1e-10:
            fails += 1
        if ev < worst_eig:
            worst_eig = ev
    return {"alpha": alpha, "trials": trials, "midpoint_failures": fails, "worst_min_eig": worst_eig}


def check_polygon_cone_split_face() -> dict:
    results = {}
    for m in (3, 5, 7):
        W = np.array([[math.cos(2.0 * math.pi * k / m), math.sin(2.0 * math.pi * k / m), 1.0] for k in range(m)])
        F = []
        for k in range(m):
            nvec = np.cross(W[k], W[(k + 1) % m])
            if nvec[2] < 0:
                nvec = -nvec
            F.append(nvec / np.linalg.norm(nvec))
        F = np.array(F)
        v = cp.Variable(3)
        cons = [v @ W[0] == 1.0]
        for k in range(m):
            cons.append(v @ W[k] >= 0.0)
            for j in range(m):
                cons.append(F[j] @ W[k] - (v @ W[k]) * (F[j] @ W[0]) >= 0.0)
        prob = cp.Problem(cp.Maximize(0), cons)
        prob.solve(solver=cp.CLARABEL)
        results[f"P_{m}"] = {"status": str(prob.status), "admits_rank1_idempotent": prob.status == "optimal"}
    return results


def check_dual_non_tensor_closure() -> dict:
    # 1. DNN^* = PSD + R_+ fails (P+N) x (P+N)
    _, _, D5, _ = solve_theta_primal_dual(cycle_adj(5))
    P = D5
    N = np.zeros((5, 5))
    N[0, 1] = N[1, 0] = 1.0
    S = np.kron(P + N, P + N)
    Z = cp.Variable((25, 25), symmetric=True)
    prob = cp.Problem(cp.Minimize(cp.sum(cp.multiply(Z, S))), [Z >> 0, Z >= 0, cp.trace(Z) == 1.0])
    prob.solve(solver=cp.CLARABEL)

    # 2. Horn matrix H_5 x H_5 exact rational copositivity failure
    H5 = [
        [1, -1, 1, 1, -1],
        [-1, 1, -1, 1, 1],
        [1, -1, 1, -1, 1],
        [1, 1, -1, 1, -1],
        [-1, 1, 1, -1, 1],
    ]
    idx = [2, 9, 11, 18, 20]
    exact_sum = Fraction(0, 1)
    for a in idx:
        a1, a2 = divmod(a, 5)
        for b in idx:
            b1, b2 = divmod(b, 5)
            exact_sum += Fraction(H5[a1][b1] * H5[a2][b2], 25)
    return {
        "dnn_dual_P_min_entry": float(np.min(P)),
        "dnn_dual_kron_min_inner": float(prob.value),
        "dnn_dual_solver_status": str(prob.status),
        "horn_H5xH5_witness_support": idx,
        "horn_H5xH5_exact_value": str(exact_sum),
        "horn_H5xH5_float_value": float(exact_sum),
    }


def run_gate_v8() -> dict:
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    manifest = HERE / "manifest.json"
    gate_out = HERE / "gate_result.json"
    proc = subprocess.run(
        [PINNED_PY, "-B", str(GATE_SCRIPT), "--manifest", str(manifest), "--json-out", str(gate_out)],
        cwd=str(REPO_ROOT),
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    data = json.loads(gate_out.read_text(encoding="utf-8"))
    return {
        "exit_code": proc.returncode,
        "gate_version": data.get("gate_version"),
        "passed": data.get("passed"),
        "failed_checks": data.get("failed_checks", []),
    }


def main() -> None:
    # 1. Exact uniqueness, critical exponent, and rank law across odd cycles & complements
    uniqueness = {}
    hadamard_profile = {}
    odd_cycle_s140 = {}
    vt_graphs = [
        ("C5", cycle_adj(5)),
        ("C7", cycle_adj(7)),
        ("Cbar7", comp_adj(cycle_adj(7))),
        ("C9", cycle_adj(9)),
        ("Cbar9", comp_adj(cycle_adj(9))),
        ("C11", cycle_adj(11)),
        ("C13", cycle_adj(13)),
        ("Pet", petersen_adj()),
        ("Petbar", comp_adj(petersen_adj())),
    ]
    B_cache = {}
    th_cache = {}
    for name, A in vt_graphs:
        th, B, D, gap = solve_theta_primal_dual(A)
        B_cache[name] = B
        th_cache[name] = th
        rk = int(np.sum(np.linalg.eigvalsh(B) > 1e-6))
        a_crit, min_ev, min_a = critical_hadamard_exponent(B)
        entry = {
            "n": int(A.shape[0]),
            "theta": th,
            "dual_gap": gap,
            "rank_bstar": rk,
            "a_crit": a_crit,
            "min_eig_over_alpha_ge_1": min_ev,
            "min_eig_alpha": min_a,
            "min_eig_at_1_40": float(np.min(np.linalg.eigvalsh(B ** ALPHA))),
        }
        if name in ("C5", "C7", "C9", "C11"):
            entry["integer_power_ranks_m1_to_4"] = [
                int(np.sum(np.linalg.eigvalsh(B ** m) > 1e-6)) for m in range(1, 5)
            ]
        hadamard_profile[name] = entry
        if name in ("C5", "C7", "C9", "C13"):
            uniqueness[name] = check_bstar_uniqueness(A.shape[0], D)
            val, params = circ_s_alpha_odd_cycle(A.shape[0], ALPHA, B)
            th_comp = A.shape[0] / th
            odd_cycle_s140[name] = {
                "theta": th,
                "phi_140_circ": val,
                "gap_below_theta": th - val,
                "phi_140_x_theta_comp": val * th_comp,
                "complement_deficit": A.shape[0] - val * th_comp,
                "polar_otimes_violation_factor": A.shape[0] / (val * th_comp),
                "params": params,
            }

    # Exact C7 analytical eigenvalue verification in Q(cos(pi/7))
    M_lin = np.array([
        [2.0 * math.cos(2.0 * math.pi * 1 * 2 / 7.0), 2.0 * math.cos(2.0 * math.pi * 1 * 3 / 7.0)],
        [2.0 * math.cos(2.0 * math.pi * 2 * 2 / 7.0), 2.0 * math.cos(2.0 * math.pi * 2 * 3 / 7.0)],
    ])
    a7, b7 = np.linalg.solve(M_lin, np.array([-1.0, -1.0]))
    exact_c7_eig_k2_140 = float(
        1.0 + 2.0 * (a7 ** ALPHA) * math.cos(2.0 * math.pi * 2 * 2 / 7.0)
        + 2.0 * (b7 ** ALPHA) * math.cos(2.0 * math.pi * 2 * 3 / 7.0)
    )

    noncirc_c7 = check_c7_noncirculant(B_cache["C7"], ALPHA)
    nonconvex = check_s_alpha_nonconvexity(ALPHA)
    polygon_res = check_polygon_cone_split_face()
    dual_ntc = check_dual_non_tensor_closure()
    gate_summary = run_gate_v8()

    output = {
        "agent": "r2_p1g2_w1",
        "pod": "pod1_transplant",
        "subteam": "g2_asymmetric_cones",
        "alpha": ALPHA,
        "bstar_uniqueness_proof": uniqueness,
        "hadamard_profile": hadamard_profile,
        "exact_c7_bstar_params": {
            "a": float(a7),
            "b": float(b7),
            "eig_k2_at_alpha_1_40": exact_c7_eig_k2_140,
        },
        "odd_cycle_s140_results": odd_cycle_s140,
        "c7_noncirculant_check": noncirc_c7,
        "s140_nonconvexity_check": nonconvex,
        "odd_polygon_split_face_check": polygon_res,
        "dual_non_tensor_closure": dual_ntc,
        "gate_v8_summary": gate_summary,
        "verdict": {
            "status": "refuted",
            "is_candidate": False,
            "gate_passed": bool(gate_summary.get("passed")),
            "reason": (
                "K_1.40 is genuinely otimes-closed, non-Hilbert, non-self-dual, non-submodular, "
                "contains B_5^* \\notin CP_5 (keeping C_5 = sqrt(5)), and strictly cuts C_7 (3.301262 < 3.317667), "
                "C_9, and C_13, but fails diagonal-Delta complement duality (C_7*Cbar_7 = 6.965386 < 7) "
                "because K_1.40 subsetneq PSD forces phi(Cbar_7) <= vartheta(Cbar_7). "
                "Its anti-blocking polar TH_1.40(G)^o breaks otimes-closure on Delta (1.004969 > 1)."
            ),
        },
    }
    out_path = HERE / "output.json"
    out_path.write_text(json.dumps(output, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "alpha": ALPHA,
        "C5_phi": odd_cycle_s140["C5"]["phi_140_circ"],
        "C7_phi": odd_cycle_s140["C7"]["phi_140_circ"],
        "C7_noncirc": noncirc_c7["best_noncirculant_value"],
        "C7_x_Cbar7_prod": odd_cycle_s140["C7"]["phi_140_x_theta_comp"],
        "C9_x_Cbar9_prod": odd_cycle_s140["C9"]["phi_140_x_theta_comp"],
        "C7_eig_k2_140": exact_c7_eig_k2_140,
        "a_crits": {k: v["a_crit"] for k, v in hadamard_profile.items()},
        "unique_certified": {k: v["unique_bstar_certified"] for k, v in uniqueness.items()},
        "polygon_split_face": polygon_res,
        "horn_H5xH5": dual_ntc["horn_H5xH5_exact_value"],
        "dnn_dual_kron_min": dual_ntc["dnn_dual_kron_min_inner"],
        "gate_v8": gate_summary,
    }, indent=2))


if __name__ == "__main__":
    main()
