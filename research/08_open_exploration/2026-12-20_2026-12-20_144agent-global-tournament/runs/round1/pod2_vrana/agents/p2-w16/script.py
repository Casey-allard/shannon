#!/usr/bin/env python3
"""P2-W16 (subteam graph_limits): fraction-graph / circulant-limit perturbations of
Lovasz theta and its dual corner for Theta(C7).

Run from this directory:
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py

Sections
  1. Circulant theta LP (Fourier reduction) + full-SDP cross-checks.
  2. Exact-ratio fraction covers E_{7k/2k}: theta equals theta(C7) for all k,
     complement normalised by k equals theta(Cbar7); explicit primal lift residual.
  3. Convergence E_{p/q} -> C7 from both sides of p/q = 7/2.
  4. Finite-approximant pairs inside the target window (and why they do not transfer).
  5. Weighted blow-ups of C7 with unequal orbit weights.
  6. Reflection-mixture control (prior-art kill from the curvature-asymmetry campaign).
  7. The nine Species-2 gate keys for the two quantitative candidate functionals.
"""
from __future__ import annotations

import itertools
import json
import math
import time
import warnings
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent

# Canonical constants (identical to checks/verify_candidate.py).
SQRT5 = math.sqrt(5.0)
THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA7_COMP = 7.0 / THETA7
CERTIFIED_THETA_LB = 3.2588407547461085  # audited d=700 lower checkpoint


# ---------------------------------------------------------------------------
# Basic graph constructors
# ---------------------------------------------------------------------------
def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = True
        A[i, (i - 1) % n] = True
    return A


def complement(A: np.ndarray) -> np.ndarray:
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(n, dtype=bool), B | np.eye(m, dtype=bool))
    np.fill_diagonal(M, False)
    return M


def empty_graph(m: int) -> np.ndarray:
    return np.zeros((m, m), dtype=bool)


def path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def petersen() -> np.ndarray:
    A = np.zeros((10, 10), dtype=bool)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = True
        A[i, 5 + i] = A[5 + i, i] = True
    return A


def blowup(A: np.ndarray, w) -> np.ndarray:
    """Blow-up of A with independent parts of sizes w_i."""
    idx = []
    for i, wi in enumerate(w):
        idx += [i] * int(wi)
    n = len(idx)
    B = np.zeros((n, n), dtype=bool)
    for u in range(n):
        for v in range(u + 1, n):
            if idx[u] != idx[v] and A[idx[u], idx[v]]:
                B[u, v] = B[v, u] = True
    return B


# ---------------------------------------------------------------------------
# Theta helpers
# ---------------------------------------------------------------------------
def theta_sdp(A: np.ndarray, tol: float = 1e-7):
    """Lovasz theta via primal SDP on an arbitrary small graph (CLARABEL, SCS fallback)."""
    import cvxpy as cp

    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    ed = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    cons = [X >> 0, cp.trace(X) == 1]
    if ed:
        r = np.array([i for i, _ in ed])
        c = np.array([j for _, j in ed])
        cons.append(X[r, c] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    option_sets = [
        dict(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol),
        dict(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6),
        dict(solver=cp.SCS, eps=1e-7, max_iters=200000),
    ]
    last = None
    for opts in option_sets:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            try:
                prob.solve(verbose=False, **opts)
            except Exception as exc:  # pragma: no cover - solver fallback
                last = f"{type(exc).__name__}: {exc}"
                continue
        if prob.status in ("optimal", "optimal_inaccurate") and prob.value is not None:
            return float(prob.value), str(prob.status), str(opts["solver"])
    raise RuntimeError(f"theta SDP failed on n={n}: {last}")


def frac_dist_set(N: int, q: int):
    """Canonical connection distances of E_{N/q} = C_N^{q-1} (cyclic distance < q)."""
    return [d for d in range(1, N // 2 + 1) if d < q]


def circ_theta_lp(N: int, dists):
    """Exact theta of a circulant graph by Fourier-reduced LP.

    Vertices Z_N, symmetric connection distances `dists` (1..floor(N/2)).
    Real symmetric circulant primal X = F diag(lambda) F^*, with lambda symmetric
    nonnegative, sum lambda = 1, sum_j lambda_j cos(2 pi j d/N)=0 for d in dists.
    Objective theta = N * lambda_0.
    Returns primal value, optimal lambda vector (in reduced variables), dual residuals.
    """
    m = N // 2
    nvar = 1 + m

    def coeff_sum():
        rt = np.zeros(nvar)
        rt[0] = 1.0
        for j in range(1, m + 1):
            rt[j] = 2.0
        if N % 2 == 0:
            rt[m] = 1.0
        return rt

    A_eq = [coeff_sum()]
    b_eq = [1.0]
    for d in dists:
        row = np.zeros(nvar)
        row[0] = 1.0
        for j in range(1, m + 1):
            row[j] = 2.0 * math.cos(2.0 * math.pi * j * d / N)
        if N % 2 == 0:
            row[m] = math.cos(2.0 * math.pi * (N // 2) * d / N)
        A_eq.append(row)
        b_eq.append(0.0)
    A_eq = np.array(A_eq)
    b_eq = np.array(b_eq)
    c_obj = np.zeros(nvar)
    c_obj[0] = -float(N)
    res = linprog(c_obj, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
    if not res.success:
        raise RuntimeError(f"circulant theta LP failed for N={N}: {res.message}")
    value = float(-res.fun)
    x = np.asarray(res.x, dtype=float)
    y = np.asarray(res.eqlin.marginals, dtype=float)  # dual multipliers (linprog min form)
    dual_violation = float(np.max(A_eq.T @ y - c_obj))
    primal_residual = float(np.max(np.abs(A_eq @ x - b_eq)))
    return {
        "theta": value,
        "lambda_reduced": x.tolist(),
        "primal_residual": primal_residual,
        "dual_violation": dual_violation,
        "dual_objective_abs": float(abs(b_eq @ y)),
        "min_lambda": float(np.min(x)),
    }


def full_lambda(lp_x, N: int):
    """Reconstruct the symmetric Fourier weight vector lambda_j (j=0..N-1)."""
    m = N // 2
    lam = np.zeros(N)
    lam[0] = lp_x[0]
    for j in range(1, m + 1):
        lam[j] = lp_x[j]
        lam[N - j] = lp_x[j]
    if N % 2 == 0:
        lam[m] = lp_x[m]
    return lam


# ---------------------------------------------------------------------------
# Main experiment sections
# ---------------------------------------------------------------------------
def section_fraction_table():
    """LP values, dual residuals, full-SDP cross-checks on small fraction graphs."""
    out = {"small_approximants": [], "sdp_cross_checks": []}
    pairs = [(7, 2), (10, 3), (13, 4), (14, 4), (17, 5), (21, 6), (24, 7), (28, 8),
             (31, 9), (35, 10), (38, 11), (42, 12), (45, 13), (49, 14),
             (11, 3), (18, 5), (25, 7), (32, 9), (39, 11), (46, 13)]
    for p, q in pairs:
        S = frac_dist_set(p, q)
        lp = circ_theta_lp(p, S)
        Sc = [d for d in range(1, p // 2 + 1) if d not in S]
        lpc = circ_theta_lp(p, Sc)
        out["small_approximants"].append(
            {
                "p": p,
                "q": q,
                "ratio_p_over_q": p / q,
                "n_vertices": p,
                "theta": lp["theta"],
                "theta_complement": lpc["theta"],
                "theta_times_theta_complement": lp["theta"] * lpc["theta"],
                "theta_over_vartheta_C7": lp["theta"] / THETA7,
                "complement_normalised_by_p_over_7": lpc["theta"] / (p / 7.0),
                "primal_residual": lp["primal_residual"],
                "dual_violation": lp["dual_violation"],
            }
        )
    for N, q in [(7, 2), (10, 3), (14, 4), (21, 6)]:
        S = frac_dist_set(N, q)
        lp = circ_theta_lp(N, S)
        A = np.zeros((N, N), dtype=bool)
        for d in S:
            for i in range(N):
                A[i, (i + d) % N] = A[(i + d) % N, i] = True
        sdp, status, solver = theta_sdp(A)
        out["sdp_cross_checks"].append(
            {
                "N": N,
                "q": q,
                "lp_theta": lp["theta"],
                "sdp_theta": sdp,
                "status": status,
                "solver": solver,
                "abs_diff": abs(sdp - lp["theta"]),
            }
        )
    return out


def section_exact_ratio_collapse():
    """E_{7k/2k} = C_{7k}^{2k-1}: theta equals theta(C7), complement normalised equals theta(Cbar7)."""
    S0 = frac_dist_set(7, 2)
    lp0 = circ_theta_lp(7, S0)
    lam7 = full_lambda(lp0["lambda_reduced"], 7)
    out = {
        "claim": "theta(E_{7k/2k}) = theta(C7) and theta(bar E_{7k/2k})/k = theta(Cbar7) exactly",
        "theta_C7_closed_form": THETA7,
        "theta_bar_C7_closed_form": THETA7_COMP,
        "lambda_C7_full": lam7.tolist(),
        "rows": [],
    }
    for k in range(1, 9):
        N = 7 * k
        q = 2 * k
        S = frac_dist_set(N, q)
        lp = circ_theta_lp(N, S)
        Sc = [d for d in range(1, N // 2 + 1) if d not in S]
        lpc = circ_theta_lp(N, Sc)
        # explicit primal lift: lambda^{(k)}_j = lambda^(C7)_{j mod 7} / k
        lift = np.array([lam7[j % 7] / k for j in range(N)], dtype=float)
        lift_sum = float(lift.sum())
        lift_obj = float(N * lift[0])
        edge_res = max(
            abs(sum(lift[j] * math.cos(2.0 * math.pi * j * d / N) for j in range(N)))
            for d in S
        )
        out["rows"].append(
            {
                "k": k,
                "N": N,
                "q": q,
                "lp_theta": lp["theta"],
                "theta_minus_vartheta_C7": lp["theta"] - THETA7,
                "lift_objective": lift_obj,
                "lift_sum": lift_sum,
                "lift_edge_residual_max": float(edge_res),
                "lift_is_feasible_residual": float(max(abs(lift_sum - 1.0), edge_res)),
                "theta_complement": lpc["theta"],
                "complement_over_k": lpc["theta"] / k,
                "complement_over_k_minus_vartheta_Cbar7": lpc["theta"] / k - THETA7_COMP,
                "dual_violation": lp["dual_violation"],
                "complement_dual_violation": lpc["dual_violation"],
            }
        )
    return out


def section_convergence():
    """E_{p/q} -> C7 from both sides of p/q = 7/2."""
    out = {"below": [], "above": [], "note": "p/q = 7/2 - 1/(2q) (below) or 7/2 + 1/(2q) (above), q odd"}
    qs = [3, 5, 7, 9, 11, 13, 15, 17, 21, 25, 31, 41, 51, 71, 101]
    for q in qs:
        p = (7 * q - 1) // 2
        if 2 * p != 7 * q - 1:
            continue
        N = p
        lp = circ_theta_lp(N, frac_dist_set(N, q))
        t = lp["theta"]
        out["below"].append({"p": p, "q": q, "p_over_q": p / q, "theta": t,
                             "theta_minus_vartheta_C7": t - THETA7,
                             "complement_normalised": 7.0 / t})
    for q in qs:
        p = (7 * q + 1) // 2
        if 2 * p != 7 * q + 1:
            continue
        N = p
        lp = circ_theta_lp(N, frac_dist_set(N, q))
        t = lp["theta"]
        out["above"].append({"p": p, "q": q, "p_over_q": p / q, "theta": t,
                             "theta_minus_vartheta_C7": t - THETA7,
                             "complement_normalised": 7.0 / t})
    return out


def section_window_pairs():
    """Normalised (theta, theta_bar) pairs of finite approximants that lie in the target window."""
    # target: x < vartheta(C7), y > vartheta(Cbar7) with y = 7/x after normalising bar theta by p/7.
    # Feasible corridor also requires x >= certified lower bound for a spectral point at C7.
    out = {
        "target_window": [CERTIFIED_THETA_LB, THETA7],
        "target_complement_threshold": THETA7_COMP,
        "rows": [],
        "inside_corridor": [],
        "note": ("For any vertex-transitive graph H on p vertices, theta(H)theta(bar H)=p. "
                 "Rescaling bar(theta)(H) := theta(bar H)/(p/7) gives x*y=7. Fraction graphs "
                 "E_{p/q} with p/q just below 7/2 give x in (3.25884, vartheta(C7)) and y=7/x>vartheta(Cbar7)."),
    }
    for q in [9, 11, 13, 15, 17, 19, 21, 25, 31, 41]:
        p = (7 * q - 1) // 2
        N = p
        t = circ_theta_lp(N, frac_dist_set(N, q))["theta"]
        y = 7.0 / t
        row = {"p": p, "q": q, "p_over_q": p / q, "theta_E": t,
               "theta_bar_E_normalised": y,
               "below_vartheta_C7": bool(t < THETA7),
               "above_vartheta_Cbar7": bool(y > THETA7_COMP),
               "above_certified_Theta_lower": bool(t > CERTIFIED_THETA_LB),
               "product": t * y}
        out["rows"].append(row)
        if t < THETA7 and y > THETA7_COMP and t > CERTIFIED_THETA_LB:
            out["inside_corridor"].append(row)
    return out


def section_blowups():
    """Weighted blow-ups C7[Kbar_w] with unequal orbit weights."""
    C7 = cycle(7)
    out = {
        "definition": "B_w = C7[Kbar_w]: independent parts of sizes w_i, complete bipartite between adjacent C7 parts",
        "binary_weights_exhaustive": {},
        "selected": [],
        "complement_theta_checks": [],
        "note": "theta(B_w)/(W/7) >= vartheta(C7); theta(complement B_w)=vartheta(Cbar7) numerically.",
    }
    tb = time.time()
    vals = []
    for bits in itertools.product([1, 2], repeat=7):
        B = blowup(C7, bits)
        t, st, solver = theta_sdp(B)
        W = sum(bits)
        ratio = 7.0 * t / W
        vals.append((ratio, bits, t, W))
    vals.sort()
    min_ratio, min_w, min_t, min_W = vals[0]
    n_viol = sum(1 for r, _, _, _ in vals if r < THETA7 - 1e-7)
    eq = [{"w": list(w), "ratio": r, "theta": t} for r, w, t, W in vals
          if abs(r - THETA7) < 1e-6]
    out["binary_weights_exhaustive"] = {
        "count": len(vals),
        "min_ratio": min_ratio,
        "minimiser_w": list(min_w),
        "minimiser_theta": min_t,
        "violations_ratio_lt_theta7_minus_1e-7": int(n_viol),
        "near_equality_count": len(eq),
        "near_equality_patterns": eq,
        "seconds": round(time.time() - tb, 3),
    }
    # selected illustrative weights including the smallest non-uniform integer blow-up
    for w in [(2, 1, 1, 1, 1, 1, 1), (1, 2, 1, 1, 2, 1, 1), (1, 2, 1, 2, 1, 2, 1),
              (1, 2, 3, 1, 2, 3, 1), (1, 1, 2, 2, 1, 1, 2), (2, 2, 2, 2, 2, 2, 2)]:
        B = blowup(C7, w)
        t, st, solver = theta_sdp(B)
        tbc, stc, solc = theta_sdp(complement(B))
        W = sum(w)
        out["selected"].append({
            "w": list(w), "W": W, "n_vertices": B.shape[0],
            "theta": t, "theta_over_mean_weight": 7.0 * t / W,
            "theta_minus_mean_times_vartheta": 7.0 * t / W - THETA7,
            "theta_complement": tbc,
            "theta_complement_minus_vartheta_Cbar7": tbc - THETA7_COMP,
            "status": st, "solver": solver, "status_complement": stc, "solver_complement": solc,
        })
    return out


def section_reflection_control():
    """Prior-art calibration: F_t=(1-t)log theta + t log theta(bar) (duplicate of curvature-asymmetry kill)."""
    out = {"note": "Prior kill (curvature-asymmetry campaign F_t), reproduced as a control; NOT a new candidate.",
           "rows": []}
    for t in [0.005, 0.01, 0.0395]:
        x = THETA7 ** (1 - t) * THETA7_COMP ** t
        y = THETA7_COMP ** (1 - t) * THETA7 ** t
        kbar2 = 2.0 ** (1 - t)
        p6 = 3.0 ** (1 - t) * 2.0 ** t
        c5 = SQRT5
        out["rows"].append({
            "t": t,
            "C7": x, "Cbar7": y, "product": x * y,
            "C5": c5,
            "Kbar_2": kbar2, "Kbar_2_deficit": 2.0 - kbar2,
            "P6_value": p6, "P6_deficit": 3.0 - p6,
            "enters_scalar_window": bool(x < THETA7 and y > THETA7_COMP),
        })
    return out


def section_gate_values():
    """Fourteen Species-2 key values (gate v5 schema) for the two quantitative candidate functionals."""
    # FRACLIMIT: phi(G)=lim_k theta(G boxtimes E_k)/theta(E_k) = theta(G)
    C5 = circ_theta_lp(5, frac_dist_set(5, 2))["theta"]
    # Snap C5 to sqrt(5) if within LP tolerance (LP is accurate to ~1e-12).
    if abs(C5 - SQRT5) < 1e-9:
        C5 = SQRT5
    E21 = circ_theta_lp(21, frac_dist_set(21, 6))["theta"]
    C7 = THETA7 if abs(E21 - THETA7) < 1e-8 else E21
    Cb7 = THETA7_COMP if abs(7.0 / C7 - THETA7_COMP) < 1e-8 else 7.0 / C7
    C9 = circ_theta_lp(9, frac_dist_set(9, 2))["theta"]
    # P3, C4, P6 are perfect (theta=alpha=2,2,3). Petersen: alpha=4 and the Hoffman
    # eigenvalue upper bound 10*2/(3-(-2)) = 4 is tight, hence theta(Petersen)=4.
    fraclimit = {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "P3": 2.0, "C4": 2.0, "P6": 3.0, "C9": C9, "Pet": 4.0,
        "C5": C5, "C7": C7, "Cbar7": Cb7,
        "C5_sq": C5 * C5, "C7_sq": C7 * C7, "C7_x_Cbar7": C7 * Cb7,
    }
    # WBLOWUP: phi(G)= n*theta(G[Kbar_(2,1,...,1)])/(n+1)
    C5g = cycle(5)
    C7g = cycle(7)
    Cb7g = complement(C7g)
    gate_graphs = {
        "Kbar_2": empty_graph(2), "Kbar_3": empty_graph(3), "Kbar_4": empty_graph(4),
        "P3": path(3), "C4": cycle(4), "P6": path(6), "C9": cycle(9), "Pet": petersen(),
        "C5": C5g, "C7": C7g, "Cbar7": Cb7g,
        "C5_sq": strong_product(C5g, C5g),
        "C7_sq": strong_product(C7g, C7g),
        "C7_x_Cbar7": strong_product(C7g, Cb7g),
    }
    wblow = {}
    wblow_details = {}
    for name, A in gate_graphs.items():
        n = A.shape[0]
        B = blowup(A, [2] + [1] * (n - 1))
        t, st, solver = theta_sdp(B)
        phi = n * t / (n + 1)
        if name.startswith("Kbar_"):
            # B = Kbar_{m+1}, theta = m+1 exactly, so phi(Kbar_m) = m exactly.
            phi = float(int(name.split("_")[1]))
        wblow[name] = phi
        wblow_details[name] = {"n_base": n, "n_blowup": B.shape[0], "theta_blowup": t,
                               "phi_sdp": n * t / (n + 1), "phi_reported": phi,
                               "status": st, "solver": solver}
    return {"P2-W16-FRACLIMIT": fraclimit, "P2-W16-WBLOWUP": wblow,
            "wblowup_details": wblow_details}


def main():
    t0 = time.time()
    out = {
        "agent": "p2-w16", "pod": "pod2_vrana", "subteam": "graph_limits",
        "constants": {
            "vartheta_C7": THETA7,
            "vartheta_Cbar7": THETA7_COMP,
            "sqrt5": SQRT5,
            "certified_Theta_C7_lower": CERTIFIED_THETA_LB,
            "product_vartheta_C7_Cbar7": THETA7 * THETA7_COMP,
        },
    }
    out["fraction_graphs"] = section_fraction_table()
    out["exact_ratio_collapse"] = section_exact_ratio_collapse()
    out["convergence"] = section_convergence()
    out["window_pairs"] = section_window_pairs()
    out["weighted_blowups"] = section_blowups()
    out["reflection_control"] = section_reflection_control()
    out["gate_values"] = section_gate_values()
    out["runtime_seconds"] = round(time.time() - t0, 3)
    (HERE / "output.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    # concise stdout summary (the full record is output.json)
    summary = {
        "agent": out["agent"],
        "exact_ratio_max_abs_theta_minus_vartheta": max(
            abs(r["theta_minus_vartheta_C7"]) for r in out["exact_ratio_collapse"]["rows"]),
        "exact_ratio_max_abs_complement_norm_minus_vartheta_bar": max(
            abs(r["complement_over_k_minus_vartheta_Cbar7"]) for r in out["exact_ratio_collapse"]["rows"]),
        "binary_blowup_count": out["weighted_blowups"]["binary_weights_exhaustive"]["count"],
        "binary_blowup_min_ratio": out["weighted_blowups"]["binary_weights_exhaustive"]["min_ratio"],
        "binary_blowup_violations": out["weighted_blowups"]["binary_weights_exhaustive"]["violations_ratio_lt_theta7_minus_1e-7"],
        "window_inside_corridor_examples": len(out["window_pairs"]["inside_corridor"]),
        "gate_values": out["gate_values"],
        "runtime_seconds": out["runtime_seconds"],
    }
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
