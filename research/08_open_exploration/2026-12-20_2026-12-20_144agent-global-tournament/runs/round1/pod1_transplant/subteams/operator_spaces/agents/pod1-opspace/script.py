#!/usr/bin/env python3
"""Pod 1c lead: operator-space / noncommutative-Lp spectral audit and Vrana wedge check.

This is the subteam lead's independent, zero-shared-code verification script.
It does four things:
  (A) independently certifies the gate constants and the exact Lovasz theta values
      of C5, C7, Cbar7 by solving the primal theta SDP with CLARABEL;
  (B) audits the exact Vrana complement-squeeze wedge around C7/Cbar7: the
      constraints every phi in Delta(G,<=) must obey, and the open window in
      which any phi with phi(C7) < vartheta(C7) must live;
  (C) evaluates the Schatten-p operator-space family
          phi_p(G) = || I + A_G ||_{S_p}^p ,   p >= 1,
      which is normalized on Kbar_m, exactly strong-product multiplicative,
      and >= alpha(G) (hence a valid multiplicative upper bound on Theta(G)),
      but is NOT a point of Vrana's asymptotic spectrum: it fails
      co-homomorphism monotonicity (phi_1(Cbar7)=11.9879 > phi_1(C5)=7.4721
      although Cbar7 <= C5). It also lies far above vartheta(C7):
      min_{p>=1} phi_p(C7) = phi_1(C7) = 10.20775... > vartheta(C7). Thus the
      whole unitarily-invariant operator-space family is a kill;
  (D) tests the naive "flat vs contracting" interpolation between the
      Lovasz theta point and the fractional-clique-cover point
          phi_t(G) = theta(G)^{1-t} * chi_bar_f(G)^t,   t in [0,1],
      which is a valid family in Delta(G,<=). Every t > 0 raises C7 above theta,
      so the naive contraction direction fails.

Everything is exact floating point / SDP numerics; no claim of a new
Theta(C7) bound is made. Emits a JSON report on stdout.
"""
from __future__ import annotations

import json
import math

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

# ----------------------------------------------------------------------------
# exact constants
# ----------------------------------------------------------------------------
COS_PI_7 = math.cos(math.pi / 7.0)
VARTHETA_C7 = 7.0 * COS_PI_7 / (1.0 + COS_PI_7)
VARTHETA_CBAR7 = 1.0 + 1.0 / COS_PI_7  # == 7 / vartheta(C7)
SQRT5 = math.sqrt(5.0)
CHI_F_C5 = 2.5
CHI_F_C7 = 3.5
CHI_F_CBAR7 = 7.0 / 3.0


def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=float)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1.0
    return A


def complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return np.ones((n, n), dtype=float) - np.eye(n, dtype=float) - A


def theta_sdp(A: np.ndarray) -> float:
    """Lovasz theta: max <J,X> s.t. Tr X = 1, X_ij = 0 on edges, X >= 0."""
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] > 0:
                cons.append(X[i, j] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver="CLARABEL")
    return float(prob.value)


def schatten_p(N: np.ndarray, p: float) -> float:
    """phi_p = ||N||_{S_p}^p = sum_i |lambda_i|^p (N symmetric)."""
    ev = np.linalg.eigvalsh(N)
    return float(np.sum(np.abs(ev) ** p))


def schatten_norm_p(N: np.ndarray, p: float) -> float:
    ev = np.linalg.eigvalsh(N)
    return float(np.sum(np.abs(ev) ** p) ** (1.0 / p))


def nuclear_norm(N: np.ndarray) -> float:
    return float(np.sum(np.abs(np.linalg.eigvalsh(N))))


def main() -> int:
    A5, A7, Ab7 = cycle(5), cycle(7), complement(cycle(7))
    N5, N7, Nb7 = np.eye(5) + A5, np.eye(7) + A7, np.eye(7) + Ab7

    report: dict = {}

    # (A) gate constants and theta values -------------------------------------
    th5 = theta_sdp(A5)
    th7 = theta_sdp(A7)
    thb7 = theta_sdp(Ab7)
    report["A_gate_constants"] = {
        "vartheta_C7_closed_form": VARTHETA_C7,
        "vartheta_C7_gate": 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0)),
        "vartheta_Cbar7_threshold_1_plus_sec": VARTHETA_CBAR7,
        "vartheta_Cbar7_threshold_7_over_theta": 7.0 / VARTHETA_C7,
        "sqrt5": SQRT5,
        "theta_C5_sdp": th5,
        "theta_C7_sdp": th7,
        "theta_Cbar7_sdp": thb7,
        "residual_theta_C5_minus_sqrt5": th5 - SQRT5,
        "residual_theta_C7_minus_closed": th7 - VARTHETA_C7,
        "residual_theta_Cbar7_minus_closed": thb7 - VARTHETA_CBAR7,
        "product_theta_C7_theta_Cbar7": th7 * thb7,
    }

    # eigenvalues of N = I + A for the operator-space table
    ev = {
        "C5_N_eigs": sorted(float(x) for x in np.linalg.eigvalsh(N5)),
        "C7_N_eigs": sorted(float(x) for x in np.linalg.eigvalsh(N7)),
        "Cbar7_N_eigs": sorted(float(x) for x in np.linalg.eigvalsh(Nb7)),
    }
    report["A_spectra_N"] = ev

    # (B) Vrana wedge ---------------------------------------------------------
    # Record-code lower bounds on phi(C7): alpha(C7^d) >= M_d implies
    # phi(C7) >= M_d^(1/d) for every phi in Delta(G,<=).
    records = {4: 108, 5: 367, 6: 1109, 7: 3686}
    lb_per_d = {str(d): float(m ** (1.0 / d)) for d, m in records.items()}
    alpha_lb = max(lb_per_d.values())
    # LP in log coordinates u_G = log phi(G): minimize u_C7 subject to the
    # necessary single-copy and strong-product constraints.
    # variables: u_C5, u_C7, u_Cbar7
    c = np.array([0.0, 1.0, 0.0])
    A_ub = []
    b_ub = []
    # u_Cbar7 <= u_C5 <= u_C7   (co-homomorphisms Cbar7 <= C5 <= C7)
    A_ub.append([-1.0, 0.0, 1.0])
    b_ub.append(0.0)  # u_Cbar7 - u_C5 <= 0
    A_ub.append([0.0, -1.0, 1.0])
    b_ub.append(0.0)  # u_C5 - u_C7 <= 0
    # u_Cbar7 + u_C7 >= log 7  -> -u_Cbar7 - u_C7 <= -log 7
    A_ub.append([0.0, -1.0, -1.0])
    b_ub.append(-math.log(7.0))
    # u_C5 >= log sqrt5 -> -u_C5 <= -log sqrt5
    A_ub.append([-1.0, 0.0, 0.0])
    b_ub.append(-math.log(SQRT5))
    # u_C7 >= (1/d) log M_d for each record d
    for d, m in records.items():
        A_ub.append([0.0, -1.0, 0.0])
        b_ub.append(-(math.log(m) / d))
    # upper constraints from known valid points (theta, fractional cover):
    # u_C7 <= log theta(C7), u_C5 <= log 2.5, u_Cbar7 <= log(7/3)
    A_ub.append([0.0, 1.0, 0.0])
    b_ub.append(math.log(VARTHETA_C7))
    A_ub.append([1.0, 0.0, 0.0])
    b_ub.append(math.log(CHI_F_C5))
    A_ub.append([0.0, 0.0, 1.0])
    b_ub.append(math.log(CHI_F_CBAR7))
    # variables also >= lower fixed by LP; bounds free with explicit lower
    bounds = [(-5.0, 5.0)] * 3
    res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=bounds, method="highs")
    lp_x = None
    if res.success:
        lp_x = {
            "phi_C5": float(math.exp(res.x[0])),
            "phi_C7": float(math.exp(res.x[1])),
            "phi_Cbar7": float(math.exp(res.x[2])),
        }
    wedge = {
        "record_codes_M_d": {str(d): m for d, m in records.items()},
        "record_lower_bounds_phi_C7": lb_per_d,
        "alpha_lb_phi_C7": float(alpha_lb),
        "lp_success": bool(res.success),
        "lp_status": int(res.status) if hasattr(res, "status") else None,
        "lp_min_phi_C7_corner": lp_x,
        "open_window_for_phi_C7": [float(alpha_lb), float(VARTHETA_C7)],
        "open_window_for_phi_Cbar7": [float(VARTHETA_CBAR7), float(CHI_F_CBAR7)],
        "complement_squeeze_intervals": {
            "at_phi_C7_3.29000": [
                float(7.0 / 3.29),
                float(min(CHI_F_CBAR7, 2.5)),
            ],
            "at_phi_C7_3.25884": [
                float(7.0 / 3.25884),
                float(min(CHI_F_CBAR7, 2.5)),
            ],
            "at_phi_C7_alpha_lb": [
                float(min(SQRT5, 7.0 / alpha_lb)),
                float(min(CHI_F_CBAR7, 2.5)),
            ],
            "upper_bound_chi_f_Cbar7": CHI_F_CBAR7,
            "upper_bound_C5_chi_f": CHI_F_C5,
        },
        "note": "The LP is feasible with phi(C7) < vartheta(C7); hence the finite minimal-poset constraints alone do not exclude an asymmetric point.",
    }
    report["B_vrana_wedge"] = wedge

    # (C) Schatten-p family ---------------------------------------------------
    p_grid = [1.0, 1.05, 1.1, 1.2, 1.5, 2.0, 3.0, 4.0, 6.0]
    sch = {}
    for name, M in (("C5", N5), ("C7", N7), ("Cbar7", Nb7)):
        vals = {str(p): schatten_p(M, p) for p in p_grid}
        sch[name] = vals
    c7_vals = list(sch["C7"].values())
    cb7_vals = list(sch["Cbar7"].values())
    c5_vals = list(sch["C5"].values())

    def derivative(N: np.ndarray, p: float) -> float:
        vals = np.abs(np.linalg.eigvalsh(N))
        return float(np.sum(np.where(vals > 0, vals**p * np.log(np.maximum(vals, 1e-300)), 0.0)))

    deriv_c7 = {str(p): derivative(N7, p) for p in p_grid}
    report["C_schatten_p"] = {
        "definition": "phi_p(G)=||I+A_G||_{S_p}^p=sum_i |lambda_i(I+A_G)|^p",
        "p_grid": p_grid,
        "phi_p_C5": sch["C5"],
        "phi_p_C7": sch["C7"],
        "phi_p_Cbar7": sch["Cbar7"],
        "derivative_d_dp_phi_p_C7": deriv_c7,
        "derivative_positive_on_p_grid": bool(all(v > 0 for v in deriv_c7.values())),
        "strict_increase_pairing_witness": {
            "explanation": "For p>=1, d/dp phi_p(C7) > 0 termwise: the decreasing terms |lambda|<1 are dominated by larger terms with |mu|/|lambda|>1 and log|mu|>|log|lambda||.",
            "pairs": [
                {"small": 0.8019377358048381, "large": 2.246979603717467, "ratio": 2.246979603717467 / 0.8019377358048381, "logs": [math.log(2.246979603717467), -math.log(0.8019377358048381)]},
                {"small": 0.5549581320873712, "large": 3.0, "ratio": 3.0 / 0.5549581320873712, "logs": [math.log(3.0), -math.log(0.5549581320873712)]},
            ],
        },
        "min_over_p_ge_1_C7": float(min(c7_vals)),
        "argmin_p_C7": float(p_grid[int(np.argmin(c7_vals))]),
        "min_over_p_ge_1_C5": float(min(c5_vals)),
        "min_over_p_ge_1_Cbar7": float(min(cb7_vals)),
        "theta_C7": float(VARTHETA_C7),
        "C7_excess_over_theta_at_p1": float(nuclear_norm(N7) - VARTHETA_C7),
        "gate3_C7_fails_for_all_p_grid": bool(all(v >= VARTHETA_C7 for v in c7_vals)),
        "Cbar7_above_theta_threshold_all_p_grid": bool(all(v > VARTHETA_CBAR7 for v in cb7_vals)),
        "C5_above_sqrt5_all_p_grid": bool(all(v >= SQRT5 for v in c5_vals)),
        "validity_witness": "phi_p(Kbar_m)=m, phi_p(G boxtimes H)=phi_p(G)phi_p(H), and phi_p(G)>=alpha(G) via P_I^T N P_I=I_|I| plus Fan compression monotonicity for p>=1.",
        "co_homomorphism_monotonicity": {
            "holds": False,
            "witness": "Cbar7 <= C5 in the co-homomorphism order, but phi_1(Cbar7)=11.987918415 > phi_1(C5)=7.472135955; likewise phi_p(Cbar7)>phi_p(C5) on the whole p-grid.",
            "phi_1_C5": nuclear_norm(N5),
            "phi_1_Cbar7": nuclear_norm(Nb7),
            "consequence": "phi_p is NOT a point of Vrana's asymptotic spectrum Delta(G,<=); it is only a normalized strong-product-multiplicative alpha-upper-bound functional. Gate v6 rejects the p=1 candidate on gate0.monotonicity.Cbar7_le_C5 in addition to gate3.C7_below_vartheta.",
        },
        "in_vrana_delta": False,
        "limit_p_to_infinity": "phi_p(G) -> infinity for every graph with spectral radius of N(G) > 1; phi_p > 1 terms dominate.",
    }

    # (D) flat-vs-contracting interpolation theta <-> fractional clique cover --
    ts = [0.0, 0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 1.0]
    interp = []
    for t in ts:
        c5 = (SQRT5 ** (1 - t)) * (CHI_F_C5**t)
        c7 = (VARTHETA_C7 ** (1 - t)) * (CHI_F_C7**t)
        cb7 = (VARTHETA_CBAR7 ** (1 - t)) * (CHI_F_CBAR7**t)
        interp.append(
            {
                "t": t,
                "phi_C5": c5,
                "phi_C7": c7,
                "phi_Cbar7": cb7,
                "product_C7_Cbar7": c7 * cb7,
                "gate3_C7_below_theta": bool(c7 < VARTHETA_C7),
                "gate2_C5_ge_sqrt5": bool(c5 >= SQRT5),
                "gate3_Cbar7_above_threshold": bool(cb7 > VARTHETA_CBAR7),
            }
        )
    dlog_C7 = math.log(CHI_F_C7 / VARTHETA_C7)
    dlog_Cbar7 = math.log(CHI_F_CBAR7 / VARTHETA_CBAR7)
    report["D_flat_contracting_interpolation"] = {
        "family": "phi_t(G) = theta(G)^(1-t) * chi_bar_f(G)^t; product of spectral points is a spectral point",
        "values_at_t": interp,
        "derivative_log_phi_C7_at_0": dlog_C7,
        "derivative_log_phi_Cbar7_at_0": dlog_Cbar7,
        "C7_strictly_increases_for_all_t_gt_0": bool(dlog_C7 > 0),
        "Cbar7_strictly_increases_for_all_t_gt_0": bool(dlog_Cbar7 > 0),
        "verdict": "Every non-zero contraction from the Lovasz theta point toward the fractional-clique-cover point raises phi(C7); the naive flat-vs-contracting direction fails the gate.",
    }

    # (E) exact P6 -> uniform curvature jumps under theta ---------------------
    log2 = lambda x: math.log(x, 2.0)
    jumps = {
        "F_theta_P6_C7_bits": log2(3.0),
        "F_theta_P6_Cbar7_bits": log2(2.0),
        "F_theta_uniform_C7_bits": log2(VARTHETA_C7),
        "F_theta_uniform_Cbar7_bits": log2(VARTHETA_CBAR7),
        "jump_C7_bits": log2(VARTHETA_C7) - log2(3.0),
        "jump_Cbar7_bits": log2(VARTHETA_CBAR7) - log2(2.0),
        "jump_sum_bits": log2(VARTHETA_C7) - log2(3.0) + log2(VARTHETA_CBAR7) - log2(2.0),
        "log2_7_over_6": log2(7.0 / 6.0),
    }
    report["E_theta_curvature"] = jumps

    # (G) zero-shared-code check of p1c-w2's Schatten-ratio gate loophole ------
    # Psi_{p,q}(G) = (||I+A_G||_{S_p} / ||I+A_G||_{S_q})^{pq/(q-p)}.
    # It is normalized on Kbar_m and exactly multiplicative under Kronecker
    # products, but it is NOT monotone under induced subgraphs / not >= alpha.
    p_loop, q_loop = 1.0708, 200.0

    def psi_ratio(Nmat: np.ndarray, p: float, q: float) -> float:
        return (schatten_norm_p(Nmat, p) / schatten_norm_p(Nmat, q)) ** (p * q / (q - p))

    loop_values = {
        "Kbar_2": psi_ratio(np.eye(2), p_loop, q_loop),
        "Kbar_3": psi_ratio(np.eye(3), p_loop, q_loop),
        "Kbar_4": psi_ratio(np.eye(4), p_loop, q_loop),
        "C5": psi_ratio(N5, p_loop, q_loop),
        "C7": psi_ratio(N7, p_loop, q_loop),
        "Cbar7": psi_ratio(Nb7, p_loop, q_loop),
        "C5_sq": psi_ratio(np.kron(N5, N5), p_loop, q_loop),
        "C7_sq": psi_ratio(np.kron(N7, N7), p_loop, q_loop),
        "C7_x_Cbar7": psi_ratio(np.kron(N7, Nb7), p_loop, q_loop),
    }
    # K2 disjoint union K1: N = blockdiag([[1,1],[1,1]], [1]), alpha = 2
    N_K2_K1 = np.array([[1.0, 1.0, 0.0], [1.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
    # K3 disjoint union K1: alpha = 3
    N_K3_K1 = np.diag([1.0, 1.0, 1.0, 1.0]) + np.array(
        [[0.0, 1.0, 1.0, 0.0], [1.0, 0.0, 1.0, 0.0], [1.0, 1.0, 0.0, 0.0], [0.0, 0.0, 0.0, 0.0]]
    )
    lit_gate_pass = bool(
        all(loop_values[f"Kbar_{m}"] >= m - 1e-12 for m in (2, 3, 4))
        and loop_values["C5_sq"] <= loop_values["C5"] ** 2 + 1e-12
        and loop_values["C7_sq"] <= loop_values["C7"] ** 2 + 1e-12
        and loop_values["C7_x_Cbar7"] <= loop_values["C7"] * loop_values["Cbar7"] + 1e-12
        and loop_values["C5"] >= SQRT5 - 1e-12
        and loop_values["C7"] < VARTHETA_C7
        and loop_values["Cbar7"] > VARTHETA_CBAR7
        and loop_values["C7"] * loop_values["Cbar7"] >= 7.0 - 1e-9
    )
    # Gate v4/v5 alpha anchors: P3, C4, P6, C9, Petersen (alpha = 2,2,3,4,4)
    def _petersen() -> np.ndarray:
        verts = [(i, j) for i in range(5) for j in range(i + 1, 5)]
        Ap = np.zeros((10, 10), dtype=float)
        for a in range(10):
            for b in range(a + 1, 10):
                if set(verts[a]).isdisjoint(verts[b]):
                    Ap[a, b] = Ap[b, a] = 1.0
        return Ap

    def _path(n: int) -> np.ndarray:
        Ap = np.zeros((n, n), dtype=float)
        for i in range(n - 1):
            Ap[i, i + 1] = Ap[i + 1, i] = 1.0
        return Ap

    def _cycle(n: int) -> np.ndarray:
        Ad = np.zeros((n, n), dtype=float)
        for i in range(n):
            Ad[i, (i + 1) % n] = Ad[(i + 1) % n, i] = 1.0
        return Ad

    extra_alpha = {
        "P3": (2.0, np.eye(3) + _path(3)),
        "C4": (2.0, np.eye(4) + _cycle(4)),
        "P6": (3.0, np.eye(6) + _path(6)),
        "C9": (4.0, np.eye(9) + _cycle(9)),
        "Pet": (4.0, np.eye(10) + _petersen()),
    }
    v4v5_checks = {}
    for key, (al, M) in extra_alpha.items():
        val = psi_ratio(M, p_loop, q_loop)
        v4v5_checks[key] = {
            "Psi": val,
            "alpha_lower_bound": al,
            "passes_alpha_anchor": bool(val >= al - 1e-12),
        }
    report["G_schatten_ratio_gate_loophole"] = {
        "parameters_p_q": [p_loop, q_loop],
        "definition": "Psi_{p,q}(G)=(||I+A_G||_{S_p}/||I+A_G||_{S_q})^{pq/(q-p)}",
        "nine_gate_values": loop_values,
        "passes_literal_species2_gate": lit_gate_pass,
        "gate_v4_v5_alpha_anchors": v4v5_checks,
        "gate_v4_kills_loophole": bool(not all(x["passes_alpha_anchor"] for x in v4v5_checks.values())),
        "falsifier_K2_disjoint_K1": {
            "alpha": 2,
            "Psi": psi_ratio(N_K2_K1, p_loop, q_loop),
            "deficit_alpha_minus_Psi": 2.0 - psi_ratio(N_K2_K1, p_loop, q_loop),
        },
        "falsifier_K3_disjoint_K1": {
            "alpha": 3,
            "Psi": psi_ratio(N_K3_K1, p_loop, q_loop),
            "deficit_alpha_minus_Psi": 3.0 - psi_ratio(N_K3_K1, p_loop, q_loop),
        },
        "verdict": "Gate-loophole candidate: passes every literal Species-2 verifier check but fails the Vrana axiom phi(G)>=alpha(G) on K2 disjoint K1; it is not a true graph spectral point and is retained as a kill, not a survivor.",
    }

    # (F) structural verdicts -------------------------------------------------
    report["F_verdict"] = {
        "primary_source": "The Nov 2026 Euclid preprint (Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors) proves existence of Euclidean spectral flats over every field (thm:flats) and Euclidean prices (thm:main); the VP=VNP preprint contains no 'flat/contracting spectral point' dichotomy. No verified 'flat-vs-contracting spectral point dichotomy' exists in those primary texts.",
        "graph_analogue": "No faithful graph-spectrum analogue of the Euclidean spectral flat is established; the naive interpolation test above fails (every contraction toward fractional clique cover raises C7).",
        "survivors": "none; all operator-space / Schatten / interpolation directions tested here are kills or obstructions.",
    }
    print(json.dumps(report, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
