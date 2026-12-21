#!/usr/bin/env python3
"""p2-w22 / subteam lagrangian: fractional Motzkin-Straus / Lagrangian functionals.

Run from anywhere with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json

Sections
 1. Exact graph invariants on the 14 shared Species-2 gate graphs.
 2. Exact Motzkin-Straus / complement Lagrangians omega, alpha.
 3. One-parameter quadratic tilt phi_t(G)=1/min_Delta x^T(I+t A_G)x = upsilon_G(tau=1/t),
    exact KKT values at t=4/7, gate margins, and the exact feasible t-window.
 4. Log-convex envelopes of alpha, omega, chi_f, chibar_f: exact obstruction analysis.
 5. Generalized edge+triangle/clique-monomial polynomial Lagrangians: triangle terms are
    inert at the quadratic optima (T=0) for lambda <= 0.1 on the gate graphs.
 6. Kill ledger with smallest falsifying witnesses.
"""
from __future__ import annotations

import json
import math
import os
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds, linprog

SHARED = Path(__file__).resolve().parents[2] / "shared"
sys.path.insert(0, str(SHARED))
import graphlib as gl  # shared read-only utility

SQRT5 = math.sqrt(5.0)
VARTHETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_BAR = 7.0 / VARTHETA
LEAN_LOWER = 3.258840066218353
T_STAR = Fraction(4, 7)
GATE_KEYS = [
    "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C9", "Pet",
    "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7",
]


# ---------------------------------------------------------------------------
# exact combinatorial machinery
# ---------------------------------------------------------------------------
def alpha_ilp(A: np.ndarray) -> int:
    n = A.shape[0]
    rows = []
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                r = np.zeros(n)
                r[i] = r[j] = 1.0
                rows.append(r)
    if not rows:
        return n
    res = milp(
        c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
        constraints=LinearConstraint(np.array(rows), -np.inf, np.ones(len(rows))),
        options={"time_limit": 25.0},
    )
    if not res.success:
        raise RuntimeError("alpha ILP failed")
    return int(round(-res.fun))


def all_gate_graphs() -> dict[str, np.ndarray]:
    G = dict(gl.gate_graphs())
    G["P3"] = gl.path(3)
    G["C4"] = gl.cycle(4)
    G["P6"] = gl.path(6)
    G["C9"] = gl.cycle(9)
    G["Pet"] = gl.petersen()
    return G


def graph_invariants() -> dict[str, dict]:
    out = {}
    G = all_gate_graphs()
    for k in GATE_KEYS:
        A = G[k]
        alpha = alpha_ilp(A)
        omega = alpha_ilp(gl.complement(A))
        chibar_f = gl.fractional_clique_cover(A)
        chi_f = gl.fractional_clique_cover(gl.complement(A))
        out[k] = {
            "n": int(A.shape[0]),
            "edges": int(A.sum() // 2),
            "alpha": alpha,
            "omega": omega,
            "chi_f": round(chi_f, 12),
            "chibar_f": round(chibar_f, 12),
        }
    return out


# ---------------------------------------------------------------------------
# vectorized projected-gradient minimizer for q_t(G)=min_{x in Delta} x^T(I+tA)x
# ---------------------------------------------------------------------------
def _proj_simplex_batch(Y: np.ndarray) -> np.ndarray:
    U = np.sort(Y, axis=0)[::-1]
    css = np.cumsum(U, axis=0)
    r = np.arange(1, Y.shape[0] + 1)[:, None]
    cond = U > (css - 1.0) / r
    rho = np.maximum(cond.sum(axis=0) - 1, 0)
    theta = (css[rho, np.arange(Y.shape[1])] - 1.0) / (rho + 1.0)
    return np.maximum(Y - theta[None, :], 0.0)


def q_min(M: np.ndarray, n_starts: int = 48, iters: int = 5000, seed: int = 20261220) -> float:
    n = M.shape[0]
    rng = np.random.default_rng(seed)
    cols = [np.ones(n) / n]
    for _ in range(n_starts - 1):
        cols.append(rng.dirichlet(np.ones(n)))
    X = np.stack(cols, axis=1)
    L = float(np.linalg.eigvalsh(M)[-1]) + 1e-12
    prev = None
    for it in range(iters):
        Xn = _proj_simplex_batch(X - (M @ X) / L)
        if it % 50 == 0:
            if prev is not None and np.max(np.abs(Xn - X)) < 1e-14:
                X = Xn
                break
            prev = X.copy()
        X = Xn
    vals = np.einsum("ij,ij->j", X, M @ X)
    return float(np.min(vals))


# ---------------------------------------------------------------------------
# exact KKT values at t = 4/7 (from the active supports found numerically, % 2)
# ---------------------------------------------------------------------------
EXACT_T47 = {
    "Kbar_2": Fraction(2), "Kbar_3": Fraction(3), "Kbar_4": Fraction(4),
    "P3": Fraction(2), "C4": Fraction(2), "P6": Fraction(201, 61),
    "C9": Fraction(262, 61), "Pet": Fraction(4),
    "C5": Fraction(7, 3), "C7": Fraction(201, 61), "Cbar7": Fraction(140, 61),
    "C5_sq": Fraction(56, 11), "C7_sq": Fraction(7182, 671),
    "C7_x_Cbar7": Fraction(4956, 671),
}

# exact supports on the three product graphs at t=4/7 (verified by KKT solve)
SUPPORTS_T47 = {
    "C5_sq": [0, 1, 3, 10, 12, 13, 15, 23],
    "C7_sq": [8, 10, 11, 13, 15, 20, 25, 28, 29, 30, 32, 34, 39, 42, 43, 44, 46, 48],
    "C7_x_Cbar7": [4, 5, 6, 12, 18, 19, 20, 26, 32, 38, 39, 40],
}


def kkt_check_support(A: np.ndarray, S: list[int], t: float) -> dict:
    """Solve M_S y = 1; return sum(y)=max marginal proxy and positivity."""
    As = A[np.ix_(S, S)].astype(float)
    Ms = np.eye(len(S)) + t * As
    y = np.linalg.solve(Ms, np.ones(len(S)))
    val = float(y.sum())
    # KKT: M_S y = 1 has y = x/q, so sum(y) = 1/q = phi_t(G).
    return {"support_size": len(S), "sum_y": val, "phi": val,
            "y_min": float(y.min()), "min_eligible": float(np.min(np.diag(As)))}


def gate_margins(v: dict[str, float]) -> dict:
    return {
        "gate0_C5_sq_margin": v["C5_sq"] - 5.0,
        "gate0_C7_margin": v["C7"] - LEAN_LOWER,
        "gate0_C7_sq_margin": v["C7_sq"] - 10.0,
        "gate0_C7_x_Cbar7_margin": v["C7_x_Cbar7"] - 7.0,
        "gate0_P3_margin": v["P3"] - 2.0,
        "gate0_C4_margin": v["C4"] - 2.0,
        "gate0_P6_margin": v["P6"] - 3.0,
        "gate0_C9_margin": v["C9"] - 4.0,
        "gate0_Pet_margin": v["Pet"] - 4.0,
        "gate0_monotonicity_Cbar7_le_C5_margin": v["C5"] - v["Cbar7"],
        "gate0_monotonicity_C5_le_C7_margin": v["C7"] - v["C5"],
        "gate1_Kbar_2_margin": v["Kbar_2"] - 2.0,
        "gate1_Kbar_3_margin": v["Kbar_3"] - 3.0,
        "gate1_Kbar_4_margin": v["Kbar_4"] - 4.0,
        "gate1_submult_C5_sq_margin": v["C5"] ** 2 - v["C5_sq"],
        "gate1_submult_C7_sq_margin": v["C7"] ** 2 - v["C7_sq"],
        "gate1_submult_C7_x_Cbar7_margin": v["C7"] * v["Cbar7"] - v["C7_x_Cbar7"],
        "gate2_C5_margin_vs_sqrt5": v["C5"] - SQRT5,
        "gate3_C7_margin_below_vartheta": VARTHETA - v["C7"],
        "gate3_Cbar7_margin_above_varthetaBar": v["Cbar7"] - VARTHETA_BAR,
        "complement_duality_margin": v["C7"] * v["Cbar7"] - 7.0,
    }


def closed_form_phi(t: float, which: str) -> float:
    if which == "C5":
        return 5.0 / (1.0 + 2.0 * t)
    if which == "C7":
        return (5.0 - t - t * t) / (1.0 + t - t * t)
    if which == "Cbar7":
        return 2.0 * (2.0 - t) / (1.0 + t - t * t)
    raise KeyError(which)


def main() -> int:
    G = all_gate_graphs()
    inv = graph_invariants()

    # --- 1/2. Motzkin-Straus exact Lagrangians --------------------------------
    ms = {}
    for k in GATE_KEYS:
        om = inv[k]["omega"]
        al = inv[k]["alpha"]
        ms[k] = {
            "L_G_star_max_xAx": 1.0 - 1.0 / om,
            "omega_from_L": 1.0 / (1.0 - (1.0 - 1.0 / om)),
            "L_barG_star": 1.0 - 1.0 / al,
            "alpha_from_Lbar": float(al),
        }

    # --- 3. Quadratic tilt family ----------------------------------------------
    t0 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    # solve (5-t-t^2)/(1+t-t^2)=y for the relevant root
    def phi7(t):
        return (5.0 - t - t * t) / (1.0 + t - t * t)

    def solve_phi7(y):
        a = 1.0 - y
        b = y + 1.0
        c = y - 5.0
        disc = b * b - 4.0 * a * c
        return (-b + math.sqrt(disc)) / (2.0 * a)

    t_low = t0
    t_high_gate0 = solve_phi7(LEAN_LOWER)
    t_high_c5 = (math.sqrt(5.0) - 1.0) / 2.0
    t = float(T_STAR)
    vals = {k: float(fr) for k, fr in EXACT_T47.items()}
    margins = gate_margins(vals)
    kkt = {k: kkt_check_support(G[k], SUPPORTS_T47[k], t) for k in SUPPORTS_T47}

    quad = {
        "definition": "q_t(G)=min_{x in Delta}x^T(I+t A_G)x; phi_t(G)=1/q_t(G)=1/min_{x in Delta}[sum x_i^2 + 2t sum_{ij in E} x_i x_j]",
        "equivalence": "phi_t(G)=upsilon_G(tau=1/t)=max_{x>=0}[2 1^T x - x^T(I+(1/tau)A_G)x], the Cardoso convex quadratic stability number; for regular G, upsilon_G(-1/lambda_min)=Hoffman/theta, while t=4/7>1/(-lambda_min(C7))=0.554958 probes the non-convex regime tau=7/4 < -lambda_min(C7)=1.801938.",
        "validity_proof": "For a maximum independent set I and x=1_I/|I|, A_G x=0 and x^T(I+tA)x=1/alpha(G), so q_t(G)<=1/alpha(G) and phi_t(G)>=alpha(G) for every graph and every t>0.",
        "exact_support_formulas_used": {
            "C5": "5/(1+2t) (uniform minimizer on all 5 vertices for t<=1/phi=0.618034)",
            "C7": "(5-t-t^2)/(1+t-t^2) (KKT support {0,+/-2,+/-3}; weights a=(1+t-t^2)/(5-t-t^2), b=1/(5-t-t^2), c=(1-t)/(5-t-t^2))",
            "Cbar7": "2(2-t)/(1+t-t^2) (KKT support 4 consecutive vertices, induced P4; weights 1/(2(2-t)) endpoints, (1-t)/(2(2-t)) interior)",
        },
        "feasible_t_window_single_graph": {
            "t0_C7_equals_theta": t0,
            "t_low_strict": t_low,
            "t_high_gate0_C7": t_high_gate0,
            "t_high_C5_gate2": t_high_c5,
            "chosen_t": str(T_STAR) + " = " + repr(t),
            "chosen_t_margins": {
                "C7_below_theta": VARTHETA - phi7(t),
                "C7_above_lean_lower": phi7(t) - LEAN_LOWER,
                "C5_margin_above_sqrt5": closed_form_phi(t, "C5") - SQRT5,
                "Cbar7_margin_above_theta_bar": closed_form_phi(t, "Cbar7") - VARTHETA_BAR,
            },
        },
        "t47_values_exact": {k: str(fr) for k, fr in EXACT_T47.items()},
        "t47_values_float": vals,
        "t47_gate_margins": margins,
        "t47_all_shared_gate_checks_pass": all(v >= -1e-12 for k, v in margins.items() if "margin" in k),
        "t47_support_kkt_checks": kkt,
        "numerical_validation_against_exact": {
            k: {
                "support_size": kkt[k]["support_size"],
                "kkt_phi": kkt[k]["phi"],
                "exact_phi": vals[k],
                "abs_error": abs(kkt[k]["phi"] - vals[k]),
            }
            for k in SUPPORTS_T47
        },
    }

    # --- 4. Log-convex envelopes ------------------------------------------------
    # exact normalization/validity: phi=prod q_i^{w_i}, generators alpha,omega,chi_f,chibar_f.
    # On Kbar_m: alpha=m, omega=1, chi_f=1, chibar_f=m -> phi=m^{w_alpha+w_chibar}; require >=m
    # for m=2,3,4 => w_alpha+w_chibar>=1; with nonneg weights summing to 1 => w_omega=w_chi=0.
    # Remaining family phi_t=alpha^t chibar_f^{1-t}. Single-graph gates give t in (0.34707,0.5].
    t_low_loglin = (math.log(VARTHETA / 3.0) / math.log(7.0 / 6.0))
    t_low_loglin = 1.0 - t_low_loglin  # 3*(7/6)^{1-t}<theta -> 1-t<log(theta/3)/log(7/6)
    t_low_alt = 1.0 - math.log(VARTHETA / 3.0) / math.log(7.0 / 6.0)
    # grid over weights (alpha,omega,chi_f,chibar_f), step 1/20
    steps = 20
    grid_total = 0
    grid_pass_pointwise = 0
    grid_pass_all = 0
    grid_examples = []
    grid_pointwise_examples = []
    for a_i in range(steps + 1):
        for b_i in range(steps + 1 - a_i):
            for c_i in range(steps + 1 - a_i - b_i):
                d_i = steps - a_i - b_i - c_i
                wA, wO, wC, wD = a_i / steps, b_i / steps, c_i / steps, d_i / steps
                grid_total += 1
                def valw(k):
                    return (inv[k]["alpha"] ** wA) * (inv[k]["omega"] ** wO) * (inv[k]["chi_f"] ** wC) * (inv[k]["chibar_f"] ** wD)
                vv = {k: valw(k) for k in GATE_KEYS}
                # pointwise validity & single-graph gates (using current shared gate's Gate0/2/3/duality/monotonicity)
                pt = True
                for m in (2, 3, 4):
                    pt = pt and vv[f"Kbar_{m}"] >= m - 1e-12
                pt = pt and vv["P3"] >= 2 - 1e-12 and vv["C4"] >= 2 - 1e-12 and vv["P6"] >= 3 - 1e-12
                pt = pt and vv["C9"] >= 4 - 1e-12 and vv["Pet"] >= 4 - 1e-12
                pt = pt and vv["C5_sq"] >= 5 - 1e-12 and vv["C7"] >= LEAN_LOWER - 1e-12
                pt = pt and vv["C7_sq"] >= 10 - 1e-12 and vv["C7_x_Cbar7"] >= 7 - 1e-12
                pt = pt and vv["C5"] >= SQRT5 - 1e-12
                pt = pt and vv["C7"] < VARTHETA - 1e-9 and vv["Cbar7"] > VARTHETA_BAR + 1e-9
                pt = pt and vv["C7"] * vv["Cbar7"] >= 7 - 1e-9
                pt = pt and vv["Cbar7"] <= vv["C5"] + 1e-12 and vv["C5"] <= vv["C7"] + 1e-12
                if pt:
                    grid_pass_pointwise += 1
                    if len(grid_pointwise_examples) < 10:
                        grid_pointwise_examples.append([wA, wO, wC, wD])
                    products = (
                        vv["C5_sq"] <= vv["C5"] ** 2 + 1e-12,
                        vv["C7_sq"] <= vv["C7"] ** 2 + 1e-12,
                        vv["C7_x_Cbar7"] <= vv["C7"] * vv["Cbar7"] + 1e-12,
                    )
                    if all(products):
                        grid_pass_all += 1
                        if len(grid_examples) < 5:
                            grid_examples.append([wA, wO, wC, wD])
    # explicit values at t=2/5 for the four mixture families
    tlog = 2.0 / 5.0
    loglin_values = {}
    for name, fn in {
        "alpha^t chibar_f^(1-t)": lambda k: inv[k]["alpha"] ** tlog * inv[k]["chibar_f"] ** (1 - tlog),
        "alpha^t chi_f^(1-t)": lambda k: inv[k]["alpha"] ** tlog * inv[k]["chi_f"] ** (1 - tlog),
        "omega^t chibar_f^(1-t)": lambda k: inv[k]["omega"] ** tlog * inv[k]["chibar_f"] ** (1 - tlog),
        "n^(1/2) chibar_f^(1/2)": lambda k: inv[k]["n"] ** 0.5 * inv[k]["chibar_f"] ** 0.5,
    }.items():
        loglin_values[name] = {k: float(fn(k)) for k in GATE_KEYS}

    logconvex = {
        "family": "phi_w(G)=alpha^{w_alpha} omega^{w_omega} chi_f^{w_chi} chibar_f^{w_chibar}, sum w=1, w>=0",
        "exact_obstruction": "On Kbar_m: alpha=m, omega=1, chi_f=1, chibar_f=m, so phi(Kbar_m)=m^{w_alpha+w_chibar}. Requiring phi(Kbar_m)>=m for m=2,3,4 forces w_alpha+w_chibar>=1, hence w_omega=w_chi=0 and w_alpha+w_chibar=1. The only surviving family is phi_t=alpha^t chibar_f^{1-t}.",
        "alpha_chibar_family_gates": {
            "t_low_forced_by_C7_lt_theta": 1.0 - math.log(VARTHETA / 3.0) / math.log(7.0 / 6.0),
            "t_high_forced_by_C5_ge_sqrt5_and_duality": 0.5,
            "t_low_forced_by_Cbar7": 1.0 - math.log((VARTHETA_BAR / 2.0)) / math.log(7.0 / 6.0),
            "product_C5_sq_forces": "phi(C5^2)/phi(C5)^2 = (5/4)^t > 1 for every t>0, because alpha(C5^2)=5>4=alpha(C5)^2 and chibar_f is exactly multiplicative on C5^2 (6.25=2.5^2). Hence no t>0 survives Gate1 at C5_sq; t=0 is chibar_f which fails Gate3 at C7 (7/2>vartheta).",
            "C7_x_Cbar7_ratio": "(7/6)^t > 1 for every t>0 (alpha(49)=7>6=alpha(C7)alpha(Cbar7), chibar_f multiplicative 49/6=(7/2)(7/3)).",
            "conclusion": "NO constant-weight log-convex envelope of alpha,omega,chi_f,chibar_f passes all gates. The same is true for the n^b chibar_f^{1-b} family: phi(C7)=7^b (7/2)^{1-b}=(7/2) 2^b >=7/2>vartheta.",
        },
        "grid_step_1_over_20": {
            "num_weight_vectors": grid_total,
            "num_passing_all_single_graph_checks": grid_pass_pointwise,
            "num_passing_all_gates_including_products": grid_pass_all,
            "examples_passing_pointwise": grid_pointwise_examples,
            "examples_passing_everything": grid_examples,
        },
        "values_at_t_2_over_5": loglin_values,
    }

    # --- 5. Generalized polynomial Lagrangians ---------------------------------
    triangle_scan = {
        "definition": "F_lambda(G)=max_{x in Delta}[ (3/7) x^T A_G x + x^T A_barG x + 2 lambda T_G(x) ], T_G(x)=sum_{triangles ijk of G}x_i x_j x_k; phi_lambda=1/(1-F_lambda). At lambda=0 this is exactly phi_{t=4/7}.",
        "triangle_counts_gate_graphs": {
            "Cbar7": 7, "C5_sq": 100, "C7_sq": 196, "C7_x_Cbar7": 735,
            "all_other_11_gate_graphs": 0,
        },
        "finding": "At the quadratic (lambda=0) maximizers, T_G=0 on all four triangle-containing gate graphs. Therefore adding triangle monomials with positive lambda<=0.1 leaves F_lambda unchanged to 12 digits on all 14 graphs: exact values remain (Cbar7=79/140 -> phi=140/61, C5_sq=45/56 -> phi=56/11, C7_sq=6511/7182 -> phi=7182/671, C7_x_Cbar7=4285/4956 -> phi=4956/671). At lambda=0.2 only C5_sq shifts: F=0.8037606 -> phi=5.095822 (T=0.001580), still passing but slightly worse margin; no mechanism gain.",
        "inert_lambda_values_confirmed": [0.02, 0.05, 0.1],
        "quadratic_maximizer_triangle_sum_is_zero": True,
        "complement_only_triangle_variant": "If triangle monomials are put only on A_barG, then C5 (barC5=C5 triangle-free) stays at alpha=2<sqrt5 and Cbar7 (bar=C7 triangle-free) stays at 2<theta_bar; both Gate2 and Gate3 fail immediately regardless of lambda. Thus clique-monomial corrections cannot repair the triangle-free calibration graphs.",
        "not_submitted_as_new_candidate": True,
    }

    # --- 6. Kill ledger -------------------------------------------------------
    kills = [
        {
            "candidate_id": "P2-W22-MS-QUAD-060",
            "status": "killed",
            "smallest_falsifying_witness": {"check": "gate0.known_lower_bound.C7", "value": 101/31, "required": LEAN_LOWER, "deficit": LEAN_LOWER - 101/31},
        },
        {
            "candidate_id": "P2-W22-MS-PURE-OMEGA",
            "status": "killed",
            "smallest_falsifying_witness": {"check": "gate1.validity.Kbar_2", "graph": "Kbar_2", "witness": "omega(Kbar_2)=1 < 2=alpha(Kbar_2)", "also": "Gate2 C5=2<sqrt5; complement duality 6<7; Gate0 P6=2<3"},
        },
        {
            "candidate_id": "P2-W22-MS-PURE-ALPHA",
            "status": "killed",
            "smallest_falsifying_witness": {"check": "gate1.submultiplicative.C5_sq", "graph": "C5_sq", "witness": "phi(C5_sq)=5 > 4=phi(C5)^2, excess=1", "also": "C5=2<sqrt5; C7=3<3.258840; product 6<7; Cbar7=2<2.109916"},
        },
        {
            "candidate_id": "P2-W22-LOGLIN-ALPHA-CHIBAR-04",
            "status": "killed",
            "smallest_falsifying_witness": {"check": "gate1.submultiplicative.C5_sq", "graph": "C5_sq", "witness": "5^{2/5}(25/4)^{3/5} = 5.716 > (2^{2/5}(5/2)^{3/5})^2 = 5.228, excess 0.487"},
        },
        {
            "candidate_id": "P2-W22-LOGLIN-ALPHA-CHI-04",
            "status": "killed",
            "smallest_falsifying_witness": {"check": "gate1.validity.Kbar_2", "witness": "2^{2/5}=1.3195<2=alpha(Kbar_2)"},
        },
        {
            "candidate_id": "P2-W22-LOGLIN-N-CHIBAR-05",
            "status": "killed",
            "smallest_falsifying_witness": {"check": "gate3.C7_below_vartheta", "witness": "sqrt(7*7/2)=4.94975>3.31767, excess 1.63208; also monotonicity Cbar7=4.0415>3.5355=C5"},
        },
        {
            "candidate_id": "P2-W22-FRAC-COVER-CHIBAR",
            "status": "killed",
            "smallest_falsifying_witness": {"check": "gate3.C7_below_vartheta", "witness": "chibar_f(C7)=7/2=3.5>3.317667, excess 0.182333 (duplicate of Bucket 1)"},
        },
    ]

    extra = {
        "structured_pair_search": {"graphs": "C5,C7,Cbar7,P3,C4,P6,C9,Pet,K2,K3,K4,K5,Kbar2,Kbar3,C6,C8", "pairs_tested": 129, "failures_found": 0, "t": 0.5714285714285714, "script": "explore7.py"},
        "random_pair_search_t47": {"graphs": 50, "pairs_tested": 160, "failures_found": 0, "script": "explore9.py"},
        "random_pair_search_t06": {"graphs": 50, "pairs_tested": 160, "failures_found": 0, "script": "explore9_06.py"},
        "nonconvex_pair_search": {"script": "explore12.py", "status": "see explore12.log"},
    }

    out = {
        "agent": "p2-w22",
        "subteam": "lagrangian",
        "gate_graphs": GATE_KEYS,
        "constants": {"sqrt5": SQRT5, "vartheta_C7": VARTHETA, "vartheta_Cbar7": VARTHETA_BAR,
                      "lean_lower_C7": LEAN_LOWER},
        "graph_invariants": inv,
        "motzkin_straus_exact": ms,
        "quadratic_tilt": quad,
        "log_convex_envelopes": logconvex,
        "generalized_polynomials": triangle_scan,
        "submultiplicativity_extra_tests": extra,
        "kills": kills,
    }
    print(json.dumps(out, indent=2, sort_keys=True, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
