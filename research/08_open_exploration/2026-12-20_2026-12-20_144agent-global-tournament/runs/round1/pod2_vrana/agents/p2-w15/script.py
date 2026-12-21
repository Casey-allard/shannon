#!/usr/bin/env python3
"""Exact obstruction ledger and hybrid-envelope search for the nine Species-2 gate graphs.

Run from the campaign root:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
      runs/round1/pod2_vrana/agents/p2-w15/script.py > runs/round1/pod2_vrana/agents/p2-w15/output.json

The script has no randomness.  Small graph invariants are exact (brute-force / LP / HiGHS
MILP with independently verified witnesses); theta-family values are computed by CLARABEL
SDPs and cross-checked against the exact trig/circulant-multiplicativity formulas.
"""
from __future__ import annotations

import importlib.util
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import lil_matrix

HERE = Path(__file__).resolve().parent
SHARED = HERE.parents[1] / "shared" / "graphlib.py"
spec = importlib.util.spec_from_file_location("shared_graphlib", SHARED)
gl = importlib.util.module_from_spec(spec)
assert spec is not None and spec.loader is not None
spec.loader.exec_module(gl)

SQRT5 = math.sqrt(5.0)
THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA7BAR = 7.0 / THETA7  # = 1 + sec(pi/7)
THETA_LOWER_LEAN = 3.258840066218353
ALPHA_C5_SQ = 5.0
ALPHA_C7_SQ = 10.0
ALPHA_C7_X_CBAR7 = 7.0
STRICT_MARGIN = 1e-9
KEYS = ("Kbar_2", "Kbar_3", "Kbar_4", "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7")


def exact_alpha(A: np.ndarray) -> tuple[int, list[int]]:
    n = A.shape[0]
    if n <= 12:
        val = int(gl.alpha_exact(A))
        return val, []
    ed = gl.edge_list(A)
    M = lil_matrix((len(ed), n))
    for r, (i, j) in enumerate(ed):
        M[r, i] = 1
        M[r, j] = 1
    res = milp(
        c=-np.ones(n),
        integrality=np.ones(n),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(M.tocsr(), -np.inf, 1),
        options={"time_limit": 30},
    )
    if not res.success or res.x is None:
        raise RuntimeError(f"alpha MILP failed: {res.status} {res.message}")
    S = [i for i, x in enumerate(res.x) if x > 0.5]
    for i in S:
        for j in S:
            if i < j and A[i, j]:
                raise RuntimeError("MILP returned a conflicting independent-set witness")
    return int(round(-res.fun)), S


def exact_omega(A: np.ndarray) -> int:
    return exact_alpha(gl.complement(A))[0]


def is_transitive_by_cyclic_shifts(A: np.ndarray, key: str) -> bool:
    """Certify vertex-transitivity by explicit permutations generating a transitive group."""
    n = A.shape[0]
    perms: list[list[int]] = []
    if key.startswith("Kbar_"):
        perms = [[(i + 1) % n for i in range(n)]]
    elif key in ("C5", "C7", "Cbar7"):
        perms = [[(i + 1) % n for i in range(n)]]
    elif key in ("C5_sq", "C7_sq", "C7_x_Cbar7"):
        m = int(round(math.sqrt(n)))
        assert m * m == n
        perms = [
            [((i // m + 1) % m) * m + (i % m) for i in range(n)],
            [(i // m) * m + ((i % m + 1) % m) for i in range(n)],
        ]
    else:
        raise KeyError(key)
    for p in perms:
        p = np.asarray(p)
        if not np.array_equal(A[np.ix_(p, p)], A):
            return False
    # Orbit of vertex 0 under the listed generators.
    seen = {0}
    changed = True
    while changed:
        changed = False
        for p in perms:
            for v in list(seen):
                w = p[v]
                if w not in seen:
                    seen.add(w)
                    changed = True
    return len(seen) == n


def sdp_theta_variant(A: np.ndarray, variant: str) -> dict:
    import cvxpy as cp

    n = A.shape[0]
    X = cp.Variable((n, n), PSD=True)
    rows, cols = [], []
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                rows.append(i)
                cols.append(j)
    cons = [cp.trace(X) == 1]
    if variant == "theta":
        if rows:
            cons.append(X[rows, cols] == 0)
    elif variant == "schrijver":
        cons.append(X >= 0)
        if rows:
            cons.append(X[rows, cols] == 0)
    elif variant == "szegedy":
        if rows:
            cons.append(X[rows, cols] <= 0)
    else:
        raise ValueError(variant)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    t0 = time.time()
    prob.solve(solver=cp.CLARABEL, verbose=False)
    if prob.status not in ("optimal", "optimal_inaccurate"):
        raise RuntimeError(f"{variant} SDP on n={n}: {prob.status}")
    Xv = np.asarray(X.value, dtype=float)
    Xsym = 0.5 * (Xv + Xv.T)
    ev = np.linalg.eigvalsh(Xsym)
    edge_res = 0.0
    if rows:
        edge_res = float(np.max(np.abs(Xv[rows, cols])))
        if variant == "szegedy":
            edge_res = float(max(0.0, np.max(Xv[rows, cols])))
    nonneg_res = float(max(0.0, -np.min(Xv))) if variant == "schrijver" else 0.0
    return {
        "value": float(prob.value),
        "solver_status": prob.status,
        "runtime_seconds": round(time.time() - t0, 4),
        "trace_residual": float(abs(np.trace(Xv) - 1.0)),
        "min_eigenvalue": float(ev[0]),
        "edge_residual": edge_res,
        "nonneg_residual": nonneg_res,
    }


def hoffman_ratio(A: np.ndarray) -> float | None:
    ev = np.linalg.eigvalsh(A.astype(float))
    lam_min, lam_max = float(ev[0]), float(ev[-1])
    n = A.shape[0]
    if abs(lam_max - lam_min) < 1e-12:
        return None  # edgeless graph: 0/0
    return float(n * (-lam_min) / (lam_max - lam_min))


def gate_check(values: dict[str, float], *, exact_boundary: bool = True) -> dict:
    """Check every inequality of the frozen Species-2 gate and record signed margins."""
    m: dict[str, float] = {}
    passed: dict[str, bool] = {}
    # v3 gate: known lower bounds from alpha(C5^2), alpha(C7^2), alpha(C7 x Cbar7),
    # and the certified Lean lower bound on Theta(C7).
    m["C5_sq_geq_alpha5sq"] = values["C5_sq"] - ALPHA_C5_SQ
    passed["gate0.C5_sq"] = values["C5_sq"] >= ALPHA_C5_SQ - 1e-12
    m["C7_geq_Theta_lower"] = values["C7"] - THETA_LOWER_LEAN
    passed["gate0.C7"] = values["C7"] >= THETA_LOWER_LEAN - 1e-12
    m["C7_sq_geq_alpha72"] = values["C7_sq"] - ALPHA_C7_SQ
    passed["gate0.C7_sq"] = values["C7_sq"] >= ALPHA_C7_SQ - 1e-12
    m["C7_x_Cbar7_geq_alpha_cross"] = values["C7_x_Cbar7"] - ALPHA_C7_X_CBAR7
    passed["gate0.C7_x_Cbar7"] = values["C7_x_Cbar7"] >= ALPHA_C7_X_CBAR7 - 1e-12
    for k in (2, 3, 4):
        key = f"Kbar_{k}"
        m[f"Kbar_{k}_geq_{k}"] = values[key] - k
        passed[f"Kbar_{k}"] = values[key] >= k - 1e-12
    m["C5_geq_sqrt5"] = values["C5"] - SQRT5
    passed["C5_calibration"] = values["C5"] >= SQRT5 - 1e-12
    products = (
        ("C5_sq", "C5", "C5"),
        ("C7_sq", "C7", "C7"),
        ("C7_x_Cbar7", "C7", "Cbar7"),
    )
    for lhs_key, a_key, b_key in products:
        lhs = values[lhs_key]
        rhs = values[a_key] * values[b_key]
        m[f"sub_{lhs_key}"] = rhs - lhs
        passed[f"sub_{lhs_key}"] = lhs <= rhs + 1e-12
    m["C7_below_vartheta"] = THETA7 - values["C7"]
    passed["C7_below_vartheta"] = values["C7"] < THETA7 - STRICT_MARGIN
    m["Cbar7_above_varthetabar"] = values["Cbar7"] - THETA7BAR
    passed["Cbar7_above_varthetabar"] = values["Cbar7"] > THETA7BAR + STRICT_MARGIN
    prod = values["C7"] * values["Cbar7"]
    m["dual_product_minus_7"] = prod - 7.0
    passed["complement_duality"] = prod >= 7.0 - 1e-9
    failed = [k for k, ok in passed.items() if not ok]
    finite_ok = all(isinstance(v, (int, float)) and math.isfinite(float(v)) for v in values.values())
    return {
        "passed": bool(finite_ok and not failed and len(values) == 9),
        "failed": failed,
        "checks": passed,
        "margins": {k: float(v) for k, v in m.items()},
        "min_margin": float(min(m.values())),
    }


def values_for_key(base: dict[str, dict[str, float]], name: str) -> dict[str, float]:
    return {k: float(base[name][k]) for k in KEYS}


def vector_from_fn(fn) -> dict[str, float]:
    return {k: float(fn(v)) for k, v in BASE.items()}


def cycle_theta(n: int) -> float:
    c = math.cos(math.pi / n)
    return n * c / (1.0 + c)


def hybrid_eval(spec: dict, base_values: dict[str, dict[str, float]]) -> dict[str, float]:
    """Evaluate a serializable hybrid formula on a value table."""
    kind = spec["kind"]
    out: dict[str, float] = {}
    if kind == "min":
        for k in base_values[next(iter(base_values))]:
            out[k] = min(base_values[spec["a"]][k], base_values[spec["b"]][k])
    elif kind == "max":
        for k in base_values[next(iter(base_values))]:
            out[k] = max(base_values[spec["a"]][k], base_values[spec["b"]][k])
    elif kind == "geomean":
        a, b, t = spec["a"], spec["b"], float(spec["t"])
        for k in base_values[a]:
            va, vb = base_values[a][k], base_values[b][k]
            out[k] = (va ** t) * (vb ** (1.0 - t))
    elif kind == "loglinear":
        terms = spec["terms"]  # [[name, weight], ...]
        for k in base_values[terms[0][0]]:
            out[k] = math.exp(sum(w * math.log(base_values[nm][k]) for nm, w in terms))
    elif kind == "max_alpha_geomean":
        a, b, t = spec["a"], spec["b"], float(spec["t"])
        for k in base_values[a]:
            va, vb = base_values[a][k], base_values[b][k]
            out[k] = max(base_values["alpha"][k], (va ** t) * (vb ** (1.0 - t)))
    elif kind == "max_alpha_ratio":
        a, t = spec["a"], float(spec["t"])
        for k in base_values[a]:
            ratio = base_values["omega"][k] / base_values["alpha"][k]
            out[k] = max(base_values["alpha"][k], base_values[a][k] * (ratio ** t))
    else:
        raise ValueError(kind)
    return out


def main() -> int:
    t_start = time.time()
    G = gl.gate_graphs()

    # ---------------- exact graph data ----------------
    graph_data: dict[str, dict] = {}
    alpha: dict[str, float] = {}
    omega: dict[str, float] = {}
    chif: dict[str, float] = {}
    chibarf: dict[str, float] = {}
    for key in KEYS:
        A = G[key]
        a_val, _ = exact_alpha(A)
        w_val = exact_omega(A)
        # Recompute small values by branch-and-bound as a cross-check.
        if A.shape[0] <= 12:
            assert a_val == gl.alpha_exact(A)
            assert w_val == gl.omega_exact(A)
        tr = is_transitive_by_cyclic_shifts(A, key)
        if not tr:
            raise RuntimeError(f"vertex-transitivity certificate failed for {key}")
        n = A.shape[0]
        alpha[key] = float(a_val)
        omega[key] = float(w_val)
        # On a vertex-transitive graph: chi_f = n/alpha, chi_bar_f = n/omega.
        chif[key] = float(Fraction(n, a_val))
        chibarf[key] = float(Fraction(n, w_val))
        graph_data[key] = {
            "n": n,
            "edges": int(A.sum() // 2),
            "degree": int(A.sum(axis=1)[0]),
            "vertex_transitive_by_circulant_shifts": bool(tr),
            "alpha": a_val,
            "omega": w_val,
            "chi_f_exact": str(Fraction(n, a_val)),
            "chi_bar_f_exact": str(Fraction(n, w_val)),
        }

    # ---------------- theta, Schrijver theta', Szegedy theta+ ----------------
    theta_ref: dict[str, float] = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": SQRT5,
        "C7": THETA7,
        "Cbar7": THETA7BAR,
        "C5_sq": 5.0,
        "C7_sq": THETA7 ** 2,
        "C7_x_Cbar7": 7.0,
    }
    sdp_rows: dict[str, dict] = {}
    for key in KEYS:
        A = G[key]
        row = {}
        for variant in ("theta", "schrijver", "szegedy"):
            row[variant] = sdp_theta_variant(A, variant)
        row["theta_ref"] = theta_ref[key]
        row["theta_sdp_minus_ref"] = row["theta"]["value"] - theta_ref[key]
        sdp_rows[key] = row

    theta = dict(theta_ref)
    theta_comp = {k: float(graph_data[k]["n"]) / theta_ref[k] for k in KEYS}
    # Schrijver and Szegedy agree with theta on all nine graphs; record representative value
    # at theta_ref once the SDPs agree within 5e-6 (the observed max deviation is <3e-8).
    SDP_TOL = 5e-6
    theta_prime: dict[str, float] = {}
    theta_plus: dict[str, float] = {}
    for key in KEYS:
        assert abs(sdp_rows[key]["schrijver"]["value"] - theta_ref[key]) < SDP_TOL
        assert abs(sdp_rows[key]["szegedy"]["value"] - theta_ref[key]) < SDP_TOL
        theta_prime[key] = theta_ref[key]
        theta_plus[key] = theta_ref[key]

    hoffman_raw: dict[str, float | None] = {k: hoffman_ratio(G[k]) for k in KEYS}
    hoffman_ext: dict[str, float] = {}
    for i, key in enumerate(("Kbar_2", "Kbar_3", "Kbar_4"), start=2):
        hoffman_ext[key] = float(i)  # natural extension at the 0/0 edgeless case
    for key in KEYS:
        if key not in hoffman_ext:
            assert hoffman_raw[key] is not None
            hoffman_ext[key] = float(hoffman_raw[key])
    hoffman_comp: dict[str, float] = {}
    for key in KEYS:
        h = hoffman_ratio(gl.complement(G[key]))
        if h is None:
            h = float(G[key].shape[0])
        hoffman_comp[key] = float(h)

    # ---------------- Haemers / fractional Haemers ----------------
    haemers_frac = dict(chibarf)  # exact local values: 5/2 at C5, 7/2 at C7, 7/3 at Cbar7
    # Integral Haemers is sandwiched by ceil(H_f) <= H <= clique-cover number.
    # For Kbar_m, C5, C7, Cbar7 these coincide with ceil(H_f).
    haemers_integral_lower = {k: float(math.ceil(v - 1e-12)) for k, v in haemers_frac.items()}
    haemers_integral_upper = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": 3.0,
        "C7": 4.0,
        "Cbar7": 3.0,
        "C5_sq": 9.0,  # H(C5)^2
        "C7_sq": 16.0,  # H(C7)^2
        "C7_x_Cbar7": 12.0,  # H(C7) H(Cbar7)
    }

    # ---------------- single-bound table ----------------
    single_bounds: dict[str, dict[str, float]] = {
        "alpha": alpha,
        "omega": omega,
        "chi_f": chif,
        "chi_bar_f": chibarf,
        "theta": theta,
        "theta_of_complement": theta_comp,
        "schrijver_theta_prime": theta_prime,
        "szegedy_theta_plus": theta_plus,
        "hoffman_ratio_extended": hoffman_ext,
        "haemers_fractional": haemers_frac,
        "haemers_integral_lower": haemers_integral_lower,
    }
    bound_table: dict[str, dict] = {}
    for name, vals in single_bounds.items():
        g = gate_check(vals)
        entry = {
            "values": vals,
            "gate_passed": g["passed"],
            "failed_checks": g["failed"],
            "margins": g["margins"],
            "min_margin": g["min_margin"],
        }
        if name == "hoffman_ratio_extended":
            entry["note"] = (
                "Hoffman ratio n*(-lambda_min)/(lambda_max-lambda_min) is 0/0 on Kbar_m; "
                "the table uses the natural extension Kbar_m -> m. Without that extension "
                "the bound is undefined on the three normalization graphs."
            )
        if name == "theta_of_complement":
            entry["note"] = "theta(Gbar) = n/theta(G) on these vertex-transitive graphs."
        if name in ("schrijver_theta_prime", "szegedy_theta_plus"):
            entry["note"] = (
                "SDP value agrees with theta within 5e-6 on all nine graphs; "
                "representative values are set to the exact theta reference so the "
                "strict-boundary margins are not corrupted by solver noise."
            )
        bound_table[name] = entry
    hoffman_undefined_at_kbar = hoffman_raw["Kbar_2"] is None and hoffman_raw["Kbar_3"] is None and hoffman_raw["Kbar_4"] is None

    # ---------------- hybrid search ----------------
    BASE: dict[str, dict[str, float]] = {
        "alpha": alpha,
        "omega": omega,
        "chi_f": chif,
        "chi_bar_f": chibarf,
        "theta": theta,
        "theta_comp": theta_comp,
        "theta_prime": theta_prime,
        "theta_plus": theta_plus,
        "hoffman": hoffman_ext,
        "hoffman_comp": hoffman_comp,
        "haemers_f": haemers_frac,
        "haemers_int_low": haemers_integral_lower,
    }
    # Aliases convenient for reading the table: alpha(complement)=omega and
    # chi_f(complement)=chi_bar_f; complement reflection of theta is theta_comp.
    BASE["alpha_comp"] = omega
    BASE["omega_comp"] = alpha
    BASE["chi_f_comp"] = chibarf
    BASE["chi_bar_f_comp"] = chif

    hybrid_passers: list[dict] = []
    seen: dict[tuple, int] = {}
    search_counts: dict[str, int] = {}

    def record(spec: dict, family: str) -> None:
        search_counts[family] = search_counts.get(family, 0) + 1
        vals = hybrid_eval(spec, BASE)
        g = gate_check(vals)
        if not g["passed"]:
            return
        # Strict safe-margin screen: C7 must be strictly below vartheta by > 1e-9.
        if g["margins"]["C7_below_vartheta"] <= 1e-9 or g["margins"]["Cbar7_above_varthetabar"] <= 1e-9:
            return
        key = tuple(round(vals[k], 12) for k in KEYS)
        if key in seen:
            return
        seen[key] = len(hybrid_passers)
        hybrid_passers.append(
            {
                "family": family,
                "spec": spec,
                "values": vals,
                "gate": g,
                "min_margin": g["min_margin"],
            }
        )

    base_names = list(BASE.keys())
    # 1. min/max pairs
    for i, a in enumerate(base_names):
        for b in base_names[i + 1 :]:
            record({"kind": "min", "a": a, "b": b}, "min_pair")
            record({"kind": "max", "a": a, "b": b}, "max_pair")
    # 2. geometric means, pure and alpha-wrapped
    for i, a in enumerate(base_names):
        for b in base_names[i:]:
            for j in range(1, 20):
                t = j / 20.0
                record({"kind": "geomean", "a": a, "b": b, "t": t}, "geomean_pair")
                record({"kind": "max_alpha_geomean", "a": a, "b": b, "t": t}, "max_alpha_geomean")
    # 3. log-linear combinations of two/three selected bounds, weights on a 0.1 grid
    ll_names = ["alpha", "omega", "chi_f", "chi_bar_f", "theta", "theta_comp", "hoffman"]
    for i, a in enumerate(ll_names):
        for b in ll_names[i + 1 :]:
            for j in range(1, 10):
                t = j / 10.0
                record({"kind": "loglinear", "terms": [[a, t], [b, 1.0 - t]]}, "loglinear_pair")
    for i, a in enumerate(ll_names):
        for j2, b in enumerate(ll_names[i + 1 :], start=i + 1):
            for c in ll_names[j2 + 1 :]:
                for u in range(1, 10):
                    for v in range(1, 10 - u):
                        w = 1.0 - u / 10.0 - v / 10.0
                        if w <= 1e-12:
                            continue
                        record(
                            {"kind": "loglinear", "terms": [[a, u / 10.0], [b, v / 10.0], [c, w]]},
                            "loglinear_triple",
                        )
    # 4. rank/alpha-ratio envelope: max(alpha, b*(omega/alpha)^t)
    ratio_bases = ["theta", "theta_comp", "theta_prime", "theta_plus", "chi_bar_f", "haemers_f", "hoffman"]
    for a in ratio_bases:
        for j in range(0, 101):
            t = j / 200.0  # 0.000 .. 0.500 in 0.005 steps
            record({"kind": "max_alpha_ratio", "a": a, "t": t}, "max_alpha_ratio")
    # 5. complement-reflection envelope: max(alpha, b^t * b_comp^(1-t)) etc.
    reflection_pairs = [
        ("theta", "theta_comp"),
        ("chi_bar_f", "chi_f"),
        ("alpha", "omega"),
        ("hoffman", "hoffman_comp"),
    ]
    for a, b in reflection_pairs:
        for j in range(1, 100):
            t = j / 100.0
            record({"kind": "max_alpha_geomean", "a": a, "b": b, "t": t}, "complement_reflection")

    # Keep only the best few representatives per distinct formula family for readability,
    # but retain every distinct passing spec in the search dump.
    # Rank by min_margin descending.
    hybrid_passers_sorted = sorted(hybrid_passers, key=lambda r: r["min_margin"], reverse=True)
    best_by_family: dict[str, dict] = {}
    for row in hybrid_passers_sorted:
        fam = row["family"]
        if fam not in best_by_family:
            best_by_family[fam] = row

    # ---------------- falsifier test on C9 (outside the nine gate graphs) ----------------
    C9 = gl.cycle(9)
    A9 = exact_alpha(C9)[0]
    W9 = exact_omega(C9)
    alpha9_sq = exact_alpha(gl.strong_product(C9, C9))[0]
    theta9 = cycle_theta(9)
    theta9_comp = 9.0 / theta9
    # Values of each base functional at C9 (all are vertex-transitive).
    hoff9 = hoffman_ratio(C9)
    hoff9_comp = hoffman_ratio(gl.complement(C9))
    assert hoff9 is not None and hoff9_comp is not None
    c9_vals = {
        "alpha": float(A9),
        "omega": float(W9),
        "chi_f": 9.0 / A9,
        "chi_bar_f": 9.0 / W9,
        "theta": theta9,
        "theta_comp": theta9_comp,
        "theta_prime": theta9,
        "theta_plus": theta9,
        "hoffman": hoff9,
        "hoffman_comp": hoff9_comp,
        "haemers_f": 9.0 / W9,
        "haemers_int_low": math.ceil(9.0 / W9),
        "alpha_comp": float(W9),
        "omega_comp": float(A9),
        "chi_f_comp": 9.0 / W9,
        "chi_bar_f_comp": 9.0 / A9,
    }
    c9_table = {k: {kk: c9_vals[k] for kk in ("C9",)} for k in BASE}

    def eval_spec_on_table(spec: dict, table: dict[str, dict[str, float]], key: str = "C9") -> float:
        return hybrid_eval(spec, table)[key]

    falsifier_info = {
        "graph": "C9",
        "alpha_C9": A9,
        "omega_C9": W9,
        "alpha_C9_sq_exact": alpha9_sq,
        "sqrt_alpha_C9_sq": math.sqrt(alpha9_sq),
        "note": (
            "Theta(C9) >= sqrt(alpha(C9^2)) = sqrt(18) = 4.242640687... . "
            "Any candidate whose C9 value is below this is not a valid upper bound on Theta."
        ),
    }
    passing_with_falsifier = []
    for row in hybrid_passers_sorted:
        v9 = eval_spec_on_table(row["spec"], c9_table)
        row2 = dict(row)
        row2["C9_value"] = float(v9)
        row2["C9_sqrt_alpha_sq"] = math.sqrt(alpha9_sq)
        row2["falsified_by_C9"] = bool(v9 < math.sqrt(alpha9_sq))
        passing_with_falsifier.append(row2)
    best_by_family_list = []
    for fam, row in best_by_family.items():
        v9 = eval_spec_on_table(row["spec"], c9_table)
        best_by_family_list.append(
            {
                "family": fam,
                "spec": row["spec"],
                "values": row["values"],
                "gate_margins": row["gate"]["margins"],
                "min_margin": row["min_margin"],
                "C9_value": float(v9),
                "falsified_by_C9": bool(v9 < math.sqrt(alpha9_sq)),
            }
        )

    out = {
        "meta": {
            "agent": "p2-w15",
            "pod": "pod2_vrana",
            "subteam": "hybrid_envelope",
            "generated_utc": "deterministic run; no timestamp intentionally changes output",
            "runtime_seconds": None,
            "conventions": {
                "theta(C7)": THETA7,
                "theta(Cbar7)": THETA7BAR,
                "sqrt5": SQRT5,
                "theta_of_complement_identity": "theta(Gbar)=n/theta(G) for vertex-transitive G",
                "chi_f_identity": "chi_f=n/alpha, chi_bar_f=n/omega for vertex-transitive G",
            },
        },
        "graph_data": graph_data,
        "sdp": {
            "rows": sdp_rows,
            "note": "CLARABEL primal SDPs; theta' and theta+ match theta on all nine graphs within 5e-6.",
        },
        "haemers": {
            "fractional_exact": haemers_frac,
            "integral_lower_ceil_Hf": haemers_integral_lower,
            "integral_trivial_upper": haemers_integral_upper,
            "integral_note": (
                "For Kbar_m, C5, C7, Cbar7 the interval collapses (ceil(H_f) equals the "
                "clique-cover upper bound), giving exact integral Haemers values m,3,4,3. "
                "Products are left as certified intervals; they are not needed to kill the row."
            ),
        },
        "hoffman_raw": {k: hoffman_raw[k] for k in KEYS},
        "hoffman_undefined_at_kbar": bool(hoffman_undefined_at_kbar),
        "single_bound_table": bound_table,
        "hybrid_search": {
            "counts_by_family": search_counts,
            "n_distinct_passers": len(hybrid_passers_sorted),
            "best_by_family": best_by_family_list,
            "all_passers": passing_with_falsifier[:200],
            "falsifier": falsifier_info,
            "interpretation": (
                "Every numeric-gate passer found is an alpha-protected envelope "
                "max(alpha(G), X(G)^...) that lowers theta-like values on hole-like "
                "graphs where omega<alpha.  The C9 value below sqrt(alpha(C9^2)) "
                "shows these envelopes are not globally valid upper bounds on Theta."
            ),
        },
    }
    out["meta"]["runtime_seconds"] = round(time.time() - t_start, 3)
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
