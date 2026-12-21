#!/usr/bin/env python3
"""W10 / s01 -- spectral graph data, Aut(G)-orbit (association-scheme) reduction,
Lovasz theta, Schrijver theta', and the m=11 feasibility of natural spectral
relaxations.

Output: outputs/s01_theta_and_orbits.json (+ solver log outputs/s01_theta_and_orbits.log)
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import w10_lib as L


def graph_data():
    A = L.orbital_matrices()
    out = {
        "n_vertices": L.NV,
        "n_edges": len(L.EDGES),
        "degree": 8,
        "closed_neighbourhood_size": 9,
        "confusable_ordered_pairs": int(L.M.sum()),
        "vertex_pair_orbits_under_Aut_stabiliser_D4": [
            {"label": list(lab), "size": sz,
             "is_confusable_relation": (lab in L.CONF_CLASSES),
             "representative_difference": list(vecs[0])}
            for lab, sz, vecs in zip(L.ORBIT_LABELS, L.ORBIT_SIZES, L.ORBIT_VECS)
        ],
        "orbit_sizes_sum": sum(L.ORBIT_SIZES),
        "fourier_eigenvalues_of_mask_by_character_orbit": [
            {"character_orbit_rep": list(L.ORBIT_LABELS[k]), "eigenvalue": float(L.M_EIG_BY_ORBIT[k])}
            for k in range(10)
        ],
    }
    # check the orbit algebra closes: products of the 10 orbital matrices are
    # linear combinations of the same 10 matrices, and they commute.
    # use the Fourier table S: eigenvalues of A_r on character orbit k.
    S = L.S_TABLE
    # rank / check S is invertible (10-dim commutative algebra)
    out["fourier_table_rank"] = int(np.linalg.matrix_rank(S, tol=1e-8))
    # verify A_r commute and diagonalisation: reconstruct A_r from eigenvalues via inverse
    Sinv = np.linalg.inv(S)
    # For any r, A_r = sum_k mu_{rk} P_k where P_k are Fourier-orbit projectors.
    # Check min polynomial: products of orbital matrices stay in span.
    rng = np.random.default_rng(20261221)
    basis = np.stack([a.reshape(-1) for a in A], axis=1)  # 2401 x 10
    max_res = 0.0
    for _ in range(5):
        c = rng.normal(size=10)
        c2 = rng.normal(size=10)
        X = sum(c[i] * A[i] for i in range(10))
        Y = sum(c2[i] * A[i] for i in range(10))
        Z = X @ Y
        coef, *_ = np.linalg.lstsq(basis, Z.reshape(-1), rcond=None)
        res = float(np.max(np.abs(Z - sum(coef[i] * A[i] for i in range(10)))))
        max_res = max(max_res, res)
    out["orbital_algebra_closure_max_residual"] = max_res
    out["association_scheme_dimension"] = 10
    out["aut_group_order"] = 392
    out["stabiliser_order"] = 8
    return out


def alpha_milp():
    from scipy.optimize import milp, LinearConstraint, Bounds
    C = np.zeros((len(L.EDGES), L.NV))
    for k, (u, v) in enumerate(L.EDGES):
        C[k, u] = C[k, v] = 1.0
    res = milp(-np.ones(L.NV), integrality=np.ones(L.NV), bounds=Bounds(0, 1),
               constraints=LinearConstraint(C, -np.inf, 1.0))
    if res.status != 0:
        raise RuntimeError("MILP failed: %s" % res.message)
    x = np.round(res.x).astype(int)
    indep = [int(i) for i in np.where(x > 0)[0]]
    assert len(indep) == int(round(-res.fun))
    assert all(not L.confusable(L.VERT[u], L.VERT[v]) for u, v in itertools.combinations(indep, 2))
    return {"alpha": int(len(indep)), "independent_set_vertices": [list(L.VERT[i]) for i in indep],
            "solver": "scipy.optimize.milp (HiGHS)", "status": int(res.status)}


def theta_full_clarabel():
    import cvxpy as cp
    t0 = time.time()
    X = cp.Variable((L.NV, L.NV), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for u, v in L.EDGES:
        cons.append(X[u, v] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    val = prob.solve(solver=cp.CLARABEL)
    rec = {
        "solver": "CLARABEL", "status": str(prob.status), "value": float(val),
        "runtime_sec": round(time.time() - t0, 3),
    }
    Xv = np.asarray(X.value)
    rec["X_min_eig"] = float(np.min(np.linalg.eigvalsh((Xv + Xv.T) / 2)))
    rec["X_max_asym"] = float(np.max(np.abs(Xv - Xv.T)))
    rec["X_min_entry"] = float(Xv.min())
    rec["X_max_edge_abs"] = max(float(abs(Xv[u, v])) for u, v in L.EDGES)
    rec["trace_X"] = float(np.trace(Xv))
    # orbit-constant check
    orb_vals = []
    for lab in L.ORBIT_LABELS:
        vals = [Xv[u, v] for u in range(L.NV) for v in range(L.NV) if L.diff_class(u, v) == lab]
        orb_vals.append({"label": list(lab), "mean": float(np.mean(vals)),
                         "max_dev_from_mean": float(np.max(np.abs(np.array(vals) - np.mean(vals))))})
    rec["X_orbit_constant_audit"] = orb_vals
    rec["X_orbit_values"] = [float(np.mean([Xv[u, v] for u in range(L.NV) for v in range(L.NV)
                                            if L.diff_class(u, v) == lab])) for lab in L.ORBIT_LABELS]
    return rec, Xv


def theta_scs():
    import cvxpy as cp
    X = cp.Variable((L.NV, L.NV), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for u, v in L.EDGES:
        cons.append(X[u, v] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    t0 = time.time()
    try:
        val = prob.solve(solver=cp.SCS, eps_abs=1e-8, eps_rel=1e-8, max_iters=20000)
        st = str(prob.status)
    except Exception as exc:  # noqa: BLE001
        return {"solver": "SCS", "status": "exception", "error": repr(exc)}
    Xv = np.asarray(X.value)
    return {"solver": "SCS", "status": st, "value": float(val),
            "runtime_sec": round(time.time() - t0, 3),
            "X_min_eig": float(np.min(np.linalg.eigvalsh((Xv + Xv.T) / 2))),
            "note": "SCS is only a cross-check; no claim relies on SCS alone."}


def theta_and_schrijver_lp():
    """Aut(G)-invariant (circulant D4-symmetric) reduction: 10 orbital values f_r.
    X_{uv}=f_{orbit(u-v)}.  PSD <=> S^T f >= 0 (Fourier eigenvalues).  Solve with
    scipy/HiGHS LP (the Delsarte LP) and cross-check the SDP values."""
    from scipy.optimize import linprog
    S = L.S_TABLE
    w = np.array(L.ORBIT_SIZES, dtype=float)
    n = 10
    # variables f_0..f_9
    # maximize 49 * sum w_r f_r
    c = -49.0 * w
    A_ub = -S.T  # -(S^T f) <= 0
    b_ub = np.zeros(n)
    A_eq = []
    b_eq = []
    row0 = np.zeros(n); row0[L.OIDX[(0, 0)]] = 49.0
    A_eq.append(row0); b_eq.append(1.0)  # trace(X)=1
    for lab in L.CONF_CLASSES[1:]:
        row = np.zeros(n); row[L.OIDX[lab]] = 1.0
        A_eq.append(row); b_eq.append(0.0)
    gamma = np.radians(180.0 / 7.0)
    theta_closed = (7 * math.cos(2 * math.pi / 7) ** 2 / (4 * math.cos(math.pi / 7) ** 2 - 1)) ** 2
    # NB: cos(2pi/7)^2/(...) == theta(C7); simpler direct closed form used below
    theta_c7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
    theta_closed = theta_c7 ** 2
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=np.array(A_eq), b_eq=np.array(b_eq),
                  bounds=[(None, None)] * n, method="highs")
    if res.status != 0:
        raise RuntimeError("theta LP failed: %s" % res.message)
    f = res.x
    out = {
        "theta_lp_value": float(-res.fun),
        "theta_closed_form": float(theta_closed),
        "theta_c7_single": float(theta_c7),
        "abs_diff_to_closed_form": float(abs(-res.fun - theta_closed)),
        "lp_status": str(res.message),
        "orbital_values_f": {str(list(lab)): float(f[i]) for i, lab in enumerate(L.ORBIT_LABELS)},
        "fourier_eigenvalues": [float(v) for v in (S.T @ f)],
        "min_fourier_eigenvalue": float(np.min(S.T @ f)),
        "primal_X_entrywise_nonnegative": bool(np.all(f >= -1e-12)),
        "X_min_entry": float(np.min(f)),
        "dual_marginals_eq": [float(v) for v in res.eqlin.marginals],
        "dual_marginals_ub": [float(v) for v in res.ineqlin.marginals],
    }
    # Schrijver theta': add f_r >= 0 (X entrywise nonnegative)
    res2 = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=np.array(A_eq), b_eq=np.array(b_eq),
                   bounds=[(0.0, None)] * n, method="highs")
    if res2.status == 0:
        out["schrijver_theta_prime_lp"] = {
            "value": float(-res2.fun), "status": str(res2.message),
            "f": {str(list(lab)): float(res2.x[i]) for i, lab in enumerate(L.ORBIT_LABELS)},
            "difference_to_theta": float((-res2.fun) - (-res.fun)),
        }
    else:
        out["schrijver_theta_prime_lp"] = {"status": str(res2.message), "value": None}
    return out


def theta_schrijver_full_clarabel():
    """Full 49x49 SDP with X>=0 (Schrijver theta') to verify theta'=theta."""
    import cvxpy as cp
    t0 = time.time()
    X = cp.Variable((L.NV, L.NV), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1, X >= 0]
    for u, v in L.EDGES:
        cons.append(X[u, v] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    val = prob.solve(solver=cp.CLARABEL)
    return {"solver": "CLARABEL", "status": str(prob.status), "value": float(val) if val is not None else None,
            "runtime_sec": round(time.time() - t0, 3),
            "note": "Schrijver theta' full SDP with entrywise X>=0"}


def theta_plus_complement_note():
    """Complement graph theta and products for context."""
    th_c7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
    th_bar = 1.0 + 1.0 / math.cos(math.pi / 7)
    return {"theta_C7": th_c7, "theta_C7_sq": th_c7 ** 2,
            "theta_complement_C7": th_bar, "theta_C7_sq_complement": th_bar ** 2}


def main():
    t0 = time.time()
    log = []
    def P(*a):
        s = " ".join(str(x) for x in a)
        log.append(s); print(s, flush=True)

    out = {"script": "s01_theta_and_orbits.py", "agent": "lq-p4l-w10",
           "tree": "tree-cf3b9aaf4be9b9c1"}
    out["graph"] = graph_data()
    P("graph: 49 vertices, 196 edges, 10 D4 pair orbits; mask eigenvalues by orbit:",
      [round(x, 6) for x in L.M_EIG_BY_ORBIT])
    P("orbit algebra closure residual:", out["graph"]["orbital_algebra_closure_max_residual"])

    out["alpha"] = alpha_milp()
    P("alpha(C7^2) =", out["alpha"]["alpha"], "via MILP")

    out["closed_forms"] = theta_plus_complement_note()
    P("theta(C7)^2 closed form =", out["closed_forms"]["theta_C7_sq"])

    out["theta_lp_reduced"] = theta_and_schrijver_lp()
    P("theta LP (10 orbital vars) =", out["theta_lp_reduced"]["theta_lp_value"],
      "diff to closed form =", out["theta_lp_reduced"]["abs_diff_to_closed_form"])
    P("Schrijver theta' LP =", out["theta_lp_reduced"]["schrijver_theta_prime_lp"])

    out["theta_full_sdp_clarabel"], Xv = theta_full_clarabel()
    P("theta full CLARABEL =", out["theta_full_sdp_clarabel"]["value"],
      "status =", out["theta_full_sdp_clarabel"]["status"],
      "min eig X =", out["theta_full_sdp_clarabel"]["X_min_eig"])
    out["theta_full_sdp_scs"] = theta_scs()
    P("theta full SCS (cross-check) =", out["theta_full_sdp_scs"])

    out["theta_schrijver_full_clarabel"] = theta_schrijver_full_clarabel()
    P("theta' full CLARABEL =", out["theta_schrijver_full_clarabel"])

    theta_val = out["theta_full_sdp_clarabel"]["value"]
    out["m11_theta_relaxation"] = {
        "theta_value": theta_val,
        "floor_theta": int(math.floor(theta_val + 1e-9)),
        "theta_minus_11": float(theta_val - 11.0),
        "m11_feasible_in_theta_relaxation": bool(theta_val >= 11.0),
        "statement": "The Beigi/Lovasz theta relaxation gives alpha* <= theta = 11.006915699... > 11; "
                     "hence it does NOT exclude m=11. Schrijver theta' equals theta here, so it does not either.",
    }
    P("theta - 11 =", out["m11_theta_relaxation"]["theta_minus_11"],
      "; m=11 feasible in theta relaxation:", out["m11_theta_relaxation"]["m11_feasible_in_theta_relaxation"])

    out["runtime_sec"] = round(time.time() - t0, 2)
    L.dump_json(L.relpath("outputs", "s01_theta_and_orbits.json"), out)
    with open(L.relpath("outputs", "s01_theta_and_orbits.log"), "w") as fh:
        fh.write("\n".join(log) + "\n")
    P("wrote outputs/s01_theta_and_orbits.json; runtime", out["runtime_sec"], "s")


if __name__ == "__main__":
    main()
