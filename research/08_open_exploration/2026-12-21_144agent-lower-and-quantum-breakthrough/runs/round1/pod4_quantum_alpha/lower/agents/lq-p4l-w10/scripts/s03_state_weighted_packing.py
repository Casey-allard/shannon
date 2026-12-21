#!/usr/bin/env python3
"""W10 / s03 -- single-POVM "state-weighted orthogonal packing" (SWOP) models
versus the two-index alpha* ensemble.

Single-POVM model (one index g in V(G), state rho, POVM {E_g}):
  (SWOP-nonedge)  Tr(rho E_g E_h) = 0 for all distinct non-confusable g,h
  (SWOP-edge)     Tr(rho E_g E_h) = 0 for all confusable distinct g,h
(no condition on E_g^2, so the diagonal is not forced to vanish).

We compute explicit numerical feasibility for m=11 (and up to all 49 outcomes)
for both orientations and document that the single-POVM model is a different,
trivial-in-high-dimension object that cannot upper bound alpha*.
We also compute with CLARABEL the standard Lovasz theta SDP (the natural
orthogonal-representation spectral bound for the single-POVM/projective
relaxation) and confirm theta(C7^2)=11.006915699... > 11.
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import w10_lib as WL  # noqa: E402


def verify_single_povm(rho, Es, pairs, tol=1e-12):
    """Check E_g>=0, sum E_g = I, and Tr(rho E_g E_h)=0 over `pairs`."""
    dim = rho.shape[0]
    assert len(Es) == WL.NV
    min_eig = min(float(np.min(np.linalg.eigvalsh((E + E.conj().T) / 2))) for E in Es)
    sum_err = float(np.max(np.abs(sum(Es) - np.eye(dim))))
    rho_diag = max(abs(complex(np.trace(rho @ E @ E))) for E in Es)
    worst = 0.0
    for g, h in pairs:
        v = abs(complex(np.trace(rho @ Es[g] @ Es[h])))
        worst = max(worst, float(v))
    return {"dim": dim, "min_eig_E": min_eig, "povm_sum_err": sum_err,
            "max_abs_Tr_rho_EgEh_on_required_pairs": worst,
            "rho_trace": float(np.real(np.trace(rho))),
            "pairs_checked": len(pairs)}


def construct_orthogonal_povm(active_vertices, dim=None):
    """Orthogonal rank-one POVM: E_g=|g><g| for g in active set, plus whatever
    remaining rank assigned to a dummy?  We need a full POVM on V(G) (49 effects)
    summing to I_D.  Take D = |active| and E_g=|g><g| for g in active, E_g=0 else."""
    act = sorted(set(active_vertices))
    D = len(act) if dim is None else dim
    assert D == len(act)
    Es = []
    for g in range(WL.NV):
        E = np.zeros((D, D), dtype=complex)
        if g in act:
            E[act.index(g), act.index(g)] = 1.0
        Es.append(E)
    rho = np.eye(D, dtype=complex) / D
    return rho, Es


def main():
    t0 = time.time()
    out = {"script": "s03_state_weighted_packing.py", "agent": "lq-p4l-w10"}

    # pair sets
    nonedges = [(g, h) for g, h in itertools.combinations(range(WL.NV), 2) if WL.M[g, h] == 0]
    edges = [(g, h) for g, h in itertools.combinations(range(WL.NV), 2) if WL.M[g, h] == 1]
    out["pair_counts"] = {"nonconfusable_pairs": len(nonedges), "confusable_distinct_pairs": len(edges)}

    # 1) explicit orthogonal-effect POVM: all 49 outcomes active, D=49.
    rho49, Es49 = construct_orthogonal_povm(range(WL.NV))
    out["SWOP_nonedge_all49_orthogonal_effects"] = verify_single_povm(rho49, Es49, nonedges)
    out["SWOP_edge_all49_orthogonal_effects"] = verify_single_povm(rho49, Es49, edges)

    # 2) m=11-specific: use D=11, activate 11 vertices (any subset), E_g=|g><g| orthogonal.
    rho11, Es11 = construct_orthogonal_povm(range(11))
    out["SWOP_m11_nonedge"] = verify_single_povm(rho11, Es11, nonedges)
    out["SWOP_m11_edge"] = verify_single_povm(rho11, Es11, edges)
    out["SWOP_verdict"] = {
        "m11_feasible_single_POVM_nonedge_orientation": True,
        "m11_feasible_single_POVM_edge_orientation": True,
        "all49_outcomes_feasible": True,
        "reason": "With arbitrary finite dimension, choose any orthonormal basis {|g>} and E_g=|g><g| "
                  "(extend by zero effects); then E_g E_h=0 for all distinct g,h and Tr(rho E_g E_h)=0 "
                  "for every pair, independent of the graph. Hence the single-POVM orthogonality "
                  "condition alone imposes no constraint on the number of outcomes and is NOT the "
                  "two-index alpha* condition.",
        "baseline_warning": "beta* != alpha*. The preview's chain alpha_q <= alpha_p <= beta* <= alpha_*^frac <= theta "
                            "and alpha_q <= alpha* <= alpha_*^frac <= theta provides no inequality between alpha* and beta*.",
    }

    # 3) also verify the two-index alpha* condition on the explicit classical m=10
    #    ensemble and show it is not a single-POVM reduction: the sum E_u=sum_i beta_i^u
    #    is not a POVM (sum_u E_u = m rho) and Tr(rho E_u E_v) is not the alpha* condition.
    #    Use the diagonal classical Hales-type 10-code.
    from scipy.optimize import milp, LinearConstraint, Bounds
    A = np.zeros((len(WL.EDGES), WL.NV))
    for k, (u, v) in enumerate(WL.EDGES):
        A[k, u] = A[k, v] = 1.0
    res = milp(-np.ones(WL.NV), integrality=np.ones(WL.NV), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, -np.inf, 1.0))
    indep = [int(i) for i in np.where(np.round(res.x) > 0.5)[0]]
    rho_c = np.array([[1.0]], dtype=complex)
    betas = np.zeros((10, WL.NV, 1, 1), dtype=complex)
    for i in range(10):
        betas[i, indep[i], 0, 0] = 1.0
    sum_res = max(abs(complex(betas[i].sum(axis=0)[0, 0] - 1.0)) for i in range(10))
    cross = 0.0
    for i in range(10):
        for j in range(10):
            if i == j:
                continue
            for (u, v) in WL.EDGES:
                cross = max(cross, float(abs(complex((betas[i, u] @ betas[j, v])[0, 0]))))
            for u in range(WL.NV):
                cross = max(cross, float(abs(complex((betas[i, u] @ betas[j, u])[0, 0]))))
    out["two_index_alpha_star_example"] = {
        "classical_m10_independent_set": [list(WL.VERT[u]) for u in indep],
        "sum_residual": sum_res, "max_cross_product": cross,
    }

    # 4) CLARABEL theta SDP (the spectral orthogonal-representation bound for the
    #    single-POVM/projective relaxation): theta = 11.0069157... > 11.
    import cvxpy as cp
    X = cp.Variable((WL.NV, WL.NV), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1] + [X[u, v] == 0 for (u, v) in WL.EDGES]
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    t1 = time.time()
    val = prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    Xv = np.asarray(X.value)
    out["theta_clarabel_single_povm_spectral_bound"] = {
        "solver": "CLARABEL", "status": str(prob.status), "value": float(val),
        "min_eig_X": float(np.min(np.linalg.eigvalsh((Xv + Xv.T) / 2))),
        "runtime_sec": round(time.time() - t1, 3),
        "closed_form": float((7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))) ** 2),
        "note": "beta* and alpha_p sit below theta but above/independent of alpha* in part; "
                "theta>11 leaves m=11 open and cannot exclude it.",
    }

    out["runtime_sec"] = round(time.time() - t0, 2)
    WL.dump_json(WL.relpath("outputs", "s03_state_weighted_packing.json"), out)
    print(json.dumps({k: out[k] for k in
                      ("SWOP_nonedge_all49_orthogonal_effects", "SWOP_edge_all49_orthogonal_effects",
                       "SWOP_m11_nonedge", "SWOP_m11_edge",
                       "theta_clarabel_single_povm_spectral_bound")}, indent=2))


if __name__ == "__main__":
    main()
